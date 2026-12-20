#include "../PCSAFT/math_algorithms.hpp"
#include "../Utilities/equilibrium/reactive_gibbs_polish.hpp"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <new>

namespace
{
// Count allocations only around calls whose workspaces have been warmed.
std::size_t allocations = 0;
bool track_allocations = false;
}

// Intercept standard C++ allocations, including the lazy file buffer.
void *operator new(std::size_t size)
{
  if (track_allocations) ++allocations;
  if (void *memory = std::malloc(size == 0 ? 1 : size)) return memory;
  throw std::bad_alloc{};
}

// Count array allocations through the same hook.
void *operator new[](std::size_t size) { return ::operator new(size); }

// Release storage through the matching C allocator.
void operator delete(void *memory) noexcept { std::free(memory); }
void operator delete[](void *memory) noexcept { ::operator delete(memory); }
void operator delete(void *memory, std::size_t) noexcept { ::operator delete(memory); }
void operator delete[](void *memory, std::size_t) noexcept { ::operator delete(memory); }

// Supply complete neutral EOS parameters for the validation fixtures.
auto neutral_parameters(int count) -> param
{
  param parameters{};
  parameters.set_elements_size(count);
  std::fill(parameters.m.begin(), parameters.m.end(), 1.0);
  std::fill(parameters.sigma.begin(), parameters.sigma.end(), 3.0);
  std::fill(parameters.epsilon.begin(), parameters.epsilon.end(), 150.0);
  return parameters;
}

// Check compatible feeds, EOS dimensions and the composition domain before density evaluation.
auto validates_problem() -> bool
{
  auto liquid = neutral_parameters(6);
  auto vapor = neutral_parameters(2);
  const Vec<String> liquid_species(6), vapor_species(2);
  const Vec<Pair<String, int>> sigma_components;
  const Vec<Vec<double>> stoichiometry(3, Vec<double>(6));
  const Vec<double> lnK(3), mu_liquid(6), mu_vapor(2);
  ReactiveGibbsProblem problem{500.0, 1.e20, {}, {liquid, sigma_components, liquid_species},
    {vapor, sigma_components, vapor_species}, stoichiometry, lnK, mu_liquid, mu_vapor, mu_liquid,
    0.0, 1.e5, {}, {}, nullptr, nullptr};

  const ReactiveMoles initial{0.6, 0.1, 0.07, 0.01, 0.02, 0.02, 0.35, 0.86};
  // A compatible rounded feed reaches the EOS, where the imposed pressure has no bracket.
  for (double scale : {1.e-100, 1.0, 1.e100})
  {
    const double oxygen = 3.0 * scale;
    problem.element_totals = {scale, 2.0 * scale, std::nextafter(oxygen, 0.0)};
    auto moles = initial;
    for (auto &mole : moles) mole *= scale;
    const auto result = polish_reactive_gibbs(problem, moles);
    if (result.status != "invalid_root" || result.density_failures != 1) return false;
    problem.element_totals[2] = oxygen * (1.0 + 1.e-10);
    if (polish_reactive_gibbs(problem, moles).status != "invalid_problem") return false;
  }

  // Invalid dimensions and compositions must be rejected without a failed EOS evaluation.
  problem.element_totals = {1.0, 2.0, 3.0};
  const auto rejected = [&](const ReactiveMoles &moles) {
    const auto result = polish_reactive_gibbs(problem, moles);
    return result.status == "invalid_problem" && result.density_failures == 0;
  };
  // Exercise both phases, all required vectors and each optional parameter vector.
  for (auto *parameters : {&liquid, &vapor})
  {
    const auto missing_entry = [&](auto &values) {
      const auto value = values.back();
      values.pop_back();
      const bool invalid = rejected(initial);
      values.push_back(value);
      return invalid;
    };
    const auto count = parameters->m.size();
    parameters->eassoc.resize(count);
    parameters->kappa.resize(count);
    parameters->n_donor_sites.resize(count);
    parameters->n_accep_sites.resize(count);
    parameters->charge.resize(count);
    parameters->dielec_const.resize(count);
    if (!missing_entry(parameters->m) || !missing_entry(parameters->sigma) ||
        !missing_entry(parameters->epsilon) || !missing_entry(parameters->kij) ||
        !missing_entry(parameters->eassoc) || !missing_entry(parameters->kappa) ||
        !missing_entry(parameters->n_donor_sites) || !missing_entry(parameters->n_accep_sites) ||
        !missing_entry(parameters->charge) || !missing_entry(parameters->dielec_const)) return false;
  }
  // Guard normalization in each phase, including finite moles whose sum overflows.
  for (std::size_t offset : {0U, 6U})
  {
    auto moles = initial;
    moles[offset] = moles[offset + 1] = std::numeric_limits<double>::max();
    if (!rejected(moles)) return false;
    moles[offset] = std::numeric_limits<double>::denorm_min();
    moles[offset + 1] = std::numeric_limits<double>::max();
    if (!rejected(moles)) return false;
    moles = initial;
    moles[offset] = 0.0;
    if (!rejected(moles)) return false;
  }
  return true;
}

// A trace species at its upper bound must not force a converged state out of the feasible region.
auto validates_seed_limits() -> bool
{
  auto liquid = neutral_parameters(6);
  auto vapor = neutral_parameters(2);
  const Vec<String> liquid_species(6), vapor_species(2);
  const Vec<Pair<String, int>> sigma_components;
  const Vec<Vec<double>> stoichiometry{{-1., -1., 1., 0., 1., 0.},
    {0., 0., 1., 0., -1., 1.}, {-1., 0., 1., 1., 0., 0.}};
  Vec<double> lnK(3);
  const Vec<double> mu_liquid(6), mu_vapor(2);
  const ReactiveMoles initial{0.8, 0.2, 4.e-20, 1.e-20, 1.e-20, 1.e-20, 0.8, 0.2};
  const double carbon = initial[1] + initial[7] + initial[4] + initial[5];
  const double hydrogen = 2.0 * (initial[0] + initial[6]) + initial[2] + initial[3] + initial[4];
  ReactiveGibbsProblem problem{500.0, 1.e5, {carbon, hydrogen, hydrogen / 2.0 + 2.0 * carbon},
    {liquid, sigma_components, liquid_species}, {vapor, sigma_components, vapor_species},
    stoichiometry, lnK, mu_liquid, mu_vapor, mu_liquid, 0.0, 1.e5, {}, {}, nullptr, nullptr};
  problem.lower.fill(1.e-30);
  problem.upper.fill(10.0);
  // Set trace upper bounds far below the nominal seed and fit lnK to the original state.
  for (std::size_t i : {3U, 4U, 5U}) problem.upper[i] = initial[i];
  const auto diagnostic = polish_reactive_gibbs(problem, initial);
  if (!std::isfinite(diagnostic.before.reaction_norm) || diagnostic.before.phase_norm > 1.e-6)
  {
    std::cerr << "Invalid seed fixture: " << diagnostic.status << ", reaction=" << diagnostic.before.reaction_norm
              << ", phase=" << diagnostic.before.phase_norm << '\n';
    return false;
  }
  std::copy_n(diagnostic.before.residual.begin(), lnK.size(), lnK.begin());
  const auto stationary = polish_reactive_gibbs(problem, initial);
  if (!stationary.accepted || stationary.status != "already_converged" || stationary.interior_seed ||
      stationary.iterations != 0 || stationary.after.moles != initial)
  {
    std::cerr << "Stationary trace state rejected: " << stationary.status
              << ", reaction=" << stationary.before.reaction_norm << ", phase=" << stationary.before.phase_norm << '\n';
    return false;
  }

  // Reject the early exit when the same stationary state violates doubled feed totals.
  {
    auto unbalanced = problem;
    for (auto &total : unbalanced.element_totals) total *= 2.0;
    const auto rejected = polish_reactive_gibbs(unbalanced, initial);
    if (rejected.status == "already_converged" ||
        (rejected.accepted && std::abs(rejected.after.balance[0]) > 1.e-12 * unbalanced.element_totals[0]))
    {
      std::cerr << "Unbalanced stationary state accepted: " << rejected.status << '\n';
      return false;
    }
  }

  // Perturb the equilibrium constant and allow a small feasible seed below the nominal target.
  lnK[0] += 0.01;
  for (std::size_t i : {3U, 4U, 5U}) problem.upper[i] = 2.0 * initial[i];
  const auto seeded = polish_reactive_gibbs(problem, initial);
  if (!seeded.interior_seed || seeded.attempted.moles == initial)
  {
    std::cerr << "Feasible trace seed not evaluated: " << seeded.status << '\n';
    return false;
  }
  // Confirm the evaluated candidate stays inside every bound.
  for (std::size_t i = 0; i < initial.size(); ++i)
    if (!(seeded.attempted.moles[i] >= problem.lower[i] && seeded.attempted.moles[i] <= problem.upper[i]))
      return false;
  return true;
}

// Cover both an unbracketable pressure and a failed refinement of a pressure extremum.
int main()
{
  if (!validates_problem())
  {
    std::cerr << "Invalid problem validation failed\n";
    return 1;
  }
  if (!validates_seed_limits() || std::filesystem::exists("density.log")) return 1;

  // Use a neutral binary EOS above its critical region.
  param parameters{};
  parameters.set_elements_size(2);
  parameters.m = {1.0, 1.0};
  parameters.sigma = {3.0, 3.5};
  parameters.epsilon = {150.0, 200.0};
  const Vec<String> species{"A", "B"};
  const Vec<Pair<String, int>> sigma_components;
  Vec<double> x{0.4, 0.6}, lnphi(2), dp(2), dt(2), dx(4);
  PhaseRootQuality root{};
  bool found = false;
  const PhaseRootControl quiet{1.e-14, 0.0, true, false};
  constexpr double temperature = 500.0;

  // Warm the fugacity, bracketing and EOS workspaces before tracking allocations.
  evaluate_phase_fugacity(1, lnphi, dp, dt, dx, temperature, 1.e5, x, parameters,
    true, true, found, nullptr, sigma_components, nullptr, species, &root, quiet);
  if (!found || !phase_root_is_valid(root)) return 1;

  // A finite pressure beyond the density scan range leaves no bracket.
  track_allocations = true;
  evaluate_phase_fugacity(1, lnphi, dp, dt, dx, temperature, 1.e20, x, parameters,
    true, true, found, nullptr, sigma_components, nullptr, species, &root, quiet);
  track_allocations = false;
  const auto bracket_allocations = allocations;
  const bool missing_bracket = !found && !root.ok;

  // Scale T and dispersion energies together in a subcritical state. This magnifies
  // the absolute dP/drho residual at the rounded pressure extrema beyond its tolerance.
  constexpr double refinement_temperature = 1.e8;
  parameters.epsilon = {3.e8, 4.e8};
  allocations = 0;
  track_allocations = true;
  evaluate_phase_fugacity(1, lnphi, dp, dt, dx, refinement_temperature, 1.e20, x, parameters,
    true, true, found, nullptr, sigma_components, nullptr, species, &root, quiet);
  track_allocations = false;
  const auto refinement_allocations = allocations;
  const bool quiet_failures = !std::filesystem::exists("density.log");

  // Repeat the identical phase evaluation with logging enabled and confirm the specific failure.
  evaluate_phase_fugacity(1, lnphi, dp, dt, dx, refinement_temperature, 1.e20, x, parameters,
    true, true, found, nullptr, sigma_components, nullptr, species, &root, {1.e-14, 0.0, true});
  const bool legacy_log = std::filesystem::exists("density.log");
  if (!legacy_log) return 1;
  density_log_stream().flush();
  std::ifstream log("density.log");
  std::string line;
  bool failed_refinement = false;
  // The log must originate from the actual derivative-root refinement, not a missing bracket.
  while (std::getline(log, line))
    failed_refinement |= line.find("context=newton_bissectionD:") != std::string::npos;
  std::cout << "Missing bracket: " << missing_bracket << ", allocations: " << bracket_allocations
            << "; failed refinement allocations: " << refinement_allocations
            << "; quiet failures: " << quiet_failures << "; legacy refinement failure: " << failed_refinement << '\n';
  return missing_bracket && bracket_allocations == 0 && refinement_allocations == 0 &&
         quiet_failures && failed_refinement ? 0 : 1;
}
