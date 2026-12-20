#include "reactive_gibbs_polish.hpp"

#include <numeric>

namespace
{
constexpr double reaction_tolerance = 1.e-8;
constexpr double phase_tolerance = 1.e-6;
constexpr double roundoff = 64.0 * std::numeric_limits<double>::epsilon();
constexpr double water_molar_mass = 0.01801528;

// Independents are OH-, HCO3-, CO3--, vapor H2O and liquid CO2.
// Each column of dn/d(independent mole) conserves C, H, O and charge.
constexpr std::array<std::size_t, 5> independent{3, 4, 5, 6, 1};
constexpr std::array<ReactiveResidual, 8> directions{{
  {-1., -1., -1., -1., 0.}, {0., 0., 0., 0., 1.},
  {1., 1., 2., 0., 0.}, {1., 0., 0., 0., 0.},
  {0., 1., 0., 0., 0.}, {0., 0., 1., 0., 0.},
  {0., 0., 0., 1., 0.}, {0., -1., -1., 0., -1.}
}};

// Allocate EOS buffers per phase before entering Newton.
struct PhaseWorkspace
{
  explicit PhaseWorkspace(std::size_t count)
    : fractions(count), lnphi(count), dp(count), dt(count), dx(count * count) {}
  Vec<double> fractions, lnphi, dp, dt, dx;
  double total = 0.0;
};

// Keep distinct phase buffers to preserve their dimensions throughout line searches.
struct Workspace
{
  PhaseWorkspace liquid{6}, vapor{2};
};

// Validate every EOS parameter dimension, including the optional association and ionic data.
auto valid_phase(const GibbsPolishPhase &phase, std::size_t count,
  pcsaft_par_as_func_of_T sigma_at_temperature) noexcept -> bool
{
  const auto &p = phase.parameters;
  const auto optional_size = [count](const auto &values) { return values.empty() || values.size() == count; };
  if (phase.species.size() != count || p.m.size() != count || p.sigma.size() != count ||
      p.epsilon.size() != count || p.kij.size() != count * count ||
      !optional_size(p.eassoc) || !optional_size(p.kappa) || !optional_size(p.n_donor_sites) ||
      !optional_size(p.n_accep_sites) || !optional_size(p.charge) || !optional_size(p.dielec_const))
    return false;

  // Association and the Born dielectric model require site counts even for nonassociating species.
  const bool association = !p.eassoc.empty() || !p.kappa.empty() ||
                           !p.n_donor_sites.empty() || !p.n_accep_sites.empty();
  const bool born = !p.charge.empty() && !p.dielec_const.empty() &&
                    p.ionic_model == IonicModel::DebyeHuckelBorn;
  if ((association || born) && (p.eassoc.empty() || p.kappa.empty() ||
      p.n_donor_sites.empty() || p.n_accep_sites.empty()))
    return false;
  if (p.charge.empty() != p.dielec_const.empty())
    return false;

  // The temperature-dependent diameter callback indexes the same component vectors.
  return phase.sigma_components.empty() ||
    (sigma_at_temperature != nullptr && phase.sigma_components.size() <= count &&
     std::all_of(phase.sigma_components.begin(), phase.sigma_components.end(),
       [count](const auto &component) { return component.second >= 0 &&
         static_cast<std::size_t>(component.second) < count; }));
}

// Guard the fixed carbonate dimensions and the domain of the imposed state.
auto valid_problem(const ReactiveGibbsProblem &problem) noexcept -> bool
{
  if (!(problem.temperature > 0.0 && std::isfinite(problem.temperature) &&
         problem.pressure > 0.0 && std::isfinite(problem.pressure) &&
         problem.reference_pressure > 0.0 && std::isfinite(problem.reference_pressure) &&
         valid_phase(problem.liquid, 6, problem.sigma_at_temperature) &&
         valid_phase(problem.vapor, 2, problem.sigma_at_temperature) &&
         problem.lnK.size() == 3 && problem.stoichiometry.size() == 3 &&
         problem.mu_std_liquid.size() == 6 && problem.mu_std_vapor.size() == 2 &&
         problem.lnphi_infinite.size() == 6 &&
         std::all_of(problem.stoichiometry.begin(), problem.stoichiometry.end(),
           [](const auto &row) { return row.size() == 6; }) &&
         std::all_of(problem.element_totals.begin(), problem.element_totals.end(),
           [](double total) { return total > 0.0 && std::isfinite(total); })))
    return false;

  // The fixed mole coordinates conserve oxygen only for a compatible carbonate feed.
  const auto [carbon, hydrogen, oxygen] = problem.element_totals;
  const long double expected_oxygen = 0.5L * hydrogen + 2.0L * carbon;
  const auto scale = std::max(static_cast<long double>(oxygen), expected_oxygen);
  return std::isfinite(expected_oxygen) &&
         std::abs(oxygen - expected_oxygen) / scale <= roundoff;
}

// Reconstruct dependent amounts from the specified feed, avoiding subtraction of trace ions.
auto reconstruct(const ReactiveGibbsProblem &problem, ReactiveMoles moles) noexcept -> ReactiveMoles
{
  moles[2] = moles[3] + moles[4] + 2.0 * moles[5];
  moles[0] = problem.element_totals[1] / 2.0 - moles[6] - (moles[3] + moles[4] + moles[5]);
  moles[7] = problem.element_totals[0] - moles[1] - (moles[4] + moles[5]);
  return moles;
}

// Check the original SLSQP bounds and water-rich liquid constraint.
auto feasible(const ReactiveGibbsProblem &problem, const ReactiveMoles &moles) noexcept -> bool
{
  for (std::size_t i = 0; i < moles.size(); ++i)
    if (!(moles[i] > 0.0 && std::isfinite(moles[i]) &&
          moles[i] >= problem.lower[i] && moles[i] <= problem.upper[i])) return false;
  return moles[0] >= std::accumulate(moles.begin() + 1, moles.begin() + 6, 0.0);
}

// Compute all signed balances in extended precision to expose trace-level charge errors.
auto balances(const ReactiveGibbsProblem &problem, const ReactiveMoles &n) noexcept -> std::array<double, 4>
{
  const long double water = static_cast<long double>(n[0]) + n[6];
  const long double co2 = static_cast<long double>(n[1]) + n[7];
  return {static_cast<double>(co2 + n[4] + n[5] - problem.element_totals[0]),
          static_cast<double>(2.0L * water + n[2] + n[3] + n[4] - problem.element_totals[1]),
          static_cast<double>(water + 2.0L * co2 + n[3] + 3.0L * n[4] + 3.0L * n[5] - problem.element_totals[2]),
          static_cast<double>(static_cast<long double>(n[2]) - n[3] - n[4] - 2.0L * n[5])};
}

// Reject overflowed phase totals and fractions that underflow to zero before entering the EOS.
auto normalize_phase(const ReactiveMoles &n, std::size_t offset, PhaseWorkspace &workspace) noexcept -> bool
{
  const auto count = workspace.fractions.size();
  const double total = std::accumulate(n.begin() + offset, n.begin() + offset + count, 0.0);
  if (!(total > 0.0 && std::isfinite(total))) return false;
  workspace.total = total;
  // Normalize into preallocated storage and check the domain of ln(x) and the EOS derivatives.
  for (std::size_t i = 0; i < count; ++i)
  {
    const double fraction = n[offset + i] / total;
    if (!(fraction > 0.0 && std::isfinite(fraction))) return false;
    workspace.fractions[i] = fraction;
  }
  return true;
}

// Compute log fugacity and its log-coordinate derivative using the EOS analytical composition derivatives.
auto evaluate_phase(const ReactiveGibbsProblem &problem, int phase, const ReactiveMoles &n,
  PhaseWorkspace &workspace, ReactiveGibbsState &out_state, ReactiveMoles &out_log_fugacity,
  std::array<ReactiveResidual, 8> &out_derivative) -> bool
{
  const auto &model = phase == 0 ? problem.liquid : problem.vapor;
  const std::size_t offset = phase == 0 ? 0 : 6;
  const auto count = workspace.fractions.size();
  const double total = workspace.total;

  // Defer root failure reporting to the driver outside Newton.
  bool density_found = false;
  evaluate_phase_fugacity(phase, workspace.lnphi, workspace.dp, workspace.dt, workspace.dx,
    problem.temperature, problem.pressure, workspace.fractions, model.parameters, true, true, density_found,
    problem.sigma_at_temperature, model.sigma_components, problem.kij_at_temperature, model.species,
    &out_state.roots[phase], {1.e-14, 0.0, true, false});
  if (!density_found || !phase_root_is_valid(out_state.roots[phase])) return false;

  // Apply dx/dn = (I - x)/N and the ideal ln(x) derivative, then chain through dn/d(log m).
  for (std::size_t i = 0; i < count; ++i)
  {
    const auto row = offset + i;
    out_log_fugacity[row] = workspace.lnphi[i] + std::log(workspace.fractions[i]);
    const auto *dx = workspace.dx.data() + i * count;
    const double weighted = std::inner_product(workspace.fractions.begin(), workspace.fractions.end(), dx, 0.0);
    // Contract each composition gradient with the corresponding mole direction.
    for (std::size_t col = 0; col < independent.size(); ++col)
    {
      double derivative = directions[row][col] / n[row];
      for (std::size_t j = 0; j < count; ++j)
        derivative += (dx[j] - weighted - 1.0) / total * directions[offset + j][col];
      out_derivative[row][col] = derivative * n[independent[col]];
    }
  }
  return true;
}

// Convert the rounded-root Gibbs value to F + P_target V at the actual evaluated volume.
// ln(P_calc/P_target) restores the pressure term omitted by ln(phi) at the rounded root.
// The volume work cancels the first-order pressure mismatch in the total Gibbs energy.
auto pressure_work_correction(const ReactiveGibbsProblem &problem, const PhaseRootQuality &root,
  double total) noexcept -> double
{
  const double pressure_error = root.pressure_error;
  const double eos_RT = kb * n_av * problem.temperature;
  return total * (std::log1p(pressure_error) -
                  pressure_error * problem.pressure / (root.density * eos_RT));
}

// Distinguish invalid compositions from failures during thermodynamic evaluation.
enum class EvaluationStatus { valid, invalid_problem, invalid_root };

// Evaluate residuals and the complete RT-scaled SLSQP objective at the same physical state.
auto evaluate(const ReactiveGibbsProblem &problem, const ReactiveMoles &n, Workspace &workspace,
  ReactiveGibbsState &out_state, int &out_density_failures) -> EvaluationStatus
{
  out_state = {};
  out_state.residual.fill(std::numeric_limits<double>::quiet_NaN());
  out_state.moles = n;
  // Validate both compositions before either phase reaches the EOS.
  if (!std::all_of(n.begin(), n.end(), [](double m) { return m > 0.0 && std::isfinite(m); }) ||
      !normalize_phase(n, 0, workspace.liquid) || !normalize_phase(n, 6, workspace.vapor))
    return EvaluationStatus::invalid_problem;
  out_state.balance = balances(problem, n);
  ReactiveMoles log_fugacity{}, log_activity{};
  std::array<ReactiveResidual, 8> derivative{};
  // Count rejected phase evaluations without opening a log in the solver.
  if (!evaluate_phase(problem, 0, n, workspace.liquid, out_state, log_fugacity, derivative) ||
      !evaluate_phase(problem, 1, n, workspace.vapor, out_state, log_fugacity, derivative))
  {
    ++out_density_failures;
    return EvaluationStatus::invalid_root;
  }

  // Molality activity simplifies to x_i phi_i / (M_water phi_i^infinity).
  log_activity[0] = log_fugacity[0] - problem.lnphi_water;
  for (std::size_t i = 1; i < 6; ++i)
    log_activity[i] = log_fugacity[i] - problem.lnphi_infinite[i] - std::log(water_molar_mass);
  const double log_pressure = std::log(problem.pressure / problem.reference_pressure);
  for (std::size_t i = 6; i < 8; ++i) log_activity[i] = log_fugacity[i] + log_pressure;

  // Assemble three reaction rows and two phase transfer rows, including signed diagnostics.
  for (std::size_t r = 0; r < 3; ++r)
  {
    out_state.residual[r] = -problem.lnK[r];
    // Weight each species activity and derivative by its stoichiometric coefficient.
    for (std::size_t i = 0; i < 6; ++i)
    {
      const double nu = problem.stoichiometry[r][i];
      out_state.residual[r] += nu * log_activity[i];
      for (std::size_t col = 0; col < 5; ++col)
        out_state.jacobian[r][col] += nu * derivative[i][col];
    }
  }
  // Match the volatile fugacities across the two phases.
  for (std::size_t i = 0; i < 2; ++i)
  {
    out_state.residual[3 + i] = log_fugacity[i] - log_fugacity[6 + i];
    for (std::size_t col = 0; col < 5; ++col)
      out_state.jacobian[3 + i][col] = derivative[i][col] - derivative[6 + i][col];
  }

  // Use the objective's activity floor and standard chemical potentials for the energy check.
  double gibbs = 0.0;
  const double RT = R * problem.temperature;
  for (std::size_t i = 0; i < 8; ++i)
  {
    const double mu_std = i < 6 ? problem.mu_std_liquid[i] : problem.mu_std_vapor[i - 6];
    const double term = n[i] * (mu_std / RT + std::max(log_activity[i], std::log(1.e-50)));
    gibbs += term;
    out_state.gibbs_scale += std::abs(term);
  }
  if (!std::isfinite(gibbs) ||
      !std::all_of(out_state.residual.begin(), out_state.residual.end(), [](double r) { return std::isfinite(r); }))
    return EvaluationStatus::invalid_root;
  // Retain the raw objective and compare the pressure-consistent energy at the imposed pressure.
  out_state.gibbs_raw = gibbs;
  out_state.gibbs = gibbs +
    pressure_work_correction(problem, out_state.roots[0], workspace.liquid.total) +
    pressure_work_correction(problem, out_state.roots[1], workspace.vapor.total);
  if (!std::isfinite(out_state.gibbs)) return EvaluationStatus::invalid_root;
  out_state.reaction_norm = std::max({std::abs(out_state.residual[0]), std::abs(out_state.residual[1]),
                                    std::abs(out_state.residual[2])});
  out_state.phase_norm = std::max(std::abs(out_state.residual[3]), std::abs(out_state.residual[4]));
  return EvaluationStatus::valid;
}

// Seed unresolved trace amounts in the interior and restore all feed balances.
auto interior_seed(const ReactiveGibbsProblem &problem, const ReactiveMoles &initial,
  ReactiveMoles &out_seed) noexcept -> bool
{
  const double seed = 1.e-12 * problem.element_totals[1] / 2.0;
  auto target = initial;
  // Identify trace amounts close to their optimizer floors.
  for (std::size_t i : independent)
    if (initial[i] <= std::max(problem.lower[i] * 10.0, seed * 1.e-6))
      target[i] = std::max(seed, problem.lower[i] * 10.0);

  // Reduce the perturbation until reconstruction satisfies every original bound.
  for (double damping = 1.0; damping > 0.0; damping *= 0.5)
  {
    auto candidate = initial;
    bool perturbed = false;
    // Interpolate only the independent amounts, then restore the dependent balances.
    for (std::size_t i : independent)
    {
      candidate[i] = std::lerp(initial[i], target[i], damping);
      perturbed |= candidate[i] != initial[i];
    }
    out_seed = reconstruct(problem, candidate);
    if (feasible(problem, out_seed)) return true;
    if (!perturbed) return false;
  }
  return false;
}

// Solve the fixed 5x5 system with partial pivoting in stack storage.
auto newton_step(ReactiveJacobian matrix, ReactiveResidual rhs, ReactiveResidual &out_step) noexcept -> bool
{
  // Select the largest remaining pivot in each column.
  for (std::size_t k = 0; k < 5; ++k)
  {
    auto pivot = k;
    for (std::size_t i = k + 1; i < 5; ++i)
      if (std::abs(matrix[i][k]) > std::abs(matrix[pivot][k])) pivot = i;
    if (!(std::abs(matrix[pivot][k]) > roundoff) || !std::isfinite(matrix[pivot][k])) return false;
    std::swap(matrix[k], matrix[pivot]);
    std::swap(rhs[k], rhs[pivot]);
    // Eliminate entries below the pivot and update the right-hand side.
    for (std::size_t i = k + 1; i < 5; ++i)
    {
      const double factor = matrix[i][k] / matrix[k][k];
      for (std::size_t j = k + 1; j < 5; ++j) matrix[i][j] -= factor * matrix[k][j];
      rhs[i] -= factor * rhs[k];
    }
  }

  // Back substitute with the negated residual as the Newton right-hand side.
  for (int i = 4; i >= 0; --i)
  {
    double value = -rhs[i];
    for (int j = i + 1; j < 5; ++j) value -= matrix[i][j] * out_step[j];
    out_step[i] = value / matrix[i][i];
    if (!std::isfinite(out_step[i])) return false;
  }
  return true;
}

// Take a damped logarithmic step on the exact feed manifold.
auto step_moles(const ReactiveGibbsProblem &problem, ReactiveMoles n,
  const ReactiveResidual &step, double damping) noexcept -> ReactiveMoles
{
  for (std::size_t j = 0; j < independent.size(); ++j)
    n[independent[j]] *= std::exp(damping * step[j]);
  return reconstruct(problem, n);
}

// Allow each balance to retain its original error or the scaled roundoff floor.
auto preserves_constraints(const ReactiveGibbsProblem &problem, const ReactiveGibbsState &before,
  const ReactiveGibbsState &after) noexcept -> bool
{
  // Check each element independently against its scaled roundoff floor.
  for (std::size_t i = 0; i < 3; ++i)
  {
    const double allowance = roundoff * problem.element_totals[i];
    if (!(std::abs(after.balance[i]) <= std::max(std::abs(before.balance[i]), allowance))) return false;
  }
  // Scale the charge floor by the sum of absolute ionic charge contributions in the candidate.
  const double charge_scale = after.moles[2] + after.moles[3] + after.moles[4] + 2.0 * after.moles[5];
  const double charge_allowance = roundoff * charge_scale;
  return std::abs(after.balance[3]) <= std::max(std::abs(before.balance[3]), charge_allowance);
}

// Require all four feed balances of a state to sit within their scaled roundoff floors.
auto balanced(const ReactiveGibbsProblem &problem, const ReactiveGibbsState &state) noexcept -> bool
{
  // Check each element against the roundoff floor of its feed total.
  for (std::size_t i = 0; i < 3; ++i)
    if (!(std::abs(state.balance[i]) <= roundoff * problem.element_totals[i])) return false;
  // Scale the charge floor by the sum of absolute ionic charge contributions in the state.
  const double charge_scale = state.moles[2] + state.moles[3] + state.moles[4] + 2.0 * state.moles[5];
  return std::abs(state.balance[3]) <= roundoff * charge_scale;
}

// Require both chemical and phase stationarity within their respective tolerances.
auto converged(const ReactiveGibbsState &state) noexcept -> bool
{
  return state.reaction_norm <= reaction_tolerance && state.phase_norm <= phase_tolerance;
}

// Use the maximum physical log residual for backtracking.
auto norm(const ReactiveGibbsState &state) noexcept -> double
{
  return std::max(state.reaction_norm, state.phase_norm);
}
}

// Keep the original SLSQP state until a physically converged, energy-preserving candidate exists.
auto polish_reactive_gibbs(const ReactiveGibbsProblem &problem, ReactiveMoles initial) -> ReactiveGibbsResult
{
  ReactiveGibbsResult result;
  result.before.moles = result.after.moles = result.attempted.moles = initial;
  // Reject incompatible input before allocating EOS workspace.
  if (!valid_problem(problem))
  {
    result.status = "invalid_problem";
    return result;
  }
  // Evaluate both phases before Newton to prime the EOS storage for their dimensions.
  Workspace workspace;
  const auto initial_status = evaluate(problem, initial, workspace, result.before, result.density_failures);
  result.after = result.attempted = result.before;
  // Stop when the initial state is invalid, reporting malformed problems separately from EOS failures.
  if (initial_status != EvaluationStatus::valid)
  {
    if (initial_status == EvaluationStatus::invalid_problem) result.status = "invalid_problem";
    return result;
  }

  // Keep an already stationary, feasible and balanced state without perturbing trace species.
  if (converged(result.before) && feasible(problem, initial) && balanced(problem, result.before))
  {
    result.accepted = true;
    result.status = "already_converged";
    return result;
  }

  // Reconstruct an interior feasible seed, including trace moles that reached the optimizer floor.
  ReactiveMoles seed;
  if (!interior_seed(problem, initial, seed))
  {
    result.status = "active_limit";
    return result;
  }
  // Track actual trace changes and evaluate the feasible reconstructed state.
  for (std::size_t i : independent) result.interior_seed |= seed[i] != initial[i];
  auto current = result.before;
  if (evaluate(problem, seed, workspace, current, result.density_failures) != EvaluationStatus::valid) return result;
  result.attempted = current;

  // Iterate with bounded log steps and residual-decreasing backtracking.
  constexpr int max_iterations = 50;
  constexpr int max_backtracks = 32;
  for (int iteration = 0; iteration <= max_iterations; ++iteration)
  {
    // Apply the acceptance criteria only at a physically converged iterate.
    if (converged(current))
    {
      // Check energy and each conservation constraint before publishing the candidate.
      const double allowance = roundoff * std::max({1.0, result.before.gibbs_scale, current.gibbs_scale});
      if (current.gibbs - result.before.gibbs > allowance)
        result.status = "gibbs_increase";
      else if (!preserves_constraints(problem, result.before, current))
        result.status = "balance_worsened";
      // Publish the candidate only once all acceptance checks pass.
      else
      {
        result.after = current;
        result.accepted = true;
        result.status = "converged";
      }
      return result;
    }
    if (iteration == max_iterations) break;

    // Cap the largest relative change before trying the Newton direction.
    ReactiveResidual step{};
    if (!newton_step(current.jacobian, current.residual, step))
    {
      result.status = "singular_jacobian";
      return result;
    }
    const double largest = std::abs(*std::max_element(step.begin(), step.end(),
      [](double a, double b) { return std::abs(a) < std::abs(b); }));
    double damping = largest > 2.0 ? 2.0 / largest : 1.0;
    bool advanced = false;
    bool tried_feasible = false;
    bool tried_root = false;
    ++result.iterations;

    // All trial states obey positivity, original bounds and root validity.
    for (int attempt = 0; attempt < max_backtracks; ++attempt, damping *= 0.5)
    {
      const auto n = step_moles(problem, current.moles, step, damping);
      if (!feasible(problem, n)) continue;
      tried_feasible = true;
      ReactiveGibbsState trial;
      if (evaluate(problem, n, workspace, trial, result.density_failures) != EvaluationStatus::valid) continue;
      tried_root = true;
      if (norm(trial) >= norm(current)) continue;
      current = result.attempted = trial;
      advanced = true;
      break;
    }
    // Distinguish infeasibility, failed EOS roots and residual stagnation.
    if (!advanced)
    {
      result.status = !tried_feasible ? "active_limit" : !tried_root ? "invalid_root" : "no_progress";
      return result;
    }
  }
  result.status = "iteration_limit";
  return result;
}

// Compare residual derivatives in exactly the same five logarithmic coordinates as Newton.
auto check_reactive_gibbs_jacobian(const ReactiveGibbsProblem &problem, ReactiveMoles initial) -> double
{
  if (!valid_problem(problem)) return std::numeric_limits<double>::infinity();
  Workspace workspace;
  ReactiveMoles seed;
  ReactiveGibbsState center, plus, minus;
  // Use the same quiet EOS route as the production Newton solve.
  int density_failures = 0;
  if (!interior_seed(problem, initial, seed) ||
      evaluate(problem, seed, workspace, center, density_failures) != EvaluationStatus::valid)
    return std::numeric_limits<double>::infinity();
  double max_error = 0.0;
  constexpr double h = 1.e-4;
  // Perturb one independent coordinate at a time.
  for (std::size_t j = 0; j < 5; ++j)
  {
    ReactiveResidual direction{};
    direction[j] = 1.0;
    const auto n_plus = step_moles(problem, seed, direction, h);
    const auto n_minus = step_moles(problem, seed, direction, -h);
    if (!feasible(problem, n_plus) || !feasible(problem, n_minus) ||
        evaluate(problem, n_plus, workspace, plus, density_failures) != EvaluationStatus::valid ||
        evaluate(problem, n_minus, workspace, minus, density_failures) != EvaluationStatus::valid)
      return std::numeric_limits<double>::infinity();
    // Compare each residual derivative using the larger analytical or numerical scale.
    for (std::size_t i = 0; i < 5; ++i)
    {
      const double numeric = (plus.residual[i] - minus.residual[i]) / (2.0 * h);
      const double analytic = center.jacobian[i][j];
      const double error = std::abs(numeric - analytic) / std::max({1.0, std::abs(numeric), std::abs(analytic)});
      if (!std::isfinite(error)) return std::numeric_limits<double>::infinity();
      max_error = std::max(max_error, error);
    }
  }
  return max_error;
}
