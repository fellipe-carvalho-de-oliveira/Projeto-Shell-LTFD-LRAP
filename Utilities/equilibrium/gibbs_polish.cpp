#include "gibbs_polish.hpp"

#include <numeric>

namespace
{
constexpr double fugacity_tolerance = 1.e-6;
constexpr double gibbs_tolerance = 1.e-9;
constexpr double pressure_target = 1.e-14;
constexpr double roundoff = 32.0 * std::numeric_limits<double>::epsilon();
constexpr int max_iterations = 12;
constexpr int max_backtracks = 24;

// Size EOS buffers for both phases before Newton; vapor reuses their capacity.
struct GibbsWorkspace
{
  explicit GibbsWorkspace(std::size_t n) : dp(n), dt(n), dx(n * n) {}

  Vec<double> dp, dt, dx;
};

// Allocate each state once so the line search only overwrites or swaps buffers.
auto make_state(std::size_t liquid_size) -> GibbsSplitState
{
  GibbsSplitState state;
  state.x.resize(liquid_size);
  state.y.resize(2);
  state.mu_liquid.resize(liquid_size);
  state.mu_vapor.resize(2);
  return state;
}

// Keep fixed ions in the liquid and construct vapor moles by exact component subtraction.
auto feasible(const GibbsPolishProblem &problem, std::array<double, 2> n, double ion_total) noexcept -> bool
{
  return n[0] > 0.0 && n[0] < problem.total_moles[0] &&
         n[1] > 0.0 && n[1] < problem.total_moles[1] && n[0] >= n[1] + ion_total;
}

// Calculate chemical potentials and add the phase's mole derivatives to the split Jacobian.
auto evaluate_phase(const GibbsPolishProblem &problem, int phase, Vec<double> &x, Vec<double> &out_mu,
  double total, double density_seed, PhaseRootQuality &out_root, GibbsWorkspace &workspace,
  std::array<double, 4> &out_jacobian) -> bool
{
  const auto &model = phase == 0 ? problem.liquid : problem.vapor;
  bool density_found = false;
  evaluate_phase_fugacity(phase, out_mu, workspace.dp, workspace.dt, workspace.dx,
    problem.temperature, problem.pressure, x, model.parameters, true, true, density_found,
    problem.sigma_at_temperature, model.sigma_components, problem.kij_at_temperature, model.species,
    &out_root, {pressure_target, density_seed});
  if (!density_found || !phase_root_is_valid(out_root)) return false;

  // Map d ln(phi)/dx to d mu/dn using dx_k/dn_j = (delta_kj - x_k) / total.
  const auto dim = x.size();
  for (std::size_t i = 0; i < 2; ++i)
  {
    const auto *row = workspace.dx.data() + i * dim;
    const double weighted = std::inner_product(x.begin(), x.end(), row, 0.0);
    for (std::size_t j = 0; j < 2; ++j)
    {
      const double ideal = (i == j ? 1.0 / x[i] : 0.0) - 1.0;
      out_jacobian[i * 2 + j] += (ideal + row[j] - weighted) / total;
    }
  }

  // The common RT-scaled pressure term cancels in the residual and is omitted from G.
  for (std::size_t i = 0; i < dim; ++i)
    out_mu[i] += std::log(x[i]);
  return true;
}

// Rebuild fractions and evaluate the EOS independently of the SLSQP objective cache.
auto evaluate(const GibbsPolishProblem &problem, std::array<double, 2> n, double ion_total,
  std::array<double, 2> density_seeds, GibbsWorkspace &workspace, GibbsSplitState &out_state) -> bool
{
  out_state.liquid_moles = n;
  out_state.residual_norm = out_state.gibbs = std::numeric_limits<double>::quiet_NaN();
  const std::array<double, 2> vapor_moles{problem.total_moles[0] - n[0], problem.total_moles[1] - n[1]};
  out_state.liquid_total = n[0] + (n[1] + ion_total);
  out_state.vapor_total = vapor_moles[0] + vapor_moles[1];
  if (!std::isfinite(out_state.liquid_total) || !std::isfinite(out_state.vapor_total)) return false;

  // Reconstruct the material balance and both composition normalizations after rounding.
  out_state.balance_error = 0.0;
  for (std::size_t i = 0; i < 2; ++i)
  {
    out_state.x[i] = n[i] / out_state.liquid_total;
    out_state.y[i] = vapor_moles[i] / out_state.vapor_total;
    const double recovered = out_state.x[i] * out_state.liquid_total + out_state.y[i] * out_state.vapor_total;
    out_state.balance_error = std::max(out_state.balance_error, std::abs(recovered / problem.total_moles[i] - 1.0));
  }
  for (std::size_t i = 0; i < problem.ion_moles.size(); ++i)
  {
    const double fraction = problem.ion_moles[i] / out_state.liquid_total;
    out_state.x[i + 2] = fraction;
    const double recovered = fraction * out_state.liquid_total;
    out_state.balance_error = std::max(out_state.balance_error, std::abs(recovered / problem.ion_moles[i] - 1.0));
  }
  out_state.balance_error = std::max({out_state.balance_error,
    std::abs(std::accumulate(out_state.x.begin(), out_state.x.end(), 0.0) - 1.0),
    std::abs(out_state.y[0] + out_state.y[1] - 1.0)});

  // Both phase Hessians add because dn_vapor/dn_liquid = -I and r = mu_liquid - mu_vapor.
  out_state.jacobian.fill(0.0);
  if (!evaluate_phase(problem, 0, out_state.x, out_state.mu_liquid, out_state.liquid_total,
        density_seeds[0], out_state.roots[0], workspace, out_state.jacobian) ||
      !evaluate_phase(problem, 1, out_state.y, out_state.mu_vapor, out_state.vapor_total,
        density_seeds[1], out_state.roots[1], workspace, out_state.jacobian))
    return false;

  // Sum n_i mu_i in the same component order as the SLSQP objective.
  double gibbs = n[0] * out_state.mu_liquid[0] + n[1] * out_state.mu_liquid[1];
  for (std::size_t i = 0; i < problem.ion_moles.size(); ++i)
    gibbs += problem.ion_moles[i] * out_state.mu_liquid[i + 2];
  for (std::size_t i = 0; i < 2; ++i)
  {
    gibbs += vapor_moles[i] * out_state.mu_vapor[i];
    out_state.residual[i] = out_state.mu_liquid[i] - out_state.mu_vapor[i];
  }
  if (!std::isfinite(gibbs) || !std::isfinite(out_state.residual[0]) || !std::isfinite(out_state.residual[1]))
    return false;
  out_state.gibbs = gibbs;
  out_state.residual_norm = std::max(std::abs(out_state.residual[0]), std::abs(out_state.residual[1]));
  return true;
}

// Scale the 2x2 system before testing its determinant and solving J step = -residual.
auto newton_step(const GibbsSplitState &state, std::array<double, 2> &out_step) noexcept -> bool
{
  const auto &[a, b, c, d] = state.jacobian;
  const double scale = std::max({std::abs(a), std::abs(b), std::abs(c), std::abs(d)});
  if (!(scale > 0.0) || !std::isfinite(scale)) return false;
  const double as = a / scale, bs = b / scale, cs = c / scale, ds = d / scale;
  const double det = std::fma(as, ds, -bs * cs);
  if (!std::isfinite(det) || std::abs(det) <= roundoff) return false;
  const double u = -state.residual[0] / scale, v = -state.residual[1] / scale;
  out_step = {(ds * u - bs * v) / det, (as * v - cs * u) / det};
  return std::isfinite(out_step[0]) && std::isfinite(out_step[1]);
}

// Account for the pressure change from rounding each root to a nearby representable density.
auto preserves_pressure(const GibbsSplitState &initial, const GibbsSplitState &trial, double pressure) noexcept -> bool
{
  for (std::size_t i = 0; i < initial.roots.size(); ++i)
  {
    const auto &root = trial.roots[i];
    const double allowance = roundoff * std::max(1.0, root.density * (root.pd / pressure));
    if (std::abs(root.pressure_error) > std::abs(initial.roots[i].pressure_error) + allowance)
      return false;
  }
  return true;
}

// Guard phase dimensions and the domain of the logarithms before evaluating the EOS.
auto valid_problem(const GibbsPolishProblem &problem) noexcept -> bool
{
  return std::isfinite(problem.temperature) && problem.temperature > 0.0 &&
         std::isfinite(problem.pressure) && problem.pressure > 0.0 &&
         std::isfinite(problem.total_moles[0]) && std::isfinite(problem.total_moles[1]) &&
         problem.liquid.parameters.m.size() == problem.ion_moles.size() + 2 &&
         problem.vapor.parameters.m.size() == 2 &&
         std::all_of(problem.ion_moles.begin(), problem.ion_moles.end(), [](double n) { return n > 0.0 && std::isfinite(n); });
}
}

// Use the production evaluator without Newton so diagnostics can perturb the split.
auto evaluate_gibbs_split(const GibbsPolishProblem &problem, std::array<double, 2> liquid_moles)
  -> GibbsSplitState
{
  auto state = make_state(problem.ion_moles.size() + 2);
  state.liquid_moles = liquid_moles;
  const double ion_total = std::accumulate(problem.ion_moles.begin(), problem.ion_moles.end(), 0.0);
  if (valid_problem(problem) && feasible(problem, liquid_moles, ion_total))
  {
    GibbsWorkspace workspace(state.x.size());
    evaluate(problem, liquid_moles, ion_total, {}, workspace, state);
  }
  return state;
}

// Run damped Newton on the two liquid mole amounts while retaining the original state on failure.
auto polish_gibbs_split(const GibbsPolishProblem &problem, std::array<double, 2> liquid_moles)
  -> GibbsPolishResult
{
  GibbsPolishResult result;
  result.state.liquid_moles = liquid_moles;
  if (!valid_problem(problem)) return result;

  // Preserve the input split when its positivity or water-fraction bound is active.
  const double ion_total = std::accumulate(problem.ion_moles.begin(), problem.ion_moles.end(), 0.0);
  if (!feasible(problem, liquid_moles, ion_total))
  {
    result.status = GibbsPolishStatus::active_limit;
    return result;
  }

  // Evaluate the SLSQP split and warm the EOS buffers before starting Newton.
  const auto liquid_size = problem.ion_moles.size() + 2;
  GibbsWorkspace workspace(liquid_size);
  result.state = make_state(liquid_size);
  if (!evaluate(problem, liquid_moles, ion_total, {}, workspace, result.state)) return result;
  result.residual_before = result.state.residual_norm;
  result.gibbs_before = result.state.gibbs;
  result.beta_before = result.state.beta();
  if (result.residual_before <= fugacity_tolerance)
  {
    result.status = GibbsPolishStatus::already_converged;
    return result;
  }

  // Keep a separate accepted iterate and line-search buffer so rejected steps leave no output changes.
  auto current = result.state;
  auto trial = make_state(liquid_size);
  while (result.iterations < max_iterations)
  {
    std::array<double, 2> step{};
    if (!newton_step(current, step))
    {
      result.status = GibbsPolishStatus::singular_jacobian;
      return result;
    }
    ++result.iterations;

    // Halve the Newton step until the residual falls on the same stable pressure branches.
    const std::array<double, 2> seeds{current.roots[0].density, current.roots[1].density};
    bool tried_feasible = false;
    bool tried_valid_root = false;
    bool advanced = false;
    double damping = 1.0;
    for (int attempt = 0; attempt < max_backtracks; ++attempt, damping *= 0.5)
    {
      const std::array<double, 2> n{current.liquid_moles[0] + damping * step[0],
                                    current.liquid_moles[1] + damping * step[1]};
      if (n == current.liquid_moles)
      {
        if (attempt == 0)
        {
          result.status = GibbsPolishStatus::no_progress;
          return result;
        }
        break;
      }
      if (!feasible(problem, n, ion_total)) continue;
      tried_feasible = true;
      if (!evaluate(problem, n, ion_total, seeds, workspace, trial)) continue;
      tried_valid_root = true;
      if (trial.residual_norm >= current.residual_norm ||
          trial.balance_error > result.state.balance_error + roundoff ||
          !preserves_pressure(result.state, trial, problem.pressure))
        continue;

      // Publish only a converged split that also preserves the original Gibbs objective.
      if (trial.residual_norm <= fugacity_tolerance)
      {
        if (trial.gibbs - result.gibbs_before > gibbs_tolerance * std::abs(result.gibbs_before)) continue;
        result.state = std::move(trial);
        result.status = GibbsPolishStatus::converged;
        return result;
      }
      std::swap(current, trial);
      advanced = true;
      break;
    }

    // Distinguish a blocked domain or lost density branch from a non-improving residual.
    if (!advanced)
    {
      result.status = !tried_feasible ? GibbsPolishStatus::active_limit
                    : !tried_valid_root ? GibbsPolishStatus::invalid_root
                    : GibbsPolishStatus::no_progress;
      return result;
    }
  }
  result.status = GibbsPolishStatus::no_progress;
  return result;
}

// Stable labels for the MgCl2 optimization report.
auto gibbs_polish_status_name(GibbsPolishStatus status) noexcept -> std::string_view
{
  switch (status)
  {
    case GibbsPolishStatus::converged: return "converged";
    case GibbsPolishStatus::already_converged: return "already_converged";
    case GibbsPolishStatus::active_limit: return "active_limit";
    case GibbsPolishStatus::singular_jacobian: return "singular_jacobian";
    case GibbsPolishStatus::invalid_root: return "invalid_root";
    case GibbsPolishStatus::no_progress: return "no_progress";
  }
  return "unknown";
}
