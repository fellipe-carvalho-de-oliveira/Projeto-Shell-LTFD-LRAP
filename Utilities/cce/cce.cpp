#include "cce.hpp"
#include <cstdlib>
#include <iostream>
#include <sstream>

namespace
{
enum class CCEPhaseSelection
{
  Liquid,
  Vapor
};

struct CCEPhaseState
{
  bool valid = false;
  double molar_density = 0.;
  double molar_volume = 0.;
  double kappaT = 0.;
};

// Enable verbose CCE tracing only when a diagnostic environment variable requests it.
auto cce_trace_enabled() -> bool
{
  const auto *trace_env = std::getenv("PAPER_CCE_TRACE");
  return trace_env && (String(trace_env) != "0");
}

// Optionally restrict the trace to one isotherm so the logs stay focused.
auto cce_trace_matches_temperature(double T_K) -> bool
{
  const auto *target_env = std::getenv("PAPER_CCE_TRACE_T_C");
  if (!target_env)
    return true;
  const auto target_T_C = std::strtod(target_env, nullptr);
  return std::isfinite(target_T_C) && (std::abs((T_K - 273.15) - target_T_C) <= 1.e-8);
}

// Stream CCE diagnostics directly to stdout because the driver already captures it per case.
auto cce_trace(double T_K, const String &message) -> void
{
  if (!cce_trace_enabled() || !cce_trace_matches_temperature(T_K))
    return;
  std::cout << message << '\n';
  std::cout.flush();
}

// Normalize compositions locally so downstream equilibrium solvers receive consistent inputs.
auto normalize_composition(Vec<double> &composition) -> bool
{
  const auto sum = std::accumulate(composition.begin(), composition.end(), 0.0);
  if ((!std::isfinite(sum)) || (sum <= 0.))
    return false;

  for (auto &value : composition)
    value /= sum;

  return true;
}

// Store phase compositions only when the caller explicitly requests them.
auto store_phase_composition(Vec<double> &destination, const Vec<double> &source,
  bool store_values) -> void
{
  if (store_values)
    destination = source;
  else
    destination.clear();
}

// Evaluate a single liquid or vapor state from the appropriate density root at fixed T and P.
auto evaluate_phase_state(CCEPhaseState &state, double T, double P,
  Vec<double> &composition, param &parameters, CCEPhaseSelection phase_selection,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> bool
{
  result_T_P properties_TP;
  pcsaftProp properties_Trho;
  pcsaft_T_P(properties_TP, T, P, composition, parameters, sigma_function_of_T,
    SigmaComponents, kij_function_of_T, components);
  if (properties_TP.rho.empty())
    return false;

  const auto rho = (phase_selection == CCEPhaseSelection::Liquid)
    ? properties_TP.rho.back()
    : properties_TP.rho.front();
  if ((!std::isfinite(rho)) || (rho <= 0.))
    return false;

  pcsaft_T_rho(properties_Trho, T, rho, composition, parameters,
    sigma_function_of_T, SigmaComponents, kij_function_of_T, components);

  state.valid = true;
  state.molar_density = rho;
  state.molar_volume = 1. / rho;
  state.kappaT = properties_Trho.kappaT;
  return std::isfinite(state.kappaT);
}

// Build a robust bubble-pressure seed by scanning the requested pressure window for a root-count change.
auto infer_bubble_pressure_guess(double &bubble_pressure_guess, double T,
  const Vec<double> &pressures, Vec<double> &z_feed, param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> bool
{
  if (pressures.empty())
    return false;

  // Trace the start of the pressure-window scan used to seed the bubble-point solve.
  {
    std::ostringstream stream;
    stream << "[CCE_TRACE] infer_bubble_guess_start T_C=" << (T - 273.15)
           << " n_pressures=" << pressures.size();
    cce_trace(T, stream.str());
  }

  result_T_P properties_TP;
  auto previous_roots = -1;
  auto previous_pressure = 0.;
  auto highest_pressure_with_multiple_roots = -1.;

  for (const auto pressure : pressures)
  {
    auto z_trial = z_feed;
    pcsaft_T_P(properties_TP, T, pressure, z_trial, parameters, sigma_function_of_T,
      SigmaComponents, kij_function_of_T, components);
    const auto root_count = static_cast<int>(properties_TP.rho.size());

    if (root_count > 1)
      highest_pressure_with_multiple_roots = pressure;

    if ((previous_roots >= 0) && (previous_roots != root_count))
    {
      bubble_pressure_guess = 0.5 * (previous_pressure + pressure);
      // Trace the first detected root-count transition because it defines the bubble-pressure seed.
      {
        std::ostringstream stream;
        stream << "[CCE_TRACE] infer_bubble_guess_transition T_C=" << (T - 273.15)
               << " previous_pressure=" << previous_pressure
               << " pressure=" << pressure
               << " previous_roots=" << previous_roots
               << " roots=" << root_count
               << " seed=" << bubble_pressure_guess;
        cce_trace(T, stream.str());
      }
      return std::isfinite(bubble_pressure_guess) && (bubble_pressure_guess > 0.);
    }

    previous_roots = root_count;
    previous_pressure = pressure;
  }

  if (highest_pressure_with_multiple_roots > 0.)
  {
    bubble_pressure_guess = highest_pressure_with_multiple_roots;
    // Trace the fallback seed when no explicit transition was detected during the scan.
    {
      std::ostringstream stream;
      stream << "[CCE_TRACE] infer_bubble_guess_fallback_two_roots T_C=" << (T - 273.15)
             << " seed=" << bubble_pressure_guess;
      cce_trace(T, stream.str());
    }
    return true;
  }

  // Keep the fallback seed inside the scanned window so the bubble solve does not start from the lowest pressure point.
  const auto [min_pressure_it, max_pressure_it] =
    std::minmax_element(pressures.begin(), pressures.end());
  const auto lowest_pressure = *min_pressure_it;
  const auto highest_pressure = *max_pressure_it;
  bubble_pressure_guess = 0.5 * (lowest_pressure + highest_pressure);
  if ((!std::isfinite(bubble_pressure_guess)) || (bubble_pressure_guess <= 0.))
    bubble_pressure_guess = highest_pressure;
  // Trace the interior-window fallback used when the scan stays monophasic across the whole range.
  {
    std::ostringstream stream;
    stream << "[CCE_TRACE] infer_bubble_guess_fallback_window_midpoint T_C=" << (T - 273.15)
           << " lowest_pressure=" << lowest_pressure
           << " highest_pressure=" << highest_pressure
           << " seed=" << bubble_pressure_guess;
    cce_trace(T, stream.str());
  }
  return std::isfinite(bubble_pressure_guess) && (bubble_pressure_guess > 0.);
}

// Estimate the incipient vapor composition from fugacity ratios at the pressure seed when possible.
auto build_initial_bubble_vapor_guess(Vec<double> &y_vap_guess, double T,
  double P_guess, Vec<double> &z_feed, param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  result_T_P properties_TP;
  pcsaftProp liquid_properties, vapor_properties;
  y_vap_guess = z_feed;
  auto z_trial = z_feed;
  pcsaft_T_P(properties_TP, T, P_guess, z_trial, parameters, sigma_function_of_T,
    SigmaComponents, kij_function_of_T, components);
  if (properties_TP.rho.size() < 2)
    return;

  pcsaft_T_rho(liquid_properties, T, properties_TP.rho.back(), z_trial, parameters,
    sigma_function_of_T, SigmaComponents, kij_function_of_T, components);
  pcsaft_T_rho(vapor_properties, T, properties_TP.rho.front(), z_trial, parameters,
    sigma_function_of_T, SigmaComponents, kij_function_of_T, components);

  auto sum_y = 0.;
  for (auto i = 0U; i < y_vap_guess.size(); ++i)
  {
    const auto K = std::exp(liquid_properties.ln_fugacity_coefficients[i] -
      vapor_properties.ln_fugacity_coefficients[i]);
    y_vap_guess[i] = z_feed[i] * K;
    sum_y += y_vap_guess[i];
  }

  if ((std::isfinite(sum_y)) && (sum_y > 0.))
    normalize_composition(y_vap_guess);
}

// Decide whether a pressure point should still be treated as monophasic liquid.
auto is_monophasic_liquid_pressure(double pressure, double bubble_pressure,
  double relative_tolerance) -> bool
{
  const auto threshold = bubble_pressure * (1. - relative_tolerance);
  return pressure >= threshold;
}

// Store one monophasic liquid point using the overall feed as the liquid composition.
auto fill_monophasic_point(CCEPoint &point, double T, double P, Vec<double> &z_feed,
  param &parameters, bool store_phase_compositions,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> bool
{
  // Trace monophasic point evaluation because a stalled CCE can still spend time in state evaluation.
  {
    std::ostringstream stream;
    stream << "[CCE_TRACE] monophasic_point_start T_C=" << (T - 273.15)
           << " P_psia=" << (P * 14.696 / 101325.);
    cce_trace(T, stream.str());
  }
  CCEPhaseState liquid_state;
  auto z_trial = z_feed;
  if (!evaluate_phase_state(liquid_state, T, P, z_trial, parameters,
      CCEPhaseSelection::Liquid, sigma_function_of_T, SigmaComponents,
      kij_function_of_T, components))
    return false;

  point.valid = true;
  point.is_two_phase = false;
  point.P = P;
  point.beta_molar = 0.;
  point.beta_volumetric = 0.;
  point.total_molar_density = liquid_state.molar_density;
  point.total_molar_volume = liquid_state.molar_volume;
  point.liquid_molar_density = liquid_state.molar_density;
  point.liquid_molar_volume = liquid_state.molar_volume;
  point.liquid_kappaT = liquid_state.kappaT;
  point.vapor_molar_density = 0.;
  point.vapor_molar_volume = 0.;
  point.vapor_kappaT = 0.;
  store_phase_composition(point.x_liq, z_feed, store_phase_compositions);
  point.y_vap.clear();
  // Trace successful monophasic completion to delimit this pressure point in the log.
  {
    std::ostringstream stream;
    stream << "[CCE_TRACE] monophasic_point_end T_C=" << (T - 273.15)
           << " P_psia=" << (P * 14.696 / 101325.)
           << " rho=" << point.total_molar_density;
    cce_trace(T, stream.str());
  }
  return true;
}

// Store one two-phase CCE point by combining the phase molar volumes returned by the flash calculation.
auto fill_twophase_point(CCEPoint &point, double T, double P, Vec<double> &z_feed,
  Vec<double> &lnK, Vec<double> &x_liq, Vec<double> &y_vap, param &parameters,
  FlashOpts &flash_opts, bool store_phase_compositions,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> bool
{
  auto beta = 0.5;
  auto niter_newton = 0;
  auto z_flash = z_feed;
  // Trace entry into the two-phase flash, which is the main suspected CCE hotspot.
  {
    std::ostringstream stream;
    stream << "[CCE_TRACE] twophase_flash_start T_C=" << (T - 273.15)
           << " P_psia=" << (P * 14.696 / 101325.)
           << " beta_guess=" << beta;
    cce_trace(T, stream.str());
  }
  flashAtConst_T_and_P_finding_beta(lnK, T, P, x_liq, y_vap, z_flash, beta,
    parameters, flash_opts, niter_newton, sigma_function_of_T, SigmaComponents,
    kij_function_of_T, components);
  // Trace the raw flash exit before any postchecks reject the point.
  {
    std::ostringstream stream;
    stream << "[CCE_TRACE] twophase_flash_end T_C=" << (T - 273.15)
           << " P_psia=" << (P * 14.696 / 101325.)
           << " beta=" << beta
           << " niter_newton=" << niter_newton;
    cce_trace(T, stream.str());
  }
  if ((!std::isfinite(beta)) || (beta < 0.) || (beta > 1.))
    return false;
  if ((!normalize_composition(x_liq)) || (!normalize_composition(y_vap)))
    return false;

  CCEPhaseState liquid_state, vapor_state;
  auto x_trial = x_liq;
  auto y_trial = y_vap;
  if (!evaluate_phase_state(liquid_state, T, P, x_trial, parameters,
      CCEPhaseSelection::Liquid, sigma_function_of_T, SigmaComponents,
      kij_function_of_T, components))
    return false;
  if (!evaluate_phase_state(vapor_state, T, P, y_trial, parameters,
      CCEPhaseSelection::Vapor, sigma_function_of_T, SigmaComponents,
      kij_function_of_T, components))
    return false;

  point.valid = true;
  point.is_two_phase = true;
  point.P = P;
  point.beta_molar = beta;
  point.liquid_molar_density = liquid_state.molar_density;
  point.liquid_molar_volume = liquid_state.molar_volume;
  point.liquid_kappaT = liquid_state.kappaT;
  point.vapor_molar_density = vapor_state.molar_density;
  point.vapor_molar_volume = vapor_state.molar_volume;
  point.vapor_kappaT = vapor_state.kappaT;
  point.total_molar_volume = (1. - beta) * liquid_state.molar_volume +
    beta * vapor_state.molar_volume;
  if ((!std::isfinite(point.total_molar_volume)) || (point.total_molar_volume <= 0.))
    return false;
  point.total_molar_density = 1. / point.total_molar_volume;
  point.beta_volumetric = beta * vapor_state.molar_volume / point.total_molar_volume;
  store_phase_composition(point.x_liq, x_liq, store_phase_compositions);
  store_phase_composition(point.y_vap, y_vap, store_phase_compositions);
  // Trace successful two-phase point completion to delimit the expensive flash path.
  {
    std::ostringstream stream;
    stream << "[CCE_TRACE] twophase_point_end T_C=" << (T - 273.15)
           << " P_psia=" << (P * 14.696 / 101325.)
           << " beta_vol=" << point.beta_volumetric
           << " rho_total=" << point.total_molar_density;
    cce_trace(T, stream.str());
  }
  return std::isfinite(point.beta_volumetric);
}
} // namespace

auto createCCEOpts(CCEOpts &opts, bool EvalAnalyticalJacobian, int MaxNewtonIter,
  double NewtonTol, bool Verbose, CCEReferenceVolumeMode reference_volume_mode,
  bool store_phase_compositions, double bubble_pressure_guess,
  double bubble_pressure_relative_tolerance) -> void
{
  // Reuse the flash configuration pattern already adopted by the equilibrium utilities.
  createFlashOpts(opts.flash, EvalAnalyticalJacobian, MaxNewtonIter, NewtonTol,
    Verbose);
  opts.reference_volume_mode = reference_volume_mode;
  opts.store_phase_compositions = store_phase_compositions;
  opts.bubble_pressure_guess = bubble_pressure_guess;
  opts.bubble_pressure_relative_tolerance = bubble_pressure_relative_tolerance;
}

auto computeCCE(CCEResult &result, double T, const Vec<double> &pressures,
  const Vec<double> &z, param &parameters, const CCEOpts &opts,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> bool
{
  // Trace the top-level CCE entry before any state is mutated.
  {
    std::ostringstream stream;
    stream << "[CCE_TRACE] computeCCE_start T_C=" << (T - 273.15)
           << " n_pressures=" << pressures.size();
    cce_trace(T, stream.str());
  }
  // Reset the output object so partial runs never leak stale values to the caller.
  result = {};
  result.T = T;
  result.z_feed = z;
  if ((pressures.empty()) || (!normalize_composition(result.z_feed)))
    return false;

  // Pre-allocate the point array once because CCE scans are naturally sequential.
  const auto n_points = pressures.size();
  result.points.resize(n_points);
  Vec<std::size_t> sorted_indices(n_points);
  std::iota(sorted_indices.begin(), sorted_indices.end(), static_cast<std::size_t>(0));
  std::sort(sorted_indices.begin(), sorted_indices.end(),
    [&](std::size_t lhs, std::size_t rhs)
    {
      return pressures[lhs] > pressures[rhs];
    });

  // Build a descending pressure sequence for robust continuation from high pressure to low pressure.
  Vec<double> sorted_pressures;
  sorted_pressures.reserve(n_points);
  for (const auto index : sorted_indices)
    sorted_pressures.push_back(pressures[index]);

  // Determine a bubble-pressure seed from the caller or by scanning the requested pressure window.
  auto bubble_pressure = opts.bubble_pressure_guess;
  auto z_feed = result.z_feed;
  if (!(std::isfinite(bubble_pressure) && (bubble_pressure > 0.)))
  {
    if (!infer_bubble_pressure_guess(bubble_pressure, T, sorted_pressures, z_feed,
        parameters, sigma_function_of_T, SigmaComponents, kij_function_of_T,
        components))
      return false;
  }
  // Trace the seed that will be passed to the explicit Bubble_P solve.
  {
    std::ostringstream stream;
    stream << "[CCE_TRACE] bubble_seed_ready T_C=" << (T - 273.15)
           << " seed_psia=" << (bubble_pressure * 14.696 / 101325.);
    cce_trace(T, stream.str());
  }

  // Build the bubble-point initial guesses and solve the bubble pressure once for the whole CCE curve.
  auto bubble_x_liq = result.z_feed;
  auto bubble_y_vap = result.z_feed;
  Vec<double> lnK(result.z_feed.size(), 0.);
  if ((opts.bubble_y_vap_guess.size() == result.z_feed.size()) &&
      std::all_of(opts.bubble_y_vap_guess.begin(), opts.bubble_y_vap_guess.end(),
        [](double value) { return std::isfinite(value) && (value >= 0.); }))
  {
    bubble_y_vap = opts.bubble_y_vap_guess;
    if (!normalize_composition(bubble_y_vap))
      return false;
  }
  else
  {
    build_initial_bubble_vapor_guess(bubble_y_vap, T, bubble_pressure, z_feed,
      parameters, sigma_function_of_T, SigmaComponents, kij_function_of_T,
      components);
  }
  // Trace the explicit bubble-point solve that warms the whole CCE continuation path.
  {
    std::ostringstream stream;
    stream << "[CCE_TRACE] bubble_solve_start T_C=" << (T - 273.15)
           << " seed_psia=" << (bubble_pressure * 14.696 / 101325.);
    cce_trace(T, stream.str());
  }
  Bubble_P(lnK, T, bubble_pressure, bubble_x_liq, bubble_y_vap, parameters,
    sigma_function_of_T, SigmaComponents, kij_function_of_T, components);
  {
    std::ostringstream stream;
    stream << "[CCE_TRACE] bubble_solve_end T_C=" << (T - 273.15)
           << " bubble_psia=" << (bubble_pressure * 14.696 / 101325.);
    cce_trace(T, stream.str());
  }
  if ((!std::isfinite(bubble_pressure)) || (bubble_pressure <= 0.))
    return false;
  if (!normalize_composition(bubble_x_liq))
    return false;
  if (!normalize_composition(bubble_y_vap))
    return false;

  result.bubble_pressure = bubble_pressure;
  result.bubble_x_liq = bubble_x_liq;
  store_phase_composition(result.bubble_y_vap, bubble_y_vap,
    opts.store_phase_compositions);

  // Evaluate the bubble-point liquid state because it is the default reference volume for CCE.
  CCEPhaseState bubble_liquid_state;
  auto bubble_x_trial = bubble_x_liq;
  // Trace the reference-state evaluation because it is the first post-bubble thermodynamic call.
  cce_trace(T, "[CCE_TRACE] bubble_liquid_state_start");
  if (!evaluate_phase_state(bubble_liquid_state, T, bubble_pressure, bubble_x_trial,
      parameters, CCEPhaseSelection::Liquid, sigma_function_of_T,
      SigmaComponents, kij_function_of_T, components))
    return false;
  cce_trace(T, "[CCE_TRACE] bubble_liquid_state_end");

  // Continue the flash path from the bubble solution so the composition guesses stay warm.
  auto x_liq = bubble_x_liq;
  auto y_vap = bubble_y_vap;
  auto flash_opts = opts.flash;
  auto sorted_rank = std::size_t{0};
  for (const auto index : sorted_indices)
  {
    sorted_rank++;
    const auto pressure = pressures[index];
    if ((!std::isfinite(pressure)) || (pressure <= 0.))
      return false;

    // Trace every pressure-point entry so stalled runs can be mapped to one pressure rank.
    {
      std::ostringstream stream;
      stream << "[CCE_TRACE] point_start T_C=" << (T - 273.15)
             << " rank=" << sorted_rank << '/' << sorted_indices.size()
             << " P_psia=" << (pressure * 14.696 / 101325.);
      cce_trace(T, stream.str());
    }
    auto &point = result.points[index];
    if (is_monophasic_liquid_pressure(pressure, bubble_pressure,
        opts.bubble_pressure_relative_tolerance))
    {
      cce_trace(T, "[CCE_TRACE] point_mode=monophasic");
      if (!fill_monophasic_point(point, T, pressure, result.z_feed, parameters,
          opts.store_phase_compositions, sigma_function_of_T, SigmaComponents,
          kij_function_of_T, components))
        return false;
      x_liq = bubble_x_liq;
      y_vap = bubble_y_vap;
    }
    else
    {
      cce_trace(T, "[CCE_TRACE] point_mode=twophase");
      if (!fill_twophase_point(point, T, pressure, result.z_feed, lnK, x_liq,
          y_vap, parameters, flash_opts, opts.store_phase_compositions,
          sigma_function_of_T, SigmaComponents, kij_function_of_T, components))
        return false;
    }
    {
      std::ostringstream stream;
      stream << "[CCE_TRACE] point_end T_C=" << (T - 273.15)
             << " rank=" << sorted_rank << '/' << sorted_indices.size()
             << " P_psia=" << (pressure * 14.696 / 101325.)
             << " Vrel=" << point.relative_volume
             << " valid=" << (point.valid ? 1 : 0);
      cce_trace(T, stream.str());
    }
  }

  // Select the volume reference only after every point has been evaluated.
  if (opts.reference_volume_mode == CCEReferenceVolumeMode::BubblePointLiquid)
  {
    result.reference_pressure = bubble_pressure;
    result.reference_molar_volume = bubble_liquid_state.molar_volume;
  }
  else
  {
    const auto &reference_point = result.points[sorted_indices.front()];
    if ((!reference_point.valid) || (reference_point.total_molar_volume <= 0.))
      return false;
    result.reference_pressure = reference_point.P;
    result.reference_molar_volume = reference_point.total_molar_volume;
  }
  if ((!std::isfinite(result.reference_molar_volume)) ||
      (result.reference_molar_volume <= 0.))
    return false;

  // Convert absolute molar volumes into the relative CCE observable required by the paper workflow.
  for (auto &point : result.points)
  {
    if ((!point.valid) || (!std::isfinite(point.total_molar_volume)))
      return false;
    point.relative_volume = point.total_molar_volume / result.reference_molar_volume;
  }

  // Trace the successful end of the whole CCE curve evaluation.
  cce_trace(T, "[CCE_TRACE] computeCCE_end status=ok");
  result.converged = true;
  return true;
}
