#include "relative_volume_parameter_derivatives.hpp"

#include "../equilibrium/bubble_parameter_derivatives.hpp"
#include "../equilibrium/flash_parameter_derivatives.hpp"
#include "../../PCSAFT/pressure_parameter_derivatives.hpp"

namespace
{
// Store fixed-TP density and pressure sensitivities for one phase branch.
struct FixedTPPhaseDerivatives
{
  bool valid = false;
  String status;
  double rho = std::numeric_limits<double>::quiet_NaN();
  double molar_volume = std::numeric_limits<double>::quiet_NaN();
  double PD = std::numeric_limits<double>::quiet_NaN();
  Vec<double> dP_dm;
  Vec<double> dP_dsigma;
  Vec<double> dP_depsilon;
  Vec<double> dP_dkij;
};

// Normalize a local composition copy before passing it to equilibrium solvers.
auto normalize_local_composition(Vec<double> &io_x) -> bool
{
  const auto sum = std::accumulate(io_x.begin(), io_x.end(), 0.0);
  if (!(sum > 0.0) || !std::isfinite(sum))
    return false;
  for (auto &x_i : io_x)
    x_i /= sum;
  return true;
}

// Select the liquid or vapor density root at fixed T and P.
auto select_phase_density_root(const result_T_P &props_TP, bool liquid_phase,
  double &out_rho) -> bool
{
  if (props_TP.rho.empty())
    return false;
  const auto rho_it = liquid_phase ?
    std::max_element(props_TP.rho.begin(), props_TP.rho.end()) :
    std::min_element(props_TP.rho.begin(), props_TP.rho.end());
  out_rho = *rho_it;
  return (out_rho > 0.0) && std::isfinite(out_rho);
}

// Evaluate one fixed-TP phase branch and expose dP/dtheta at fixed rho and composition.
auto evaluate_fixed_tp_phase_derivatives(FixedTPPhaseDerivatives &out_phase,
  bool liquid_phase, double T, double P, const Vec<double> &composition,
  const param &parameters, pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T, const Vec<String> &components) -> bool
{
  out_phase = FixedTPPhaseDerivatives{};
  auto x_local = composition;
  auto parameters_local = parameters;
  if (!normalize_local_composition(x_local))
  {
    out_phase.status = "invalid_composition";
    return false;
  }

  // Resolve the production density root for the requested phase at fixed T,P,x.
  result_T_P props_TP;
  pcsaft_T_P(props_TP, T, P, x_local, parameters_local, sigma_function_of_T,
    SigmaComponents, kij_function_of_T, components);
  double rho = 0.0;
  if (!select_phase_density_root(props_TP, liquid_phase, rho))
  {
    out_phase.status = "density_root_unavailable";
    return false;
  }

  // Re-evaluate PC-SAFT at the selected root to obtain PD for implicit density derivatives.
  pcsaftProp props_Trho;
  pcsaft_T_rho(props_Trho, T, rho, x_local, parameters_local,
    sigma_function_of_T, SigmaComponents, kij_function_of_T, components);
  if (!std::isfinite(props_Trho.PD) || (std::abs(props_Trho.PD) <= 1.0e-20))
  {
    out_phase.status = "invalid_PD";
    return false;
  }

  // Pull analytical pressure derivatives from the validated stage-06 primitive.
  PressureParameterDerivativesResult pressure_result;
  if (!evaluate_pressure_parameter_derivatives_analytic(pressure_result, T, rho,
      x_local, parameters_local) || !pressure_result.valid)
  {
    out_phase.status = pressure_result.status.empty() ?
      String("pressure_derivatives_unavailable") : pressure_result.status;
    return false;
  }

  out_phase.valid = true;
  out_phase.status = "ok";
  out_phase.rho = rho;
  out_phase.molar_volume = 1.0 / rho;
  out_phase.PD = props_Trho.PD;
  out_phase.dP_dm = pressure_result.dP_dm;
  out_phase.dP_dsigma = pressure_result.dP_dsigma;
  out_phase.dP_depsilon = pressure_result.dP_depsilon;
  out_phase.dP_dkij = pressure_result.dP_dkij;
  return true;
}

// Infer a bubble-pressure seed from the same pressure-window root-count logic used by computeCCE().
auto infer_bubble_pressure_guess_for_vrel(double &out_guess, double T,
  const Vec<double> &pressures, const Vec<double> &z, const param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T, const Vec<String> &components) -> bool
{
  if (pressures.empty())
    return false;

  // Scan pressures in descending order so the inferred seed follows the CCE continuation direction.
  Vec<double> sorted_pressures = pressures;
  std::sort(sorted_pressures.begin(), sorted_pressures.end(), std::greater<double>());
  auto previous_roots = -1;
  auto previous_pressure = 0.0;
  auto highest_pressure_with_multiple_roots = -1.0;
  auto parameters_local = parameters;

  for (const auto pressure : sorted_pressures)
  {
    auto z_trial = z;
    result_T_P props_TP;
    pcsaft_T_P(props_TP, T, pressure, z_trial, parameters_local,
      sigma_function_of_T, SigmaComponents, kij_function_of_T, components);
    const auto root_count = static_cast<int>(props_TP.rho.size());
    if (root_count > 1)
      highest_pressure_with_multiple_roots = pressure;
    if ((previous_roots >= 0) && (previous_roots != root_count))
    {
      out_guess = 0.5 * (previous_pressure + pressure);
      return (out_guess > 0.0) && std::isfinite(out_guess);
    }
    previous_roots = root_count;
    previous_pressure = pressure;
  }

  if (highest_pressure_with_multiple_roots > 0.0)
  {
    out_guess = highest_pressure_with_multiple_roots;
    return true;
  }

  const auto [min_it, max_it] = std::minmax_element(sorted_pressures.begin(),
    sorted_pressures.end());
  out_guess = 0.5 * (*min_it + *max_it);
  return (out_guess > 0.0) && std::isfinite(out_guess);
}

// Convert a fixed-pressure density derivative into a molar-volume derivative.
auto volume_derivative_from_fixed_pressure_density(double rho, double PD,
  double dP_dtheta) noexcept -> double
{
  const auto drho_dtheta = -dP_dtheta / PD;
  return -drho_dtheta / (rho * rho);
}

// Convert a bubble-reference density derivative into a molar-volume derivative.
auto reference_volume_derivative(double rho, double PD, double dP_dtheta,
  double dPb_dtheta) noexcept -> double
{
  const auto drho_dtheta = (dPb_dtheta - dP_dtheta) / PD;
  return -drho_dtheta / (rho * rho);
}

// Fill one derivative vector using the quotient rule for Vrel=Vpoint/Vref.
auto fill_relative_volume_derivative(Vec<double> &out_dvrel, const Vec<double> &dpoint,
  const Vec<double> &dref, double point_volume, double reference_volume) -> void
{
  const auto n = dpoint.size();
  out_dvrel.assign(n, 0.0);
  const auto vrel = point_volume / reference_volume;
  for (std::size_t i = 0; i < n; ++i)
    out_dvrel[i] = dpoint[i] / reference_volume - vrel * dref[i] / reference_volume;
}

// Fill monophase point derivatives at fixed T,P,z.
auto fill_monophase_point(RelativeVolumeParameterDerivativePoint &out_point,
  double T, double P, const Vec<double> &z, const param &parameters,
  const FixedTPPhaseDerivatives &phase, double reference_volume,
  const Vec<double> &dref_dm, const Vec<double> &dref_dsigma,
  const Vec<double> &dref_depsilon, const Vec<double> &dref_dkij) -> bool
{
  (void)T;
  (void)z;
  (void)parameters;
  out_point = RelativeVolumeParameterDerivativePoint{};
  out_point.valid = true;
  out_point.is_two_phase = false;
  out_point.status = "ok";
  out_point.P = P;
  out_point.beta_molar = 0.0;
  out_point.liquid_molar_density = phase.rho;
  out_point.vapor_molar_density = 0.0;
  out_point.point_molar_volume = phase.molar_volume;
  out_point.relative_volume = out_point.point_molar_volume / reference_volume;

  // Propagate fixed-pressure liquid-density sensitivities to point-volume sensitivities.
  out_point.dpoint_volume_dm.assign(phase.dP_dm.size(), 0.0);
  out_point.dpoint_volume_dsigma.assign(phase.dP_dsigma.size(), 0.0);
  out_point.dpoint_volume_depsilon.assign(phase.dP_depsilon.size(), 0.0);
  out_point.dpoint_volume_dkij.assign(phase.dP_dkij.size(), 0.0);
  for (std::size_t i = 0; i < phase.dP_dm.size(); ++i)
    out_point.dpoint_volume_dm[i] = volume_derivative_from_fixed_pressure_density(
      phase.rho, phase.PD, phase.dP_dm[i]);
  for (std::size_t i = 0; i < phase.dP_dsigma.size(); ++i)
    out_point.dpoint_volume_dsigma[i] = volume_derivative_from_fixed_pressure_density(
      phase.rho, phase.PD, phase.dP_dsigma[i]);
  for (std::size_t i = 0; i < phase.dP_depsilon.size(); ++i)
    out_point.dpoint_volume_depsilon[i] = volume_derivative_from_fixed_pressure_density(
      phase.rho, phase.PD, phase.dP_depsilon[i]);
  // Convert each fixed-pressure kij-pair density response into point-volume response.
  for (std::size_t i = 0; i < phase.dP_dkij.size(); ++i)
    out_point.dpoint_volume_dkij[i] = volume_derivative_from_fixed_pressure_density(
      phase.rho, phase.PD, phase.dP_dkij[i]);

  fill_relative_volume_derivative(out_point.drelative_volume_dm,
    out_point.dpoint_volume_dm, dref_dm, out_point.point_molar_volume,
    reference_volume);
  fill_relative_volume_derivative(out_point.drelative_volume_dsigma,
    out_point.dpoint_volume_dsigma, dref_dsigma, out_point.point_molar_volume,
    reference_volume);
  fill_relative_volume_derivative(out_point.drelative_volume_depsilon,
    out_point.dpoint_volume_depsilon, dref_depsilon, out_point.point_molar_volume,
    reference_volume);
  // Apply the same reference-volume quotient rule to the kij-pair derivative family.
  fill_relative_volume_derivative(out_point.drelative_volume_dkij,
    out_point.dpoint_volume_dkij, dref_dkij, out_point.point_molar_volume,
    reference_volume);
  return true;
}

// Fill two-phase point derivatives from the paired analytical flash result.
auto fill_twophase_point(RelativeVolumeParameterDerivativePoint &out_point,
  double P, const FlashTPParameterDerivativesResult &flash_result,
  double reference_volume, const Vec<double> &dref_dm,
  const Vec<double> &dref_dsigma, const Vec<double> &dref_depsilon,
  const Vec<double> &dref_dkij) -> bool
{
  out_point = RelativeVolumeParameterDerivativePoint{};
  const auto beta = flash_result.beta;
  const auto rho_liq = flash_result.rho_liq_mol_m3;
  const auto rho_vap = flash_result.rho_vap_mol_m3;
  if (!(rho_liq > 0.0) || !(rho_vap > 0.0) || !std::isfinite(beta) ||
      !std::isfinite(rho_liq) || !std::isfinite(rho_vap))
  {
    out_point.status = "invalid_flash_state";
    return false;
  }

  const auto v_liq = 1.0 / rho_liq;
  const auto v_vap = 1.0 / rho_vap;
  out_point.valid = true;
  out_point.is_two_phase = true;
  out_point.status = "ok";
  out_point.P = P;
  out_point.beta_molar = beta;
  out_point.liquid_molar_density = rho_liq;
  out_point.vapor_molar_density = rho_vap;
  out_point.point_molar_volume = (1.0 - beta) * v_liq + beta * v_vap;
  out_point.relative_volume = out_point.point_molar_volume / reference_volume;

  // Combine flash sensitivities through V=(1-beta)*Vliq+beta*Vvap.
  const auto n = flash_result.dbeta_dm.size();
  out_point.dpoint_volume_dm.assign(n, 0.0);
  out_point.dpoint_volume_dsigma.assign(n, 0.0);
  out_point.dpoint_volume_depsilon.assign(n, 0.0);
  out_point.dpoint_volume_dkij.assign(flash_result.dbeta_dkij.size(), 0.0);
  for (std::size_t i = 0; i < n; ++i)
  {
    const auto dvl = -flash_result.drho_liq_dm[i] / (rho_liq * rho_liq);
    const auto dvv = -flash_result.drho_vap_dm[i] / (rho_vap * rho_vap);
    out_point.dpoint_volume_dm[i] = flash_result.dbeta_dm[i] * (v_vap - v_liq) +
      (1.0 - beta) * dvl + beta * dvv;
  }
  for (std::size_t i = 0; i < flash_result.dbeta_dsigma.size(); ++i)
  {
    const auto dvl = -flash_result.drho_liq_dsigma[i] / (rho_liq * rho_liq);
    const auto dvv = -flash_result.drho_vap_dsigma[i] / (rho_vap * rho_vap);
    out_point.dpoint_volume_dsigma[i] = flash_result.dbeta_dsigma[i] * (v_vap - v_liq) +
      (1.0 - beta) * dvl + beta * dvv;
  }
  for (std::size_t i = 0; i < flash_result.dbeta_depsilon.size(); ++i)
  {
    const auto dvl = -flash_result.drho_liq_depsilon[i] / (rho_liq * rho_liq);
    const auto dvv = -flash_result.drho_vap_depsilon[i] / (rho_vap * rho_vap);
    out_point.dpoint_volume_depsilon[i] = flash_result.dbeta_depsilon[i] * (v_vap - v_liq) +
      (1.0 - beta) * dvl + beta * dvv;
  }
  // Combine phase-fraction and phase-density kij sensitivities for two-phase points.
  for (std::size_t i = 0; i < flash_result.dbeta_dkij.size(); ++i)
  {
    const auto dvl = -flash_result.drho_liq_dkij[i] / (rho_liq * rho_liq);
    const auto dvv = -flash_result.drho_vap_dkij[i] / (rho_vap * rho_vap);
    out_point.dpoint_volume_dkij[i] = flash_result.dbeta_dkij[i] * (v_vap - v_liq) +
      (1.0 - beta) * dvl + beta * dvv;
  }

  fill_relative_volume_derivative(out_point.drelative_volume_dm,
    out_point.dpoint_volume_dm, dref_dm, out_point.point_molar_volume,
    reference_volume);
  fill_relative_volume_derivative(out_point.drelative_volume_dsigma,
    out_point.dpoint_volume_dsigma, dref_dsigma, out_point.point_molar_volume,
    reference_volume);
  fill_relative_volume_derivative(out_point.drelative_volume_depsilon,
    out_point.dpoint_volume_depsilon, dref_depsilon, out_point.point_molar_volume,
    reference_volume);
  // Apply the same reference-volume quotient rule to the two-phase kij derivatives.
  fill_relative_volume_derivative(out_point.drelative_volume_dkij,
    out_point.dpoint_volume_dkij, dref_dkij, out_point.point_molar_volume,
    reference_volume);
  return true;
}
} // namespace

auto evaluate_relative_volume_parameter_derivatives_analytic(
  RelativeVolumeParameterDerivativesResult &out_result, double T,
  const Vec<double> &pressures, const Vec<double> &z, const param &parameters,
  const CCEOpts &opts, bool compute_derivatives,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> bool
{
  out_result = RelativeVolumeParameterDerivativesResult{};
  if (!(T > 0.0) || !std::isfinite(T) || pressures.empty() || z.empty())
  {
    out_result.status = "invalid_input";
    return false;
  }

  // Normalize the feed once so every downstream solve receives the same composition contract.
  auto z_feed = z;
  if (!normalize_local_composition(z_feed))
  {
    out_result.status = "invalid_feed_composition";
    return false;
  }

  // Resolve the bubble-point route that defines the reference volume for the analytical CCE curve.
  auto bubble_guess = opts.bubble_pressure_guess;
  if (!(bubble_guess > 0.0) || !std::isfinite(bubble_guess))
  {
    if (!infer_bubble_pressure_guess_for_vrel(bubble_guess, T, pressures, z_feed,
        parameters, sigma_function_of_T, SigmaComponents, kij_function_of_T,
        components))
    {
      out_result.status = "bubble_guess_unavailable";
      return false;
    }
  }
  const auto ncomp = z_feed.size();
  auto y_guess = (opts.bubble_y_vap_guess.size() == ncomp) ?
    opts.bubble_y_vap_guess : z_feed;
  if (!normalize_local_composition(y_guess))
  {
    out_result.status = "invalid_bubble_y_guess";
    return false;
  }

  BubblePressureParameterDerivativesResult bubble_result;
  if (!evaluate_bubble_pressure_parameter_derivatives_michelsen(bubble_result, T,
      z_feed, y_guess, bubble_guess, parameters, opts.flash, compute_derivatives,
      compute_derivatives, sigma_function_of_T, SigmaComponents, kij_function_of_T, components) ||
      !bubble_result.valid)
  {
    out_result.status = "bubble_route_" + bubble_result.status;
    return false;
  }

  // Evaluate the bubble liquid state that supplies Vref and its implicit density derivative.
  FixedTPPhaseDerivatives reference_phase;
  const auto reference_composition = bubble_result.x_liq.empty() ? z_feed : bubble_result.x_liq;
  if (!evaluate_fixed_tp_phase_derivatives(reference_phase, true, T,
      bubble_result.bubble_pressure_pa, reference_composition, parameters,
      sigma_function_of_T, SigmaComponents, kij_function_of_T, components))
  {
    out_result.status = "reference_phase_" + reference_phase.status;
    return false;
  }

  out_result.valid = true;
  out_result.status = compute_derivatives ? "ok" : "ok_value_only";
  out_result.T = T;
  out_result.bubble_pressure = bubble_result.bubble_pressure_pa;
  out_result.reference_molar_volume = reference_phase.molar_volume;
  out_result.points.resize(pressures.size());

  if (compute_derivatives)
  {
    // Propagate the bubble-pressure derivative into the reference molar volume.
    out_result.dreference_volume_dm.assign(reference_phase.dP_dm.size(), 0.0);
    out_result.dreference_volume_dsigma.assign(reference_phase.dP_dsigma.size(), 0.0);
    out_result.dreference_volume_depsilon.assign(reference_phase.dP_depsilon.size(), 0.0);
    out_result.dreference_volume_dkij.assign(reference_phase.dP_dkij.size(), 0.0);
    for (std::size_t i = 0; i < reference_phase.dP_dm.size(); ++i)
      out_result.dreference_volume_dm[i] = reference_volume_derivative(reference_phase.rho,
        reference_phase.PD, reference_phase.dP_dm[i], bubble_result.dPb_dm[i]);
    for (std::size_t i = 0; i < reference_phase.dP_dsigma.size(); ++i)
      out_result.dreference_volume_dsigma[i] = reference_volume_derivative(reference_phase.rho,
        reference_phase.PD, reference_phase.dP_dsigma[i], bubble_result.dPb_dsigma[i]);
    for (std::size_t i = 0; i < reference_phase.dP_depsilon.size(); ++i)
      out_result.dreference_volume_depsilon[i] = reference_volume_derivative(reference_phase.rho,
        reference_phase.PD, reference_phase.dP_depsilon[i], bubble_result.dPb_depsilon[i]);
    // Reference-volume kij derivatives include the bubble-pressure chain term.
    for (std::size_t i = 0; i < reference_phase.dP_dkij.size(); ++i)
      out_result.dreference_volume_dkij[i] = reference_volume_derivative(reference_phase.rho,
        reference_phase.PD, reference_phase.dP_dkij[i], bubble_result.dPb_dkij[i]);
  }

  // Evaluate every requested pressure point independently on the frozen pressure grid.
  for (std::size_t idx = 0; idx < pressures.size(); ++idx)
  {
    const auto P = pressures[idx];
    if (!(P > 0.0) || !std::isfinite(P))
    {
      out_result.status = "invalid_pressure_grid";
      return false;
    }

    auto &point = out_result.points[idx];
    const auto is_monophase = P >= out_result.bubble_pressure *
      (1.0 - opts.bubble_pressure_relative_tolerance);
    if (is_monophase)
    {
      FixedTPPhaseDerivatives point_phase;
      if (!evaluate_fixed_tp_phase_derivatives(point_phase, true, T, P, z_feed,
          parameters, sigma_function_of_T, SigmaComponents, kij_function_of_T,
          components))
      {
        out_result.status = "point_phase_" + point_phase.status;
        return false;
      }
      if (compute_derivatives)
      {
        if (!fill_monophase_point(point, T, P, z_feed, parameters, point_phase,
            out_result.reference_molar_volume, out_result.dreference_volume_dm,
            out_result.dreference_volume_dsigma,
            out_result.dreference_volume_depsilon,
            out_result.dreference_volume_dkij))
          return false;
      }
      else
      {
        point.valid = true;
        point.is_two_phase = false;
        point.status = "ok_value_only";
        point.P = P;
        point.beta_molar = 0.0;
        point.liquid_molar_density = point_phase.rho;
        point.vapor_molar_density = 0.0;
        point.point_molar_volume = point_phase.molar_volume;
        point.relative_volume = point.point_molar_volume / out_result.reference_molar_volume;
      }
      continue;
    }

    FlashTPParameterDerivativesResult flash_result;
    if (!evaluate_flash_tp_parameter_derivatives_analytic(flash_result, T, P,
        z_feed, bubble_result.y_vap, 0.5, parameters, opts.flash,
        compute_derivatives, sigma_function_of_T, SigmaComponents,
        kij_function_of_T, components) || !flash_result.valid)
    {
      out_result.status = "flash_point_" + flash_result.status;
      return false;
    }
    if (compute_derivatives)
    {
      if (!fill_twophase_point(point, P, flash_result, out_result.reference_molar_volume,
          out_result.dreference_volume_dm, out_result.dreference_volume_dsigma,
          out_result.dreference_volume_depsilon,
          out_result.dreference_volume_dkij))
      {
        out_result.status = "twophase_point_" + point.status;
        return false;
      }
    }
    else
    {
      const auto v_liq = 1.0 / flash_result.rho_liq_mol_m3;
      const auto v_vap = 1.0 / flash_result.rho_vap_mol_m3;
      point.valid = true;
      point.is_two_phase = true;
      point.status = "ok_value_only";
      point.P = P;
      point.beta_molar = flash_result.beta;
      point.liquid_molar_density = flash_result.rho_liq_mol_m3;
      point.vapor_molar_density = flash_result.rho_vap_mol_m3;
      point.point_molar_volume = (1.0 - flash_result.beta) * v_liq +
        flash_result.beta * v_vap;
      point.relative_volume = point.point_molar_volume / out_result.reference_molar_volume;
    }
  }

  return true;
}
