#pragma once

#include "../../PCSAFT/definitions.hpp"

// Quality of the density root actually used to evaluate fugacity at (T, P, x).
struct PhaseRootQuality
{
  bool ok = false;
  double pressure_error = std::numeric_limits<double>::quiet_NaN(); // Pcalc/P - 1
  double pd = std::numeric_limits<double>::quiet_NaN();             // dP/drho
  double density = std::numeric_limits<double>::quiet_NaN();        // mol/m3
};

// Pabsch uses this relative pressure tolerance for both root refinement and validity.
inline constexpr double phase_root_pressure_tolerance = 1.e-9;

// A positive density seed continues an existing branch locally.
struct PhaseRootControl
{
  double pressure_tolerance = phase_root_pressure_tolerance;
  double density_seed = 0.0;
  bool require_valid_root = false; // reject unstable or inaccurate roots before implicit derivatives
  bool log_density_failures = true; // quiet callers report status after returning from the solver
};

// Apply the Pabsch pressure and mechanical stability checks to the returned root.
auto phase_root_is_valid(const PhaseRootQuality &root) noexcept -> bool;

// Find the selected root and evaluate fugacity and analytical derivatives with Pabsch's pressure target.
auto getlnFugAndDerivfromTP(int flagPhase, Vec<double> &lnFug, Vec<double> &DlnFugDP,
  Vec<double> &DlnFugDT, Vec<double> &DlnFugDx, double T, double P, Vec<double> &x,
  param &parameters, bool calc_lnFug, bool calc_DlnFug, bool &convergeDensity,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String>{},
  PhaseRootQuality *out_root = nullptr) -> void;

// Evaluate fugacity with explicit root control, including continuation of a stable branch.
auto evaluate_phase_fugacity(int flagPhase, Vec<double> &out_ln_fug, Vec<double> &out_dp,
  Vec<double> &out_dt, Vec<double> &out_dx, double T, double P, Vec<double> &x, param &parameters,
  bool calc_ln_fug, bool calc_derivatives, bool &out_density_found,
  pcsaft_par_as_func_of_T sigma_at_temperature, const Vec<Pair<String, int>> &sigma_components,
  kij_as_func_of_T kij_at_temperature, const Vec<String> &components,
  PhaseRootQuality *out_root, PhaseRootControl root_control) -> void;
