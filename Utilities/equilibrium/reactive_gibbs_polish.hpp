#pragma once

#include "gibbs_polish.hpp"

// Water/CO2 carbonate system: H2O, CO2, H+, OH-, HCO3-, CO3--, H2O(v), CO2(v).
using ReactiveMoles = std::array<double, 8>;
using ReactiveResidual = std::array<double, 5>;
using ReactiveJacobian = std::array<ReactiveResidual, 5>;

// Use the same activity and standard-state conventions as the reactive Gibbs objective.
struct ReactiveGibbsProblem
{
  double temperature;
  double pressure;
  std::array<double, 3> element_totals; // C, H, O
  GibbsPolishPhase liquid;
  GibbsPolishPhase vapor;
  const Vec<Vec<double>> &stoichiometry;
  const Vec<double> &lnK;
  const Vec<double> &mu_std_liquid; // J/mol
  const Vec<double> &mu_std_vapor;
  const Vec<double> &lnphi_infinite;
  double lnphi_water;
  double reference_pressure;
  ReactiveMoles lower, upper;
  pcsaft_par_as_func_of_T sigma_at_temperature;
  kij_as_func_of_T kij_at_temperature;
};

// Signed residuals: three lnQ-lnK followed by ln(fL/fV) for H2O and CO2.
struct ReactiveGibbsState
{
  ReactiveMoles moles{};
  ReactiveResidual residual{};
  ReactiveJacobian jacobian{};
  std::array<double, 4> balance{}; // C, H, O, charge
  std::array<PhaseRootQuality, 2> roots{};
  double gibbs = std::numeric_limits<double>::quiet_NaN(); // F + P_target V, scaled by RT
  double gibbs_raw = std::numeric_limits<double>::quiet_NaN(); // objective using uncorrected ln(phi)
  double gibbs_scale = 0.0;
  double reaction_norm = std::numeric_limits<double>::infinity();
  double phase_norm = std::numeric_limits<double>::infinity();
};

// Retain the SLSQP state on failure and record the best attempted iterate.
struct ReactiveGibbsResult
{
  ReactiveGibbsState before, after, attempted;
  std::string_view status = "invalid_root";
  int iterations = 0;
  int density_failures = 0; // phase evaluations rejected by the root checks
  bool accepted = false;
  bool interior_seed = false;
};

// Solve on the feasible carbonate manifold with positive independent mole amounts.
auto polish_reactive_gibbs(const ReactiveGibbsProblem &problem, ReactiveMoles initial) -> ReactiveGibbsResult;

// Diagnostic only: compare the production log-coordinate Jacobian with centered differences.
auto check_reactive_gibbs_jacobian(const ReactiveGibbsProblem &problem, ReactiveMoles initial) -> double;

// Water/CO2 carbonate system with fixed Na+ before the two vapor species.
using SaltedReactiveMoles = std::array<double, 9>;

// Use the same activity and standard-state conventions as the reactive Gibbs objective.
struct SaltedReactiveGibbsProblem
{
  double temperature;
  double pressure;
  std::array<double, 3> element_totals; // C, H, O
  GibbsPolishPhase liquid;
  GibbsPolishPhase vapor;
  const Vec<Vec<double>> &stoichiometry;
  const Vec<double> &lnK;
  const Vec<double> &mu_std_liquid; // J/mol
  const Vec<double> &mu_std_vapor;
  const Vec<double> &lnphi_infinite;
  double lnphi_water;
  double reference_pressure;
  SaltedReactiveMoles lower, upper;
  pcsaft_par_as_func_of_T sigma_at_temperature;
  kij_as_func_of_T kij_at_temperature;
  double sodium_total = 0.0; // NaHCO3 feed, mol
};

// Signed residuals: three lnQ-lnK followed by ln(fL/fV) for H2O and CO2.
struct SaltedReactiveGibbsState
{
  SaltedReactiveMoles moles{};
  ReactiveResidual residual{};
  ReactiveJacobian jacobian{};
  std::array<double, 5> balance{}; // C, H, O, charge, Na
  std::array<PhaseRootQuality, 2> roots{};
  double gibbs = std::numeric_limits<double>::quiet_NaN(); // F + P_target V, scaled by RT
  double gibbs_raw = std::numeric_limits<double>::quiet_NaN(); // objective using uncorrected ln(phi)
  double gibbs_scale = 0.0;
  double reaction_norm = std::numeric_limits<double>::infinity();
  double phase_norm = std::numeric_limits<double>::infinity();
};

// Retain the SLSQP state on failure and record the best attempted iterate.
struct SaltedReactiveGibbsResult
{
  SaltedReactiveGibbsState before, after, attempted;
  // Compare energies on the same feasible feed when SLSQP has balance roundoff.
  SaltedReactiveGibbsState energy_reference;
  std::string_view status = "invalid_root";
  int iterations = 0;
  int density_failures = 0; // phase evaluations rejected by the root checks
  bool accepted = false;
  bool interior_seed = false;
};

// Use the same Newton algorithm with fixed sodium and salt-adjusted balances.
auto polish_salted_reactive_gibbs(const SaltedReactiveGibbsProblem &problem, SaltedReactiveMoles initial) -> SaltedReactiveGibbsResult;

// Diagnostic only: compare the salted log-coordinate Jacobian with centered differences.
auto check_salted_reactive_gibbs_jacobian(const SaltedReactiveGibbsProblem &problem, SaltedReactiveMoles initial) -> double;
