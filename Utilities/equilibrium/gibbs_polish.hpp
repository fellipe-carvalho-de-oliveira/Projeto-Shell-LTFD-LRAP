#pragma once

#include <array>
#include <span>
#include <string_view>

#include "phase_root.hpp"

// Phase EOS data in component order H2O, CO2, then any liquid ions.
struct GibbsPolishPhase
{
  param &parameters;
  const Vec<Pair<String, int>> &sigma_components;
  const Vec<String> &species;
};

// Feed moles of H2O and CO2 and fixed liquid ion moles at the specified T and P.
struct GibbsPolishProblem
{
  double temperature;
  double pressure;
  std::array<double, 2> total_moles;
  std::span<const double> ion_moles;
  GibbsPolishPhase liquid;
  GibbsPolishPhase vapor;
  pcsaft_par_as_func_of_T sigma_at_temperature = nullptr;
  kij_as_func_of_T kij_at_temperature = nullptr;
};

// Outcomes of the constrained interior Newton solve.
enum class GibbsPolishStatus
{
  converged,
  already_converged,
  active_limit,
  singular_jacobian,
  invalid_root,
  no_progress
};

auto gibbs_polish_status_name(GibbsPolishStatus status) noexcept -> std::string_view;

// EOS state in the objective's RT convention. Jacobian rows are residuals, columns are liquid moles.
struct GibbsSplitState
{
  std::array<double, 2> liquid_moles{};
  Vec<double> x, y, mu_liquid, mu_vapor;
  std::array<double, 2> residual{};
  std::array<double, 4> jacobian{};
  std::array<PhaseRootQuality, 2> roots{};
  double liquid_total = 0.0;
  double vapor_total = 0.0;
  double residual_norm = std::numeric_limits<double>::quiet_NaN();
  double gibbs = std::numeric_limits<double>::quiet_NaN();
  double balance_error = 0.0;

  // Compute the vapor fraction on the total mole basis, including ions.
  auto beta() const noexcept -> double { return vapor_total / (liquid_total + vapor_total); }
};

// Evaluates the same residual and Jacobian used by the polisher for diagnostics.
auto evaluate_gibbs_split(const GibbsPolishProblem &problem, std::array<double, 2> liquid_moles)
  -> GibbsSplitState;

// On failure the state retains the input split; after-metrics describe the returned state.
struct GibbsPolishResult
{
  GibbsPolishStatus status = GibbsPolishStatus::invalid_root;
  int iterations = 0;
  double residual_before = std::numeric_limits<double>::quiet_NaN();
  double gibbs_before = std::numeric_limits<double>::quiet_NaN();
  double beta_before = std::numeric_limits<double>::quiet_NaN();
  GibbsSplitState state;
};

// Refine a feasible SLSQP result to max |ln f_liquid - ln f_vapor| <= 1e-6.
auto polish_gibbs_split(const GibbsPolishProblem &problem, std::array<double, 2> liquid_moles)
  -> GibbsPolishResult;
