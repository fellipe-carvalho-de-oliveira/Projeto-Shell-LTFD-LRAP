#pragma once

#include "definitions.hpp"

// Store pressure value and analytical derivatives in fixed-state evaluations.
struct PressureParameterDerivativesResult
{
  bool valid = false;
  String status;
  double pressure_pa = 0.0;
  Vec<double> dP_dm;
  Vec<double> dP_dsigma;
  Vec<double> dP_depsilon;
  Vec<double> dP_dkij;
};

// Compute fixed-state pressure derivatives analytically for the active PC-SAFT core.
auto evaluate_pressure_parameter_derivatives_analytic(
  PressureParameterDerivativesResult &out_result, double T, double rho,
  const Vec<double> &x, const param &parameters) -> bool;
