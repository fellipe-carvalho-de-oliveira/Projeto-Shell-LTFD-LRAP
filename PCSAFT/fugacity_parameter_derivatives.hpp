#pragma once

#include "definitions.hpp"

// Store fixed-state ln(phi) and analytical derivatives by parameter family.
struct FugacityParameterDerivativesResult
{
  bool valid = false;
  String status;
  Vec<double> lnphi;
  Vec<double> dlnphi_dm;
  Vec<double> dlnphi_dsigma;
  Vec<double> dlnphi_depsilon;
  Vec<double> dlnphi_dkij;
};

// Compute fixed-state ln(phi) derivatives for all components.
auto evaluate_fugacity_parameter_derivatives_analytic(
  FugacityParameterDerivativesResult &out_result, double T, double rho,
  const Vec<double> &x, const param &parameters) -> bool;
