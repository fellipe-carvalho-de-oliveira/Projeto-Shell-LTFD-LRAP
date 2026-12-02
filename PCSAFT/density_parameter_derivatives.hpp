#pragma once

#include "definitions.hpp"

// Store the liquid-density value route and analytical derivatives by parameter family.
struct DensityParameterDerivativesResult
{
  bool valid = false;
  String status;
  int n_roots = 0;
  double rho_molar_mol_m3 = 0.0;
  double rho_mass_kg_m3 = 0.0;
  double dP_drho_pa_m3_per_mol = 0.0;
  Vec<double> density_roots_mol_m3;
  Vec<double> drho_molar_dm;
  Vec<double> drho_molar_dsigma;
  Vec<double> drho_molar_depsilon;
  Vec<double> drho_molar_dkij;
  Vec<double> drho_mass_dm;
  Vec<double> drho_mass_dsigma;
  Vec<double> drho_mass_depsilon;
  Vec<double> drho_mass_dkij;
};

// Compute analytical liquid-density derivatives for the same largest-root route used by the driver.
auto evaluate_liquid_density_parameter_derivatives_analytic(
  DensityParameterDerivativesResult &out_result, double T, double P,
  const Vec<double> &x, const param &parameters,
  double mixture_molar_mass_kg_per_mol) -> bool;
