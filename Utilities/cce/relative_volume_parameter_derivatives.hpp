#pragma once

#include "cce.hpp"

// Store one analytical CCE point value and its parameter derivatives.
struct RelativeVolumeParameterDerivativePoint
{
  bool valid = false;
  bool is_two_phase = false;
  String status;
  double P = std::numeric_limits<double>::quiet_NaN();
  double beta_molar = 0.0;
  double liquid_molar_density = std::numeric_limits<double>::quiet_NaN();
  double vapor_molar_density = std::numeric_limits<double>::quiet_NaN();
  double point_molar_volume = std::numeric_limits<double>::quiet_NaN();
  double relative_volume = std::numeric_limits<double>::quiet_NaN();
  Vec<double> dpoint_volume_dm;
  Vec<double> dpoint_volume_dsigma;
  Vec<double> dpoint_volume_depsilon;
  Vec<double> dpoint_volume_dkij;
  Vec<double> drelative_volume_dm;
  Vec<double> drelative_volume_dsigma;
  Vec<double> drelative_volume_depsilon;
  Vec<double> drelative_volume_dkij;
};

// Store the paired CCE Vrel route and analytical derivatives by parameter family.
struct RelativeVolumeParameterDerivativesResult
{
  bool valid = false;
  String status;
  double T = std::numeric_limits<double>::quiet_NaN();
  double bubble_pressure = std::numeric_limits<double>::quiet_NaN();
  double reference_molar_volume = std::numeric_limits<double>::quiet_NaN();
  Vec<double> dreference_volume_dm;
  Vec<double> dreference_volume_dsigma;
  Vec<double> dreference_volume_depsilon;
  Vec<double> dreference_volume_dkij;
  Vec<RelativeVolumeParameterDerivativePoint> points;
};

// Compute CCE Vrel values and dVrel/d(theta) with the stage-10 and stage-11 paired analytical routes.
auto evaluate_relative_volume_parameter_derivatives_analytic(
  RelativeVolumeParameterDerivativesResult &out_result, double T,
  const Vec<double> &pressures, const Vec<double> &z, const param &parameters,
  const CCEOpts &opts, bool compute_derivatives = true,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String>{}) -> bool;
