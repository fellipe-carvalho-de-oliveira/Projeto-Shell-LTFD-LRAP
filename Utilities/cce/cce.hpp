#pragma once

#include "../equilibrium/equilibrium.hpp"

enum class CCEReferenceVolumeMode
{
  BubblePointLiquid,
  HighestPressurePoint
};

struct CCEPoint
{
  bool valid = false;
  bool is_two_phase = false;
  double P = 0.;
  double beta_molar = 0.;
  double beta_volumetric = 0.;
  double total_molar_density = 0.;
  double total_molar_volume = 0.;
  double relative_volume = 0.;
  double liquid_molar_density = 0.;
  double liquid_molar_volume = 0.;
  double liquid_kappaT = 0.;
  double vapor_molar_density = 0.;
  double vapor_molar_volume = 0.;
  double vapor_kappaT = 0.;
  Vec<double> x_liq;
  Vec<double> y_vap;
};

struct CCEOpts
{
  FlashOpts flash{25, tol_new_bissec, true, false};
  CCEReferenceVolumeMode reference_volume_mode = CCEReferenceVolumeMode::BubblePointLiquid;
  bool store_phase_compositions = true;
  double bubble_pressure_guess = -1.;
  double bubble_pressure_relative_tolerance = 1.e-8;
  Vec<double> bubble_y_vap_guess;
};

struct CCEResult
{
  bool converged = false;
  double T = 0.;
  double bubble_pressure = 0.;
  double reference_pressure = 0.;
  double reference_molar_volume = 0.;
  Vec<double> z_feed;
  Vec<double> bubble_x_liq;
  Vec<double> bubble_y_vap;
  Vec<CCEPoint> points;
};

auto createCCEOpts(CCEOpts &opts, bool EvalAnalyticalJacobian, int MaxNewtonIter,
  double NewtonTol, bool Verbose,
  CCEReferenceVolumeMode reference_volume_mode = CCEReferenceVolumeMode::BubblePointLiquid,
  bool store_phase_compositions = true, double bubble_pressure_guess = -1.,
  double bubble_pressure_relative_tolerance = 1.e-8) -> void;

auto computeCCE(CCEResult &result, double T, const Vec<double> &pressures,
  const Vec<double> &z, param &parameters, const CCEOpts &opts,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> bool;
