#pragma once 

#include "includes.hpp"
#include "definitions.hpp"
#include "math_algorithms.hpp"

// Solve density roots with the legacy Topliss path.
auto calculating_density_topliss(pcsaftProp &thermoProps, Vec<double> &rho, int &n_rootsP, double T, double P, Vec<double> &x, 
  param &parameters , 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

// The zbrak scan allows eight extrema and at most nine pressure roots.
inline constexpr int zbrak_max_pressure_roots = 9;

// Solve density roots with the legacy zbrak path used by the driver and equilibrium helpers.
auto calculating_density_zbrak(pcsaftProp &thermoProps, Vec<double> &rho,int &n_rootsP, double T, double P, Vec<double> &x, 
  param &parameters , 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}, bool log_density_failures = true) -> void;
