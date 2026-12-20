#pragma once 

#include "includes.hpp"
#include "definitions.hpp"
#include "density.hpp"


auto pcsaft_T_P(result_T_P &properties, double T, double P, Vec<double> &x, 
  param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}, bool log_density_failures = true) -> void;

