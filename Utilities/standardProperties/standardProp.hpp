#pragma once 
#include "../../PCSAFT/PCSAFT.hpp"  
#include "../ortho_poly_routines/autoquadWrapperC++.hpp"

static bool testing_integrals = false; // Set to true to enable testing of integrals

auto extract_single_component_parameters(const param &full_parameters, 
    int component_index, param &single_comp_parameters, enum PcsaftEOSModel pcsaft_type) -> void;

auto standard_G_at_T_Pr(double &G_T_Pr, const StandardProperties& p, double T, double Tr, 
  double Pr) -> void;

// Function that calculates ∫[V°ᵢ - T(∂V°ᵢ/∂T)ₚ]dP and ∫V°ᵢ(T,P)dP
auto integrals_from_Pr_to_P(const StandardProperties &sp, result_T_P &propTP, pcsaftProp &propTrho,
  const double T, const double Pr, const double P, param &parameters,
  unsigned int &neval, Vec<double> &integrals,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

auto V_minus_T_dVdT_at_P(const StandardProperties &sp, result_T_P &propTP, pcsaftProp &propTrho,
  double T, double P, param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> Vec<double>;

auto V_func_of_P(const StandardProperties &sp, result_T_P &prop, double T, double P, param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> double;

// Calculate standard Gibbs free energy at arbitrary T and P
auto standard_G_at_T_P(double &G_T_P, const StandardProperties &p,
  double T, double Tr, double Pr, double P, result_T_P &propTP, 
  pcsaftProp &propTrho, param &parameters, int idxComp,
  enum PcsaftEOSModel pcsaft_type,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

  // Function that calculates ∫[V°ᵢ - T(∂V°ᵢ/∂T)ₚ]dP and ∫V°ᵢ(T,P)dP using Simpson's rule
auto integrals_from_Pr_to_P_simpson(const StandardProperties &sp, result_T_P &propTP, pcsaftProp &propTrho,
  const double T, const double Pr, const double P,
  param &parameters, unsigned int &neval, Vec<double> &integrals,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;