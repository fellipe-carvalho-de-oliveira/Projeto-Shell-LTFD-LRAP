#pragma once 

#include "../../PCSAFT/pcsaft_association.hpp"
#include "../../PCSAFT/thermo_properties.hpp"
#include "../../Utilities/direct/src/direct.h"
#include "../../Utilities/odrpack/odrpack.hpp"

// Struct for directObjFuncTrackinCriticalPoint
static int cntSaturation;
static double T_Saturation;
static param parametersSaturation;
static pcsaft_par_as_func_of_T sigma_function_of_TSaturation;
static Vec<Pair<String, int>> SigmaComponentsSaturation;
static kij_as_func_of_T kij_function_of_TSaturation;
static Vec<String> componentsSaturation;

auto saturationCurveOneComponent(double T0, double TF, int npoints, param &parameters, 
  Vec<double> &liq_dens, Vec<double> &vap_dens, Vec<double> &Psat, Vec<double> &Tsat  , 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

auto saturationOneComponent(sat &satProps, double T,param &parameters,bool &test, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;


// Calculates the Critical Coordinates of Pure Components
// 
// Input 
//     T (double): Temperature (K)   
//     x (Vec<double>): mole fractions of species (vector(n_comp))
//     parameters: struct containing parameters of PC-SAFT 
//
//
// Output
//     satProps: Struct containing the liquid, and vapor saturation 
//       densities as long as the saturation pressure
//     test (bool): Returns true if calculation failed (no intervals for
//       pressure derivative are found) 
//
// --------------------------------------------------------------------------------
auto criticalCoordinatesPureComp(double T0, double rho0, 
  critical_coordinates &crtPoint, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;


// Calculates the liquid and vapor densities of LVE
// 
// Input: 
//   nNewIter (int): Number of performed Newton iterations 
//   parameters: Struct containing the pcsaft parameters for pure component 
//   T (double): Temperature (K)
//   lb and ub (double *): arrays of lower and upper boundaries to Newton's method   
//
// Output: 
//   F (Vec<double>): Vector of equations whose roots are calculated
//   converge (bool): determines if newton's method converged (true) or not (false)
//
// in/Output: 
//   X Vec<double>: Enters as initial guess for ln(rhoLiq) and ln(rhoVap), exits as the calculated values
// --------------------------------------------------------------------------------
auto newtFirstImpleLog(int &nNewIter, Vec<double> &X, Vec<double> &F, double T, 
  param &parameters, double *lb, double *ub, bool &converge, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;  

auto directObjFuncSaturation(int n, const double *X, int *undefined_flag, void *unused) -> double; 