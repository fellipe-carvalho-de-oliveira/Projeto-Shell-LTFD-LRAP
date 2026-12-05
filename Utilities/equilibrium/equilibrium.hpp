#pragma once 

#include "../../PCSAFT/includes.hpp"
#include "../../PCSAFT/definitions.hpp"
#include "../../PCSAFT/thermo_properties.hpp"
#include "../../PCSAFT/pcsaft_association.hpp"
#include "../../Utilities/direct/src/direct.h"
#include "../../Utilities/odrpack/odrpack.hpp"
#include "../../Utilities/standardProperties/standardProp.hpp"
#include "../../PCSAFT/math_algorithms.hpp"

const static double tolEqui = 1.e-9;

struct EquilibriumDebugMonitor
{
  void (*on_phase_clipped)(const char* phase, double original_total, double eps_mol,
                           int n_components, void* user_data) = nullptr;
  void (*on_pcsaft_fallback)(const char* phase, const char* context, double temperature,
                             double pressure, const Vec<double>* composition,
                             void* user_data) = nullptr;
  void* user_data = nullptr;
};

auto set_equilibrium_debug_monitor(EquilibriumDebugMonitor* monitor) -> void;
auto get_equilibrium_debug_monitor() -> EquilibriumDebugMonitor*;

struct gibbsMinimization
{
  bool print_log = false;                           // Flag for debugging NLOPT
  double bestFobj = 1.e20;                            // Best objective function value
  int bestIter = -1;                               // Best iteration number
  double T = 298.15;                                   // Temperature [K]
  double P = 101325.;                                   // Pressure [Pa]
  double Pr = 1.e5;                                  // Pressure [Pa], 1 bar
  double molality = 0.0;                            // Molality of the system [mol/kg]
  int WaterIndex;                             // Index of water in the components list
  int ncomp_Liq;                               // Number of components in liquid phase
  int ncomp_Vap;                               // Number of components in vapor phase
  param& parameters_Liq;                       // PC-SAFT parameters liquid
  param& parameters_Vap;                       // PC-SAFT parameters vapor
  Vec<double>& G_std_Liq;                      // Standard Gibbs free energy of liquid components [dimensionless]
  Vec<double>& G_std_Vap;                      // Standard Gibbs free energy of vapor components [dimensionless]
  Vec<Pair<String,int>>& SigmaComponents_Liq;
  Vec<Pair<String,int>>& SigmaComponents_Vap;
  Vec<String>& species_names_Liq;
  Vec<String>& species_names_Vap;
  pcsaft_par_as_func_of_T sigma_function_of_T;
  kij_as_func_of_T kij_function_of_T;    
  std::string out_filename;    // <<--- NOVO: nome do arquivo de saída principal
  int print_interval; // <<--- NOVO: intervalo de impressão no arquivo de saída principal
  String algo_name;
  const void* equality_constraint_data = nullptr;   
  double pure_water_ln_fugacity = std::numeric_limits<double>::quiet_NaN();
  Vec<double> infinite_dilution_ln_fugacities;  
  bool enforce_pH_constraint = false;
  double target_pH = std::numeric_limits<double>::quiet_NaN();
  int hplus_index = -1;  
};

struct MinimizationData 
{
  bool penalizeObjFunc;                       // Flag to penalize objective function
  bool print_log;                           // Flag for debugging NLOPT
  double bestFobj;                            // Best objective function value
  int bestIter;                               // Best iteration number
  double T;                                   // Temperature [K]
  double P;                                   // Pressure [Pa]
  double Pr;                                  // Pressure [Pa]
  double molality;                            // Molality of the system [mol/kg]
  Vec<double>& EsteqCoeff_ions;               // Esteq coefficient for ions in liquid phase
  int WaterIndex;                             // Index of water in the components list
  Vec<double>& n_total;                         // Feed composition (moles)
  int ncomp_Liq;                               // Number of components in liquid phase
  int ncomp_Vap;                               // Number of components in vapor phase
  param& parameters_Liq;                       // PC-SAFT parameters liquid
  param& parameters_Vap;                       // PC-SAFT parameters vapor
  Vec<double>& G_std_Liq;                      // Standard Gibbs free energy of liquid components [dimensionless]
  Vec<double>& G_std_Vap;                      // Standard Gibbs free energy of vapor components [dimensionless]
  Vec<Pair<String,int>>& SigmaComponents_Liq;
  Vec<Pair<String,int>>& SigmaComponents_Vap;
  Vec<String>& species_names_Liq;
  Vec<String>& species_names_Vap;
  pcsaft_par_as_func_of_T sigma_function_of_T;
  kij_as_func_of_T kij_function_of_T;    
  bool has_electrolytes;                     // Flag for electrolyte system
  Vec<double> n_ion_fixed; // moles fixos de cada íon na fase líquida (ordem = cauda de species_names_Liq)
  Vec<double> n_ion_calculated;
  double nL_nv; // moles de base não eletrolítica na fase líquida (H2O + CO2, por exemplo)
  std::string out_filename;    // <<--- NOVO: nome do arquivo de saída principal
  int print_interval; // <<--- NOVO: intervalo de impressão no arquivo de saída principal
  String algo_name;
  Vec<double> n_feed; // (antigo, alguns casos precisam) - composição total (moles) nos índices da fase vapor (ncomp_Liq + i)
};

// Struct for directObjFuncTrackinCriticalPoint
static int cntDirectTrackinCriticalPoint;
static Vec<double> zDirectTrackinCriticalPoint;
static param parametersDirectTrackinCriticalPoint;
static pcsaft_par_as_func_of_T sigma_function_of_TDirectTrackinCriticalPoint;
static Vec<Pair<String, int>> SigmaComponentsDirectTrackinCriticalPoint;
static kij_as_func_of_T kij_function_of_TDirectTrackinCriticalPoint;
static Vec<String> componentsDirectTrackinCriticalPoint;

enum EquilibriumType {Bubble,Dew,FractionalBeta};  

// Global Variables for directObjFuncPhaseStability
static int cntDirectEq, flagDirectEq, ncompDirectEq;
static double TDirectEq,PDirectEq;
static Vec<double> lnFugBulkDirectEq,DlnFugDPDirectEq,DlnFugDTDirectEq,DlnFugDxDirectEq,zDirectEq,hDirectEq,
  lnFugIncipDirectEq;
static param parametersDirectEq;

auto directObjFuncPhaseStability(int n, const double *X, int *undefined_flag, void *unused, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> double;


auto flashAtConst_T_and_P_finding_beta(Vec<double> &lnK, double T,double P, Vec<double> &x_liq, 
  Vec<double> &x_vap, Vec<double> &z, double &beta, param &parameters, FlashOpts &opts, 
  int &niterNewton, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void; 

auto Bubble_P(Vec<double> &lnK, double T,double &P, Vec<double> &x_liq, Vec<double> &x_vap, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

// Store Michelsen bubble-point value and analytical derivatives by parameter family.
struct BubblePressureParameterDerivativesResult
{
  bool valid = false;
  String status;
  double bubble_pressure_pa = std::numeric_limits<double>::quiet_NaN();
  Vec<double> lnK;
  Vec<double> x_liq;
  Vec<double> y_vap;
  Vec<double> dPb_dm;
  Vec<double> dPb_dsigma;
  Vec<double> dPb_depsilon;
  Vec<double> dPb_dkij;
};

// Compute Michelsen bubble-point pressure and dPb/d(theta) analytically via implicit differentiation.
auto evaluate_bubble_pressure_parameter_derivatives_michelsen(
  BubblePressureParameterDerivativesResult &out_result, double T, const Vec<double> &z,
  const Vec<double> &y_vap_guess, double pressure_guess_pa, const param &parameters,
  const FlashOpts &bubble_opts, bool compute_derivatives = true,
  bool compute_kij_derivatives = true,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> bool;

// Store flash(T,P) value and analytical derivatives by parameter family.
struct FlashTPParameterDerivativesResult
{
  bool valid = false;
  String status;
  double beta = std::numeric_limits<double>::quiet_NaN();
  Vec<double> lnK;
  Vec<double> x_liq;
  Vec<double> y_vap;
  double rho_liq_mol_m3 = std::numeric_limits<double>::quiet_NaN();
  double rho_vap_mol_m3 = std::numeric_limits<double>::quiet_NaN();
  Vec<double> dbeta_dm;
  Vec<double> dbeta_dsigma;
  Vec<double> dbeta_depsilon;
  Vec<double> dbeta_dkij;
  Vec<double> dx_liq_dm;
  Vec<double> dx_liq_dsigma;
  Vec<double> dx_liq_depsilon;
  Vec<double> dx_liq_dkij;
  Vec<double> dy_vap_dm;
  Vec<double> dy_vap_dsigma;
  Vec<double> dy_vap_depsilon;
  Vec<double> dy_vap_dkij;
  Vec<double> drho_liq_dm;
  Vec<double> drho_liq_dsigma;
  Vec<double> drho_liq_depsilon;
  Vec<double> drho_liq_dkij;
  Vec<double> drho_vap_dm;
  Vec<double> drho_vap_dsigma;
  Vec<double> drho_vap_depsilon;
  Vec<double> drho_vap_dkij;
};

// Compute flash(T,P) and analytical derivatives using the implicit system X=[lnK,beta].
auto evaluate_flash_tp_parameter_derivatives_analytic(
  FlashTPParameterDerivativesResult &out_result, double T, double P,
  const Vec<double> &z, const Vec<double> &y_vap_guess, double beta_guess,
  const param &parameters, const FlashOpts &flash_opts,
  bool compute_derivatives = true,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> bool;

auto Dew_P(Vec<double> &lnK, double T,double &P, Vec<double> &x_liq, Vec<double> &x_vap, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

auto Bubble_T(Vec<double> &lnK, double &T,double P, Vec<double> &x_liq, Vec<double> &x_vap, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

auto Dew_T(Vec<double> &lnK, double &T,double P, Vec<double> &x_liq, Vec<double> &x_vap, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

// Quality of the density root used by one EOS evaluation at (T, P, x). Filled by
// getlnFugAndDerivfromTP when requested and consumed by the physical stopping policy
// of the Pabsch flash solvers and of the binary flash.
struct PhaseRootQuality
{
  bool ok = false;                                             // a density root was found and evaluated
  double pressure_error = std::numeric_limits<double>::quiet_NaN(); // Pcalc/P - 1 at the returned density
  double pd = std::numeric_limits<double>::quiet_NaN();             // dP/drho (> 0 for a mechanically stable root)
  double density = std::numeric_limits<double>::quiet_NaN();        // returned molar density (mol/m3)
};

// If the selected root misses the pressure by more than 1e-9 (relative), it is polished locally with
// the analytic derivative dP/drho (see getlnFugAndDerivfromTP). out_root (optional) receives its quality.
auto getlnFugAndDerivfromTP(int flagPhase, Vec<double> &lnFug, Vec<double> &DlnFugDP,
  Vec<double> &DlnFugDT, Vec<double> &DlnFugDx, double T, double P, Vec<double> &x, 
  param &parameters, bool calc_lnFug, bool calc_DlnFug, bool &convergeDensity, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {},
  PhaseRootQuality *out_root = nullptr) -> void;

// Detect incipient liquid in vapor if flag = 1, or
// to detect incipient vapor in liquid if flag = 0.
// Runs at constant P, from T0 increasing dT at each iteration. 
// The maximum number of iterations is niter.
auto stabilityAnalysis(int flag, double T0, double &T, double dT, double P, int niter, Vec<double> &z, Vec<double> &w, 
  param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;  


// The isothermal two-phase flash algorithm described by (Chap. 10):
// Michelsen, M., Mollerup, J., 2007. Thermodynamic Models: Fundamentals and Computational
// Aspects. Tie-Line Publications.
auto createIsocurveOpts(IsocurveOpts &opts, bool EvalAnalyticalJacobian, int MaxNewtonIter, double NewtonTol,
  int TargetIter, double MaxDeltaSpec, double MinDeltaSpec, double MaxPercVarSpecVariable, double CritPointTol, bool UseCubicInterpolation, 
  double MaxCondInterpol, bool ChangeSpecfVarBasedOnSensi, bool CalculateCritPoint, 
  Pair<double,double> T_interval, bool Verbose, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

// The isothermal two-phase flash algorithm described by (Chap. 10):
// Michelsen, M., Mollerup, J., 2007. Thermodynamic Models: Fundamentals and Computational
// Aspects. Tie-Line Publications.
auto createFlashOpts (FlashOpts &opts, bool EvalAnalyticalJacobian, int MaxNewtonIter, double NewtonTol,
  bool Verbose) -> void;  

// It Computes Isocurves 
// beta = 0 -> bubble line
// beta = 1 -> dew line
//
// Returns T (temp.), P(Press.), K(y/x), x(liq. mol.frac), y(vap. mol.frac) vectors for 
// L/V equilibrium
auto computeIsocurve(std::ofstream &file, double T0, double P0, double &beta, 
  EquilibriumType &EquiType,Vec<double> &z, int idx, param &parameters, 
  IsocurveOpts &opts, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

// It calculates F(X;S), dF/dX, and dF/dS
// for the isothermal two-phase flash algorithm described by (Chap. 10):
// Michelsen, M., Mollerup, J., 2007. Thermodynamic Models: Fundamentals and Computational
// Aspects. Tie-Line Publications. 
auto IsocurveEquations(Vec<double> &F, Vec<double> &dFdX, Vec<double> &dFdS, Vec<double> &X, 
  double beta, Vec<double> &z, double SS, int idx, param &parameters, 
  bool calc_dFdX, int ncomp, bool &convergeDensity, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

// Linear approximation to compute the initial guess for the subsequent Newton iterations
// for the isothermal two-phase flash algorithm described by (Chap. 10):
// Michelsen, M., Mollerup, J., 2007. Thermodynamic Models: Fundamentals and Computational
// Aspects. Tie-Line Publications.   
auto LinearInitialStimate(Vec<double> &X, Vec<double> &X0, double dS, Vec<double> &dXdS, int n) 
  -> void;

// Polynomial approximation to compute the initial guess for the subsequent Newton iterations
// Using Paulo Lage's description in Trello:
// https://trello.com/c/iWe1kyn3/287-ajuste-dos-par%C3%A2metros-da-pcsaft-a-misturas-de-hidrocarbonetos
auto PolynomialInitialEstimate2(String &InterpolScheme, Vec<double> &X0 , Vec<double> &X1,
  Vec<double> &X2, double SS0, double SS1, double SS2, Vec<double> &dXdS1, 
  Vec<double> &dXdS0) -> void;

// Evaluates the 2º (detQ) and 3º (C) terms of helmholtz free energy expansion in taylor series
auto verifySaturationPoint(double &deterQ, double &B, double &C, Vec<double> &z, double T, 
  double P, param &parameters, int ncomp, EquilibriumType EquiType, Vec<int> &indx, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;  

// Polynomial approximation to compute the initial guess for the subsequent Newton iterations
// for the isothermal two-phase flash algorithm described by (Chap. 10):
// Michelsen, M., Mollerup, J., 2007. Thermodynamic Models: Fundamentals and Computational
// Aspects. Tie-Line Publications.  
auto PolynomialInitialEstimate(String &InterpolScheme, Vec<double> &X0 , Vec<double> &X1,
  Vec<double> &X2, double SS0, double SS1, double SS2, Vec<double> &dXdS1, 
  Vec<double> &dXdS0, IsocurveOpts &opts) -> void;


// Evaluate the numerical jacobian for Michelsen Isocurve Algorithm
// Michelsen, M., Mollerup, J., 2007. Thermodynamic Models: Fundamentals and Computational
// Aspects. Tie-Line Publications. 
auto NumericalJacobianMichelsenIsocurveAlgorithm(Vec<double> &FF, Vec<double> &X, 
  Vec<double> &dFdXnum, Vec<double> &dFdS, param &parameters, int nvar, int ncomp, 
  double beta, Vec<double> &z, double SS, int idx, bool &convergeDensity, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

// Resolve Newton's Method for Michelsen Isocurve Algorithm
// Michelsen, M., Mollerup, J., 2007. Thermodynamic Models: Fundamentals and Computational
// Aspects. Tie-Line Publications. 
auto ResolveNewtonMichelsenAlgorithm(Vec<double> &X, Vec<double> &dXdS, int &k, double &mix_err, 
  double SS, param &parameters, int nvar, FlashOpts &opts, int ncomp, 
  double beta, Vec<double> &z, int idx, int iter_number, bool &convergeDensity, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;  

// Calculates the Flash ELV by specifying T, P, or lnK at constant z(global molar fraction)
// beta can be fixed by setting ConstBeta=true, otherwise it will be calculated on-the-fly.
// 
// Input: T (or P or lnK[i]), z and beta
// Output: P (or T), lnK[j!=i], x, y 
auto flashMichelsen(Vec<double> &lnK, double &T,double &P, Vec<double> &x, Vec<double> &y,
  Vec<double> &z, double &beta, param &parameters, int idx, int ncomp, FlashOpts &opts, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;


//  Calculates coefficientes b and c (and its derivatives wrt T and P) necessary for 
//  determination of critical points
//
//  Ref: CALCULATION OF CRITICAL POINTS AND PHASE BOUNDARIES IN THE CRITICAL REGION (MICHELSEN(1983))
//  
auto critPropMixture(double &Tc, double &Pc, Vec<double> &z, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

auto obtain_b_c_CriticalPoint(double T, double P, Vec<double> &z, 
  param &parameters, double &b, double &c, int k, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

auto obtain_Derivatives_b_c_CriticalPoint(double &bP, double &bT, double &cP, double &cT,
  double T, double P, Vec<double> &z, param &parameters, int k, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;   

auto dFds_CriticalPoint(Vec<double> &dFds, Vec<double> &u, Vec<double> &v, Vec<double> &z, 
  double s, double rho, double T, Vec<double> &lnFugCoeff_at_z,
  param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> double;  

// Inverse power method returns the smallest eigenvalue of a matrix
//
// https://www.cs.cmu.edu/afs/cs/academic/class/15859n-f16/Handouts/TrefethenBau/RayleighQuotient-27.pdf
auto smallestEigenValue(Vec<double> &A, Vec<double> &v, int order, int k) -> double;  


/////////// new critical point functions //////////////
auto Q(Vec<double> &A, double T, double rho, 
  param &parameters, Vec<double> &z, int ncomp, Vec<int> &idx, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

auto detQ(double &detQ, Vec<double> &A, double T, double rho, 
  param &parameters, Vec<double> &z, int ncomp, Vec<int> &idx, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;  

// Initial guess for Tc should be high to avoid no undesible values for Tc (heidemann and khalil, 1980)
// Initial guess for rhoc should be low to avoid no undesible values for rhoc (heidemann and khalil, 1980), i.e, rhoc corresponding to liquid-liquid equilibrium
auto HeidemanKhalil_Tc_Rhoc(double &rhoc, double &Tc, double &Pc, param &parameters, 
  Vec<double> &z, int ncomp, int maxIterT, int maxIterRho, double hrho, double hT, 
  double tol, bool &converge, int &nIterDensity,double &deterQ, double &B, 
  double &C, double &D, double &DPDrho, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

// Calculation of the quadratic term of the helmholtz free energy expansion
auto HeidemanKhalil_B(double &B, Vec<double> &deltaN, double Tc, double rhoc, 
  param &parameters, Vec<double> &z, int ncomp, Vec<int> &idx, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

auto second_order_numerical_derivative_of_lnfi_wrt_moleNumber(Vec<double> &D2lnfiDn2, 
  double T, double rho, param &parameters, Vec<double> &z, int ncomp, 
  Vec<int> &idx, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;  

// Calculation of the cubic term of the helmholtz free energy expansion
auto HeidemanKhalil_C(double &C_factor, double &C, Vec<double> &deltaN, double Tc, double rhoc, 
  param &parameters, Vec<double> &z, int ncomp, Vec<int> &idx, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;  

auto updateDeltaN (Vec<double> &Q, Vec<double> &deltaN, int order, Vec<int> &idx) -> void;

auto convergeT(double &deterQ, Vec<double> &Q, double &T, bool &converge, 
  int &nIter, double rho,int maxIter, double hT, double tol2, param &parameters, 
  Vec<double> &z, int ncomp, Vec<int> &indx, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

auto Calculate_DC_Drho (double &DC_Drho, double &deterQ, Vec<double> &Q, bool &converge, 
  int &nIter, double &T, Vec<double> &deltaN, double rho, int maxIter, double hT, 
  double hrho, double tol2, param &parameters, Vec<double> &z, int ncomp, 
  Vec<int> &indx, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;  

auto third_order_numerical_derivative_of_lnfi_wrt_moleNumber(Vec<double> &D3lnfiDn3, 
  double T, double rho, param &parameters, Vec<double> &z, int ncomp, 
  Vec<int> &idx, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

auto HeidemanKhalil_D(double &D, Vec<double> &deltaN, double T, double rho, 
  param &parameters, Vec<double> &z, int ncomp, Vec<int> &idx, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;  

auto trackCriticalPoints(Vec<double> &Tc, Vec<double> &Rhoc, 
  int npointsT, int npointsRho, Vec<double> &z, param &parameters, 
  Pair<double,double> &T_interval, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;  

auto directObjFuncTrackinCriticalPoint(int n, const double *X, int *undefined_flag, void *unused) -> double; 

// This function is used to calculate the equilibrium between water and CO2
// in the presence of fully dissociated electrolytes (NaCl and KCl) in the liquid phase
// there are 2 (co2+h2o) + ne (nº of electrolytes) components in liquid phase
// only two components in vapor phase are allowed
// It uses a succesive substitution method to solve the system of equations
auto equilibrium_H2O_otherVolatileComponent_and_electrolytes(double T, double P, 
  double molality, Vec<double> &ElecEstechiCoeff, Vec<int> &liq_indx, Vec<int> &vap_indx,
  int nMaxIter, double tol, Vec<double> &x, Vec<double> &y, 
  param &parameters_Liq, param &parameters_Vap, const Vec<Pair<String, int>> &SigmaComponents_Liq = Vec<Pair<String, int>>{}, 
  const Vec<String> &components_Liq = Vec<String> {},const int &ncomp_Liq = 0,
  const Vec<Pair<String, int>> &SigmaComponents_Vap = Vec<Pair<String, int>>{}, 
  const Vec<String> &components_Vap = Vec<String> {},const int &ncomp_Vap = 0,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr, kij_as_func_of_T kij_function_of_T = nullptr,
  const bool &verbose = false) -> void;


// This function is used to calculate the equilibrium between water and CO2
// in the presence of fully dissociated electrolytes (NaCl and KCl) in the liquid phase
// only four components in liquid phase are allowed (water+CO2+cation+anion)
// only two components in vapor phase are allowed
// It uses a newton-raphson method to solve the system of equations
auto equilibrium_H2O_otherVolatileComponent_and_electrolytes2(double T, double P, 
  double molality, int nMaxIter, double tol, Vec<double> &x, Vec<double> &y,
  param &parameters_Liq, param &parameters_Vap, Vec<int> &liq_indx, Vec<int> &vap_indx, 
  Vec<double> &ElecEstechiCoeff,
  const Vec<Pair<String, int>> &SigmaComponents_Liq = Vec<Pair<String, int>>{},
  const Vec<String> &components_Liq = Vec<String> {},const int &ncomp_Liq = 0,
  const Vec<Pair<String, int>> &SigmaComponents_Vap = Vec<Pair<String, int>>{},
  const Vec<String> &components_Vap = Vec<String> {},const int &ncomp_Vap = 0,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr, kij_as_func_of_T kij_function_of_T = nullptr,
  const bool &verbose = false) -> void;


// This function is used to calculate the equilibrium between water and CO2
// in the presence of fully dissociated electrolytes (NaCl and KCl) in the liquid phase
// only four components in liquid phase are allowed (water+CO2+cation+anion)
// only two components in vapor phase are allowed
// It uses a newton-raphson method to solve the system of equations
auto equilibrium_H2O_otherVolatileComponent_and_electrolytes3(double T, double P, 
  double molality, int nMaxIter, double tol, Vec<double> &x, Vec<double> &y,
  param &parameters_Liq, param &parameters_Vap, Vec<int> &liq_indx, Vec<int> &vap_indx,
  Vec<double> &ElecEstechiCoeff,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  const Vec<String> &components_Liq = Vec<String> {},const int &ncomp_Liq = 0,
  const Vec<Pair<String, int>> &SigmaComponents_Vap = Vec<Pair<String, int>>{},
  const Vec<String> &components_Vap = Vec<String> {},const int &ncomp_Vap = 0,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr, kij_as_func_of_T kij_function_of_T = nullptr,
  const bool &verbose = false) -> void;

double gibbs_objective(const Vec<double> &n, Vec<double> &grad, void *data);  

void equality_constraints(unsigned m, double *result, unsigned n, const double *n_in, double *grad, void *data);

auto calculate_absolute_chemical_potentials
(
  Vec<double> &mu_absolute,
  Vec<double> &dmu_i_dnj,
  double nmol, // number of moles in this phase
  int phaseFlag, // 0 for liquid, 1 for vapor
  Vec<double> &G_std, // standard Gibbs energy for each component
  Vec<double> &x,
  int ncomp,
  param &parameters,
  double T,
  double P,
  double Pr, // reference pressure in Pa, usually 1 bar = 1e5 Pa
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}
) -> void;  


String strip_phase_suffix(const String &key);
int find_component_index(const Vec<String> &components, const String &base_name);

struct ActivityDerivativeComparisonResult
{
  double max_abs_error_liq = 0.0;
  double max_abs_error_vap = 0.0;
  double rms_error_liq = 0.0;
  double rms_error_vap = 0.0;
};


auto compute_pure_water_ln_fugacity(
  const Vec<String> &species_names_Liq,
  const param &parameters_Liq,
  double T,
  double P,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents_Liq = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr) -> double;

auto compute_infinite_dilution_ln_fugacities(
  const Vec<String> &species_names_Liq,
  const param &parameters_Liq,
  double T,
  double P,
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents_Liq = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr) -> Vec<double>;

template <typename T>
auto copy_parameter_value(Vec<T> &dest, int dest_index, const Vec<T> &source, int source_index) -> void
{
  if (dest_index < 0 || source_index < 0) return;
  if (dest_index >= static_cast<int>(dest.size())) return;
  if (source_index >= static_cast<int>(source.size())) return;
  dest[dest_index] = source[source_index];
}

auto copy_component_parameters(const param &source, int source_index, param &destination, int destination_index) -> void;

auto read_kij_value(const param &parameters, int i, int j, int ncomp) -> double;

auto write_kij_value(param &parameters, int i, int j, int ncomp, double value) -> void;

auto has_temperature_dependent_sigma(const Vec<Pair<String, int>> &SigmaComponents, const String &name) -> bool;

auto has_temperature_dependent_sigma(const Vec<Pair<String, int>> &SigmaComponents) -> bool;


// inicio funções novas a partir de 1/12/2025
auto compute_liquid_activities(
  Vec<double> &activities,
  Vec<double> &DactivitiesDn,  
  const Vec<String> &components_Liq,
  const Vec<double> &n_liq,
  bool calculate_derivatives,
  double lnphi_pure_water,
  const Vec<double> &infinite_dilution_ln_fugacity,
  int co2_index,
  int water_index,
  double T,
  double P,
  param &parameters_Liq,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents_Liq,
  kij_as_func_of_T kij_function_of_T) -> void;

auto calculate_fugCoeff_from_moles(
  int flagPhase,
  bool calculate_derivatives,
  const Vec<double> &n,
  double T,
  double P,
  Vec<double> &lnFugCoeff,
  Vec<double> &DlnFugCoeffDT,
  Vec<double> &DlnFugCoeffDP,
  Vec<double> &DlnFugCoeffDx,
  Vec<double> &DlnFugCoeffDn,
  param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void;

auto calculate_pH(double &pH, double T, double P, const DVec &n, int HplusIdx, int WaterIdx,
  const DVec &infinite_dilution_ln_fugacities,
  param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void;  

// Solver para equilíbrio químico + de fases específico do caso H2O/CO2 aquoso
// (6 espécies na fase líquida, 2 na fase vapor e 3 coordenadas de reação).
struct PhaseChemicalEquilibriumResult
{
  bool converged{false};
  int outer_iterations{0};
  int inner_iterations{0};
  double variable_norm{0.0};
  double equation_norm{0.0};
  double liquid_charge{std::numeric_limits<double>::quiet_NaN()};
  double jacobian_max_abs_diff{std::numeric_limits<double>::quiet_NaN()};
  double jacobian_max_rel_diff{std::numeric_limits<double>::quiet_NaN()};
  std::size_t jacobian_max_abs_row{std::numeric_limits<std::size_t>::max()};
  std::size_t jacobian_max_abs_col{std::numeric_limits<std::size_t>::max()};
  std::size_t jacobian_max_rel_row{std::numeric_limits<std::size_t>::max()};
  std::size_t jacobian_max_rel_col{std::numeric_limits<std::size_t>::max()};
  std::size_t jacobian_tiny_entries_ignored_for_rel{0};
  double jacobian_max_abs_analytic{std::numeric_limits<double>::quiet_NaN()};
  double jacobian_max_abs_numerical{std::numeric_limits<double>::quiet_NaN()};
  double jacobian_max_rel_analytic{std::numeric_limits<double>::quiet_NaN()};
  double jacobian_max_rel_numerical{std::numeric_limits<double>::quiet_NaN()};
  String jacobian_max_abs_equation_label;
  String jacobian_max_abs_variable_label;
  String jacobian_max_rel_equation_label;
  String jacobian_max_rel_variable_label;
};

struct ThermodynamicConsistencyResult
{
  Vec<double> lnQ_minus_lnK;
  double water_ln_fugacity_ratio{std::numeric_limits<double>::quiet_NaN()};
  double co2_ln_fugacity_ratio{std::numeric_limits<double>::quiet_NaN()};
};

struct PhaseChemicalEquilibriumOptions
{
  bool use_numerical_jacobian{true};
  bool compare_jacobians{false};
  bool log_jacobian_comparison{false};
  bool diagnose_initial_jacobian_only{false};
};

auto solve_water_co2_phase_chemical_equilibrium(
  double T,
  double P,
  const Vec<double>& lnK,
  const Vec<Vec<double>>& stoich_matrix,
  Vec<double>& n_liq,
  Vec<double>& n_vap,
  Vec<double>& x_liq,
  Vec<double>& y_vap,  
  Vec<double>& reaction_coordinates,
  const Vec<double>& total_species,
  Vec<double>& equation_residuals,
  Vec<double>& variable_residuals,
  param& parameters_Liq,
  param& parameters_Vap,
  const Vec<Pair<String, int>>& SigmaComponents_Liq,
  const Vec<Pair<String, int>>& SigmaComponents_Vap,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String>& components_Liq,
  const Vec<String>& components_Vap,
  const Vec<double>& infinite_dilution_ln_fugacity,
  double lnphi_pure_water,
  int co2_index,
  int water_index,
  int max_outer_iterations = 25,
  int max_inner_iterations = 40,
  double tolerance = 1e-10,
  std::ostream& os = std::cout,
  const PhaseChemicalEquilibriumOptions& options = {}
) -> PhaseChemicalEquilibriumResult;

auto thermodynamic_consistency_check(
  double T,
  double P,
  const Vec<double>& lnK,
  const Vec<Vec<double>>& stoich_matrix,
  const Vec<double>& n_liq,
  const Vec<double>& n_vap,
  param& parameters_Liq,
  param& parameters_Vap,
  const Vec<Pair<String, int>>& SigmaComponents_Liq,
  const Vec<Pair<String, int>>& SigmaComponents_Vap,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String>& components_Liq,
  const Vec<String>& components_Vap,
  const Vec<double>& infinite_dilution_ln_fugacity,
  double lnphi_pure_water,
  int co2_index,
  int water_index) -> ThermodynamicConsistencyResult;

// fim funções novas a partir de 1/12/2025
