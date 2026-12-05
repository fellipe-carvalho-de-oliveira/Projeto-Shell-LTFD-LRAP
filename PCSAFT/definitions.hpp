#pragma once

#include "includes.hpp"

const static double kb = 1.380648465952442093e-23; // Boltzmann constant, J/K/particle = (m² kg) / (s² K)
const static double n_av = 6.02214076e+23; // Avogadro's number, particles/mol
const static double R = 8.314462618; // Universal gas constant, J/(mol K) = (m² kg) / (s² K mol)  https://physics.nist.gov/cgi-bin/cuu/Value?r
const static double pi = 3.141592653589793;
const static double dbl_epsilon = sqrt(2.22e-16); 
const static double e_chrg = 1.602176634e-19; // elementary charge, units of coulomb/electron from https://metricsystem.net/si/defining-constants/elementary-charge/
const static double perm_vac = 8.8541878188e-12; //Permittivity in vacuum, C²⋅kg^(−1)⋅m^(−3)⋅s², from https://physics.nist.gov/cgi-bin/cuu/Value?ep0
const static double tol_new_bissec = 1.e-9;  // Low temperatures/pressures require higher tolerances

/// Pcsaft types
enum PcsaftEOSModel {PCSAFT,A_PCSAFT,E_PCSAFT};  
const static int n_pcsaftTypes = E_PCSAFT + 1;

enum class IonicModel {DebyeHuckelOnly, DebyeHuckelBorn};

// Aliases
template<typename T>
using Vec = std::vector<T>;

template<typename T1,typename T2>
using Pair = std::pair<T1,T2>;

template<typename T1,typename T2, typename T3>
using Tuple = std::tuple<T1,T2,T3>;

using String = std::string;

template<typename Key, typename T>
using Map = std::unordered_map<Key, T>;

using DVec = Vec<double>;
using DMat = Vec<DVec>;

// Struct to store standard properties of a chemical species
struct StandardProperties {
    String species;  // Name of the species (with phase specification)
    String phase;    // Phase: "s" (solid), "l" (liquid), "g" (gas), "aq" (aqueous)
    double a;        // Parameter a
    double b;        // Parameter b
    double c;        // Parameter c
    double G_r;      // Standard Gibbs energy (J/mol)
    double H_r;      // Standard enthalpy (J/mol)
    double Cp_r;     // Standard heat capacity (J/mol/K)
};

// Template function that calculates the parameter in function of temperature: par
// its first derivative wrt temperature parT
// And its second derivative wrt temperature parTT
typedef void (*pcsaft_par_as_func_of_T)(int ncomp_changing_par, double T, 
  const Vec<Pair<String,int>> &components, Vec<double> &par0, Vec<double> &par, 
  Vec<double> &parT, Vec<double> &parTT);

// Template function that calculates the kij and its derivatives as a 
// function of temperature
typedef void (*kij_as_func_of_T)(double T, const Vec<String> &components, Vec<double> &kij,
  Vec<double> &kijT, Vec<double> &kijTT, int n);

// Structs
struct critical_coordinates
{
  double Pc;
  double Tc;
  double rhoc;
};

struct sat 
{
  Vec<double> dens_sat;
  double Psat;
};

struct param 
{
  Vec<double> m; // number of segments in a chain of the components
  Vec<double> sigma; // temperature-independent segment diameter of the components (Angstrom)
  Vec<double> epsilon; // depth of the potential well or dispersion energy, epsilon/Kb, temperature units (K)
  Vec<double> eassoc; // Association energy/kb, well depth , temperature units (K)
  Vec<double> kappa; // Effective association volume, dimensionless
  Vec<double> kij; // Binary Interaction Parameters  
  Vec<int> n_donor_sites; // Vector containing the number of electron donor sites each molecule 
  Vec<int> n_accep_sites; // Vector containing the number of electron acceptor sites each molecule 
  Vec<int> charge; // charge for ionic species, +1 for Na+, for example  
  Vec<double> dielec_const; // dielectric constant for species
  IonicModel ionic_model = IonicModel::DebyeHuckelOnly;
  void set_elements_size_ion(int n) 
  {
    if (m.empty() && sigma.empty() && epsilon.empty() && eassoc.empty() && 
      kappa.empty() && n_donor_sites.empty() && n_accep_sites.empty()
      && charge.empty() && dielec_const.empty())
    {    
      std::fill_n(std::back_inserter(m),n,0.);
      std::fill_n(std::back_inserter(sigma),n,0.);
      std::fill_n(std::back_inserter(epsilon),n,0.);
      std::fill_n(std::back_inserter(eassoc),n,0.);
      std::fill_n(std::back_inserter(kappa),n,0.);
      std::fill_n(std::back_inserter(kij),n*n,0.);
      std::fill_n(std::back_inserter(n_donor_sites),n,0);
      std::fill_n(std::back_inserter(n_accep_sites),n,0);
      std::fill_n(std::back_inserter(charge),n,0); 
      std::fill_n(std::back_inserter(dielec_const),n,0.);    
    }
  }    
  void set_elements_size_assoc(int n) 
  {
    if (m.empty() && sigma.empty() && epsilon.empty() && eassoc.empty() && 
      kappa.empty() && n_donor_sites.empty() && n_accep_sites.empty())
    {    
      std::fill_n(std::back_inserter(m),n,0.);
      std::fill_n(std::back_inserter(sigma),n,0.);
      std::fill_n(std::back_inserter(epsilon),n,0.);
      std::fill_n(std::back_inserter(eassoc),n,0.);
      std::fill_n(std::back_inserter(kappa),n,0.);
      std::fill_n(std::back_inserter(kij),n*n,0.);
      std::fill_n(std::back_inserter(n_donor_sites),n,0.);
      std::fill_n(std::back_inserter(n_accep_sites),n,0.);    
    }
  }
  void set_elements_size(int n) 
  {
    if (m.empty() && sigma.empty() && epsilon.empty())
    {
      std::fill_n(std::back_inserter(m),n,0.);
      std::fill_n(std::back_inserter(sigma),n,0.);
      std::fill_n(std::back_inserter(epsilon),n,0.);   
      std::fill_n(std::back_inserter(kij),n*n,0.);
    }
  }  
};

struct pcsaftProp 
{
  double P; // Pa, Pressure
  Vec<double> mu; // Chemical Potential of components in one phase, dimensionless
  Vec<double> ln_fugacity;  // ln of fugacity coefficients of components in one phase, dimensionless
  Vec<double> D_ln_fugacity_Dxj; // Derivative of lnphi wrt molar fraction at constant Temperature and density  
  Vec<double> ln_fugacity_coefficients;  // ln of fugacity coefficients of components in one phase, dimensionless
  Vec<double> D_ln_fugacity_coefficients_Dxj; // Derivative of lnphi wrt molar fraction at constant Temperature and density
  Vec<double> D_ln_fugacity_coefficients_Drho; // Derivative of lnphi wrt density at constant Temperature (m³/mol)
  Vec<double> D_ln_fugacity_coefficients_DT; // Derivative of lnphi wrt temperature at constant density (1/K)
  Vec<double> D_ln_fugacity_coefficients_DP; // Derivative of lnphi wrt Pressure at constant Temperature (1/Pa)
  double PD; // Derivative of pressure wrt density, Pa/(mol/m³)
  double PDD; // Second derivative of pressure wrt density, Pa/(mol/m³)²
  double PDDD; // Third derivative of pressure wrt density, Pa/(mol/m³)³
  double PT; // Derivative of pressure wrt temperature, Pa/K
  double PTT; // second Derivative of pressure wrt temperature, Pa/K/K
  double Ares; // Residual Helmholtz Free energy, dimensionless
  double AresD; // Derivative of Residual Helmholtz Free energy wrt density, m³/mol
  double AresT; // Derivative of Residual Helmholtz Free energy wrt Temperature, 1/K
  double AresTT; // second derivative of Residual Helmholtz Free energy wrt Temperature, 1/K/K
  double Hres; // Residual Enthalpy, J/mol
  double Gres; // Residual Gibbs Free energy, J/mol
  double GresD; // Derivative of Residual Gibbs Free energy wrt density, m³/mol
  double Z; // Compressibility factor, Dimensionless
  Vec<double> Zxj; // Derivative of Compressibility factor wrt molar fraction 
  Vec<double> Pxj; // Derivative of Pressure factor wrt molar fraction 
  double ZD; // Derivative of Compressibility factor wrt density, m³/mol
  double ZDD; // Second derivative of compressibility factor wrt density, (m³/mol)² 
  double ZDDD; // Third derivative of compressibility factor wrt density, (m³/mol)³
  double ZT; // Derivative of Compressibility factor wrt Temperature, 1/K
  double ZTT; // Second Derivative of Compressibility factor wrt Temperature, 1/K/K
  double Cvres; // Isochoric heat capacity, J/mol/K 
  double kappaT; // Isothermal compressibility, m²/N
  double alpha; // Isobaric expansivity, 1/K
  double Cpres; // Isobaric heat capacity, J/mol/K
  Vec<double> testVec;
  Vec<double> testVecDeriv;
  double test;
  double testDeriv;

  auto setElementsZero() -> void
  {
    P = 0.;
    std::fill(ln_fugacity.begin(),ln_fugacity.end(),0.);  
    std::fill(D_ln_fugacity_Dxj.begin(),D_ln_fugacity_Dxj.end(),0.);  
    std::fill(ln_fugacity_coefficients.begin(),ln_fugacity_coefficients.end(),0.);  
    std::fill(mu.begin(),mu.end(),0.);  
    std::fill(D_ln_fugacity_coefficients_Dxj.begin(),D_ln_fugacity_coefficients_Dxj.end(),0.);  
    std::fill(D_ln_fugacity_coefficients_Drho.begin(),D_ln_fugacity_coefficients_Drho.end(),0.);  
    std::fill(D_ln_fugacity_coefficients_DT.begin(),D_ln_fugacity_coefficients_DT.end(),0.);  
    std::fill(D_ln_fugacity_coefficients_DP.begin(),D_ln_fugacity_coefficients_DP.end(),0.);  
    PD = 0.; 
    PDD = 0.; 
    PDDD = 0.; 
    PT = 0.; 
    PTT = 0.; 
    Ares = 0.; 
    AresT = 0.; 
    AresTT = 0.;
    Hres = 0.; 
    Gres = 0.;
    Z = 0.; 
    std::fill(Zxj.begin(),Zxj.end(),0.);  
    std::fill(Pxj.begin(),Pxj.end(),0.);  
    ZD = 0.;
    ZDD = 0.; 
    ZDDD = 0.; 
    ZT = 0.;
    ZTT = 0.; 
    Cvres = 0.; 
    kappaT = 0.;
    alpha = 0.; 
    Cpres = 0.; 
  }
};

struct result_T_P {
  Vec<double> rho; // Density
  Vec<double> ln_fugacity_coefficients;  // ln of fugacity coefficients of components in one phase
  Vec<double> mu; // Chemical Potential of components in one phase
  Vec<double> Ares; // Residual Helmholtz Free energy
  Vec<double> Gres; // Residual Gibbs Free energy
  void setElementsZero() 
  {
    std::fill(rho.begin(),rho.end(),0.);
    std::fill(ln_fugacity_coefficients.begin(),ln_fugacity_coefficients.end(),0.);
    std::fill(mu.begin(),mu.end(),0.);
    std::fill(Ares.begin(),Ares.end(),0.);
    std::fill(Gres.begin(),Gres.end(),0.);
  }
};


struct IsocurveOpts
{
  // Settings for Newton iterations
  int MaxNewtonIter;
  double NewtonTol;

  // Evaluates the Jacobian Matrix Analytically if it is true, otherwise the Jacobian Matrix is calculated Numerically
  bool EvalAnalyticalJacobian;

  // Evaluates the Sensibility Matrix if it is true, otherwise it is not calculated
  bool ChangeSpecfVarBasedOnSensi;

  // Target number of iterations ( for selecting step size )
  int TargetIter;
  
  // Maximum change in specification
  double MaxDeltaSpec;

  // Maximum percentage variation in specified variable
  double MaxPercVarSpecVariable;  

  // Minimum change in specification
  double MinDeltaSpec;  

  // Tolerance for the detection of the critical point
  double CritPointTol;
  
  // Whether to use polynomial regression to generate initial estimates or not
  bool UseCubicInterpolation;

  // Maximum condition number of system matrix in polynomial regression
  double MaxCondInterpol;

  // Decides if the critical point will be calculated or not
  bool CalculateCritPoint;

  // Temperature interval for critical point searching
  Pair<double,double> T_interval;

  // Set verbosity
  bool Verbose;  

};

struct FlashOpts
{
  // Settings for Newton iterations
  int MaxNewtonIter;
  double NewtonTol;

  // Evaluates the Jacobian Matrix Analytically if it is true, otherwise the Jacobian Matrix is calculated Numerically
  bool EvalAnalyticalJacobian;

  // Set verbosity
  bool Verbose;  

  // Opt-in physical stopping policy of flashAtConst_T_and_P_finding_beta (docs/pabsch-convergence-policy.md):
  // Rachford-Rice solved to a residual of 1e-13, and acceptance only when fresh fugacities satisfy
  // isofugacity 1e-10, material balance and normalization 1e-12 and both density roots reproduce P within 1e-9.
  // When false the legacy composition-step criterion is used (CCE and other consumers keep their results).
  bool PhysicalStopPolicy = false;
};



// Function that print matrices
// a (r X c) 
template<typename T>
auto printMatrix(Vec<Vec<T>> &a, int r, int c) -> void
{
  for(auto i=0;i<r;i++)
  {
    for(auto j=0;j<c;j++)
    {
      std::cout << a[i][j] << "\t"; 
    }
    std::cout << "\n";
  }

}  

// Function that print matrices
// a (r X c) 
template<typename T>
auto printMatrixAs1DVector(Vec<T> &a, int r, int c) -> void
{
  for(auto i=0;i<r;i++)
  {
    for(auto j=0;j<c;j++)
    {
      std::cout << a[j+i*c] << "\t"; 
    }
    std::cout << "\n";
  }
}  


// Returns the maximum value between two numbers
template<typename T>
auto MAX(T a, T b) -> T
{
  return b > a ? b : a;
};

// Run time error
template<typename T>
auto nrerror(const T error_text) -> void
{
  std::cerr << "Run-time error..." << std::endl;
  std::cerr << error_text << std::endl;
  std::cerr << "...now exiting to system..." << std::endl;
  exit(1);
};  


// Prints the ratio between the max and the minimum value of a vector
template<typename T>
auto ratioMaxMinValueOfVector(Vec<T> &vec, int indexOfSumming) -> void
{
  for (auto i = 0; i < vec.size(); i++) vec[i] = std::abs(vec[i]);
  auto max = *max_element(vec.begin(), vec.end());
  auto min = *min_element(vec.begin(), vec.end());
  auto ratio = (min > 1e-16)? max/min : max - min;
  if (ratio > 1.e5) std::cout << "Sum. index = " << indexOfSumming
    << ",\tratio = " << ratio
    << ",\tmin = " << min << std::endl;
};
