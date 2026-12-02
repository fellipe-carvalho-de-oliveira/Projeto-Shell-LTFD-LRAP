#include "saturation.hpp"

auto directObjFuncSaturation(int n, const double *X, int *undefined_flag, void *unused) -> double
{
  cntSaturation++;
  auto densL = X[0];
  auto densV = X[1];
  auto T = T_Saturation;
  auto parameters = parametersSaturation;
  static pcsaftProp thermoProps;
  static Vec<double> z{1.};  
  pcsaft_T_rho(thermoProps,T,densL,z,parameters,sigma_function_of_TSaturation,SigmaComponentsSaturation,kij_function_of_TSaturation,componentsSaturation);
  auto res1 = thermoProps; 
  pcsaft_T_rho(thermoProps,T,densV,z,parameters,sigma_function_of_TSaturation,SigmaComponentsSaturation,kij_function_of_TSaturation,componentsSaturation);
  auto res2 = thermoProps;  

  return (log(res1.P) - log(res2.P))*(log(res1.P) - log(res2.P)) + 
    (res1.ln_fugacity_coefficients[0] - res2.ln_fugacity_coefficients[0])*
    (res1.ln_fugacity_coefficients[0] - res2.ln_fugacity_coefficients[0]);    
}

auto saturationOneComponent(sat &satProps, double T,param &parameters,bool &test, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  // Input 
  //     T: Temperature (K)   
  //     x: mole fractions of species (vector(n_comp))
  //     parameters: struct containing parameters of PC-SAFT 
  //
  //
  // Output
  //     Result: Struct containing the vector satProps (density of saturated phases) and
  //       Psat (Saturation Pressure)     
  //
  // --------------------------------------------------------------------------------

  // Return those values if function returned precociously (n_rootsPD < 2)
  satProps.dens_sat[0] = 1000.; // Liq. density
  satProps.dens_sat[1] = 1000.; // Vap. density
  satProps.Psat = 1.e5; 

  static pcsaftProp thermoProps;
  static result_T_P propsTP;   
  static Vec<double> rho_range(2);
  int n_rootsP, n_rootsPD; // nº of roots of the Pressure and its derivative wrt density 
  rho_range = {1.e-10,0.745}; // Reduced densities or packing fractions, eta, rho[0] -> gas, rho[1] -> liquid, gas-liquid equilibrium
  
  static Vec<double> z{1.}; // mol fraction of pure component

  // Calculating the factor to be multiplied to reduced densites to get densites in mol/m³
  static double di;
  if (!parameters.charge.empty()) 
  {
    if (charge(0) != 0) di = sigma(0)*(1.-0.12); //for ions the diameter is assumed to be temperature independent (see Held et al. 2014) 
    else di = parameters.sigma[0]*(1.-0.12*exp(-3.*epsilon(0)/T)); // Angs³ EQ. 3
  }
  else di = parameters.sigma[0]*(1.-0.12*exp(-3.*epsilon(0)/T)); // Angs³ EQ. 3
  auto aux = z[0]*parameters.m[0]*(di*di*di); // Angs³/parti    
  auto factor = 6./pi/aux*1.0e30/n_av; // mol/m³, Based on EQ. 9
  rho_range[0] *= factor; 
  rho_range[1] *= factor; 
   
  // Zbrak method for determining the nº of roots of PD (Pressure derivative wrt density) 
  // within the reduced density range 1.e-50 - 0.8
  auto n_intervals = 100;
  auto max_roots = 8;  // 6 roots + P(0) + P(inf)
  static Vec<double> rhob1(max_roots);  // the nº of elements of this vector is the max number of roots to be found which should be the number of phases
  static Vec<double> rhob2(max_roots);
  std::fill(rhob1.begin(),rhob1.end(),0.);
  std::fill(rhob2.begin(),rhob2.end(),0.);
  zbrakPD(thermoProps,rho_range[0],rho_range[1],n_intervals,rhob1,rhob2,n_rootsPD,T,z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  if (n_rootsPD < 2) {test = true; return;}
  static Vec<double> rho_extr;
  std::fill(rho_extr.begin(),rho_extr.end(),0.);
  rho_extr.resize(n_rootsPD);
  for (auto i = 0; i < n_rootsPD; i++)
    newton_bissectionD(thermoProps,rho_extr[i],rhob1[i],rhob2[i],T,z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

  std::sort(rho_extr.begin(),rho_extr.end(),std::greater<double>());

  double rhoMin, rhoMax;
  auto rho1 = rho_extr[1];
  auto rho2 = rho_extr[0];

  // Finding rhoMax
  pcsaft_T_rho(thermoProps,T,rho1,z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  auto P1 = thermoProps.P; 
  newton_bissection(thermoProps,rhoMax,rho2,rho_range[1],P1,T,z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

  pcsaft_T_rho(thermoProps,T,rho2,z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  auto P2 = thermoProps.P;  
 
  if (P2 > 0.)
  {
    newton_bissection(thermoProps,rhoMin,rho_range[0],rho1,P2,T,z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  }
  else
  {
    auto P = 1.e-16;
    newton_bissection(thermoProps,rho2,rho2,rhoMax,P,T,z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    newton_bissection(thermoProps,rhoMin,1.e-60,rho1,P,T,z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  }

  auto dimension = 2;
  static Vec<double> X(dimension),F(dimension);
  double l[dimension], u[dimension];
  l[0] = rho2;   l[1] = rhoMin;
  u[0] = rhoMax; u[1] = rho1;
  X[0] = (l[0] + u[0])*0.5;
  X[1] = (l[1] + u[1])*0.5;

  /*// Begin Direct optimization for Newton's method initial guess 
  bool check;  
  double X0[2];
  auto maxits = 100;
  auto max_feval = 100;
  double minf;
  auto force_stop = 0;
  T_Saturation = T;
  parametersSaturation = parameters;  
  sigma_function_of_TSaturation = sigma_function_of_T;
  SigmaComponentsSaturation = SigmaComponents;
  kij_function_of_TSaturation = kij_function_of_T;
  componentsSaturation = components;  
  cntSaturation = 0;
  std::cout << "Direct optimization: "; 
  auto info = direct_optimize(directObjFunc, NULL, dimension, l, u, X0, &minf,
    maxits, max_feval, 0, 0, 0, 0, 0.0, -1.0, &force_stop, -1.e-100, 0.0, 
    0, DIRECT_GABLONSKY); // penultimate argument can be a file stream, 
                          // stdout (for printing in terminal), or 0 to not print
  printf("min f = %g at (%g,%g) after %d evals, Temp = %g K, return value %d\n",minf, X0[0], 
    X0[1], cntSaturation,T, info);  
  assert(("Direct converged to the same value of density for liquid and vapor phases",(!(minf == 0))));
  // End Direct optimization for Newton's method initial guess 
  X[0] = X0[0];
  X[1] = X0[1];  */  
  
  auto nNewIter = 0;
  auto converge = true; 
  newtFirstImpleLog(nNewIter,X,F,T,parameters,l,u,converge,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  if (!converge) 
  {
    std::cout << "Newton's method did not converge for T = " << T << " K" << std::endl;
    std::cout << "m = " << parameters.m[0] << std::endl;
    std::cout << "sigma = " << parameters.sigma[0] << std::endl;
    std::cout << "epsilon = " << parameters.epsilon[0] << std::endl;
    if (!parameters.kappa.empty())
    {
      std::cout << "kappa = " << parameters.kappa[0] << std::endl;
      std::cout << "eassoc = " << parameters.eassoc[0] << std::endl;
      std::cout << "n_accep_sites = " << parameters.n_accep_sites[0] << std::endl;
      std::cout << "n_accep_sites = " << parameters.n_donor_sites[0] << std::endl;
    }
    exit(0); 
  }

  satProps.dens_sat[0] = X[0]; // Liq. density
  satProps.dens_sat[1] = X[1]; // Vap. density
  pcsaft_T_rho(thermoProps,T,X[0],z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);      
  satProps.Psat = thermoProps.P; 
  
}  

auto newtFirstImpleLog(int &nNewIter, Vec<double> &X, Vec<double> &F, double T, 
  param &parameters, double *lb, double *ub, bool &converge, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  static pcsaftProp thermoProps;
  static Vec<double> z{1.};  
  static double J[2][2],J_inv[2][2],dX[2],X_new[2];
  double errL, errV;
  auto max_iter = 50;
  auto tol = tol_new_bissec;
  auto tol2 = tol*tol;
  double alphaL, alphaV;
  auto alphaMin = 1.e-50;
  auto rho2 = log(lb[0]), rhoMin = log(lb[1]), rhoMax = log(ub[0]), rho1 = log(ub[1]);  
  X[0] = log(X[0]);
  X[1] = log(X[1]);
  nNewIter = 0;
  for(auto j = 0; j < max_iter; j++)
  {
    auto rhoL = exp(X[0]);
    auto rhoV = exp(X[1]);
    pcsaft_T_rho(thermoProps,T,rhoL,z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    auto res1 = thermoProps; 
    pcsaft_T_rho(thermoProps,T,rhoV,z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    auto res2 = thermoProps;    
    F[0] = log(res1.P) - log(res2.P);
    F[1] = res1.ln_fugacity_coefficients[0] - res2.ln_fugacity_coefficients[0];
    J[0][0] = (rhoL/res1.P)*res1.PD;        
    J[0][1] = -(rhoV/res2.P)*res2.PD; 
    J[1][0] = res1.D_ln_fugacity_coefficients_Drho[0]*rhoL;    
    J[1][1] = -res2.D_ln_fugacity_coefficients_Drho[0]*rhoV;  

    // Calculation of the Jacobian Matrix Inverse 
    auto factor1 = 1. / (J[0][0] * J[1][1] - J[0][1] * J[1][0]);
    J_inv[0][0] = J[1][1]*factor1;
    J_inv[0][1] = -J[0][1]*factor1;
    J_inv[1][0] = -J[1][0]*factor1;
    J_inv[1][1] = J[0][0]*factor1;

    dX[0] = -(J_inv[0][0]*F[0] + J_inv[0][1]*F[1]);
    dX[1] = -(J_inv[1][0]*F[0] + J_inv[1][1]*F[1]);
      
    X_new[0] = X[0] + dX[0];
    X_new[1] = X[1] + dX[1];

    auto testDensLiq = ((X_new[0] < rho2) || (X_new[0] > rhoMax)); 
    if (testDensLiq)
    {
      alphaL = 1.;
      while (testDensLiq)
      { 
        alphaL *= 0.6;
        if (alphaL < alphaMin)
        {
          std::cout << "Relax. factor for liq. dens. did not work for T = " << T << " K" << std::endl;
          std::cout << "m = " << parameters.m[0] << std::endl;
          std::cout << "sigma = " << parameters.sigma[0] << std::endl;
          std::cout << "epsilon = " << parameters.epsilon[0] << std::endl;
          if (!parameters.kappa.empty())
          {
            std::cout << "kappa = " << parameters.kappa[0] << std::endl;
            std::cout << "eassoc = " << parameters.eassoc[0] << std::endl;
            std::cout << "n_accep_sites = " << parameters.n_accep_sites[0] << std::endl;
           std::cout << "n_accep_sites = " << parameters.n_donor_sites[0] << std::endl;
          }
          exit(0); 
        }
        X_new[0] = X[0] + dX[0]*alphaL;
        testDensLiq = ((X_new[0] < rho2) || (X_new[0] > rhoMax)); 
      }
    }

    auto testDensVap = ((X_new[1] < rhoMin) || (X_new[1] > rho1)); 
    if (testDensVap)
    {
      alphaV = 1.;
      while (testDensVap)
      {
        alphaV *= 0.6;
        if (alphaV < alphaMin)
        {
          std::cout << "Relax. factor for vap. dens. did not work for T = " << T << " K" << std::endl;
          std::cout << "m = " << parameters.m[0] << std::endl;
          std::cout << "sigma = " << parameters.sigma[0] << std::endl;
          std::cout << "epsilon = " << parameters.epsilon[0] << std::endl;
          if (!parameters.kappa.empty())
          {
            std::cout << "kappa = " << parameters.kappa[0] << std::endl;
            std::cout << "eassoc = " << parameters.eassoc[0] << std::endl;
            std::cout << "n_accep_sites = " << parameters.n_accep_sites[0] << std::endl;
           std::cout << "n_accep_sites = " << parameters.n_donor_sites[0] << std::endl;
          }
          exit(0); 
        }        
        X_new[1] = X[1] + dX[1]*alphaV;
        testDensVap = ((X_new[1] < rhoMin) || (X_new[1] > rho1)); 
      }  
    } 

    errL = dX[0]/X[0];
    errL *= errL;
    errV = dX[1]/X[1];
    errV *= errV;
    auto test = ((errL < tol2) && (errV < tol2)); 
    if (test) break;   

    X[0] = X_new[0];
    X[1] = X_new[1];

    nNewIter++;
  }

  if (nNewIter == max_iter) 
  {
    converge = false;
    std::cout << "Error in ln of vapor density ("<< dX[1]/X[1] 
    << ") and/or error in ln of liquid density (" << dX[0]/X[0]
    << ") is/are greater than the tolerance " << tol 
    << " for T = " << T << " K during saturation point calculation. \n" 
    << "It means the Psat for this liquid at that temperature is too low. \n" 
    << "It's often due to the relaxation parameter for the Newton's Method." 
    << std::endl; 
  }
  else 
  {
    converge = true;
    X[0] = exp(X_new[0]);
    X[1] = exp(X_new[1]);
    std::cout << "Newton's method converged with " << nNewIter 
    << " iterations, X("<<X[0]<<", "<<X[1]<<"), F("
    <<F[0]<<", "<<F[1]<<"), for Temp = "<< T <<" K" << std::endl;
  }  
}

auto saturationCurveOneComponent(double T0, double TF, int npoints, param &parameters, 
  Vec<double> &liq_dens, Vec<double> &vap_dens, Vec<double> &Psat, Vec<double> &Tsat, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void 
{
  // Input  
  //     T0: Initial temperature (K)
  //     TF: Final temperature (K)
  //     npoints: number of points
  //     parameters: struct containing parameters of PC-SAFT 
  //
  // Output
  //     liq_dens: Vector containing liquid densities (mol/m³)
  //     vap_dens: Vector containing vapor densities (mol/m³)
  //     Psat: Vector containing Saturation Pressures (Pa)
  //     Tsat: Vector containing Saturation Temperatures (K)  
  //
  // --------------------------------------------------------------------------------  

  liq_dens.resize(npoints);
  vap_dens.resize(npoints);
  Tsat.resize(npoints);
  Psat.resize(npoints);

  auto incre = (TF-T0)/((double)npoints-1.); 
  auto T = T0;
  static sat satProps;
  satProps.dens_sat.resize(2);

  bool test = false;

  for (auto i = 0; i < npoints; i++)
  {
    saturationOneComponent(satProps,T,parameters,test,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    liq_dens[i] = satProps.dens_sat[0];
    vap_dens[i] = satProps.dens_sat[1];
    Psat[i] = satProps.Psat;
    Tsat[i] = T;
    T += incre;
  }

}

auto criticalCoordinatesPureComp(double T0, double rho0, 
  critical_coordinates &crtPoint, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{

  static pcsaftProp thermoProps;
  static Vec<double> z{1.}; // mol fraction of pure component
  auto max_iter = 100000;

  // Newton's Method
  static double X[2],F[2],J[2][2],J_inv[2][2],dX[2],errT,errRho,DP_Drho,D2P_Drho2;
  X[0] = T0;
  X[1] = rho0;  
  auto tol = tol_new_bissec;
  auto tol2 = tol*tol;
  auto alphaT = 1.e-2;
  auto alphaRho = 1.e-2;
  auto count = 0;
  for(auto i = 0; i < max_iter; i++)
  {
    pcsaft_T_rho(thermoProps,X[0],X[1],z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    F[0] = thermoProps.PD;
    F[1] = thermoProps.PDD;

    DP_Drho = thermoProps.PD;
    D2P_Drho2 = thermoProps.PDD;

    auto test = (F[0]*F[0] < tol2) && (F[1]*F[1] < tol2);
    if (test) break;

    // Deriv. of PD wrt D
    auto PD_D = thermoProps.PDD;

    // Deriv. of PDD wrt D
    auto PDD_D = thermoProps.PDDD;    

    // Derivatives wrt T
    auto hT = dbl_epsilon*X[0]; 
    pcsaft_T_rho(thermoProps,X[0]+hT,X[1],z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    auto PD_plus = thermoProps.PD;
    auto PDD_plus = thermoProps.PDD;
    pcsaft_T_rho(thermoProps,X[0]-hT,X[1],z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    auto PD_minus = thermoProps.PD;
    auto PDD_minus = thermoProps.PDD;  

    auto PD_T = (PD_plus - PD_minus)/2./hT; 
    auto PDD_T = (PDD_plus - PDD_minus)/2./hT; 

    // Calculation of Jacobian Matrix
    J[0][0] = PD_T;        
    J[0][1] = PD_D;
    J[1][0] = PDD_T;    
    J[1][1] = PDD_D;    

    // Calculation of the Jacobian Matrix Inverse 
    auto factor1 = 1. / (J[0][0] * J[1][1] - J[0][1] * J[1][0]);
    J_inv[0][0] = J[1][1]*factor1;
    J_inv[0][1] = -J[0][1]*factor1;
    J_inv[1][0] = -J[1][0]*factor1;
    J_inv[1][1] = J[0][0]*factor1;

    dX[0] = -(J_inv[0][0]*F[0] + J_inv[0][1]*F[1]);
    dX[1] = -(J_inv[1][0]*F[0] + J_inv[1][1]*F[1]);

    if (abs(dX[0]/X[0]) < 0.1) X[0] += dX[0];
    else X[0] += dX[0]*alphaT;
    if (abs(dX[1]/X[1]) < 0.1) X[1] += dX[1];
    else X[1] += dX[1]*alphaRho;

    errT = dX[0];  
    errRho = dX[1];

    count++;
  }

  if (count == max_iter) 
  {
    std::cout << "Abs. error in Temperature ("<< abs(errT) 
    << ") and/or Abs. error in rho (" << abs(errRho)
    << "). PD ("<< DP_Drho <<") or PDD ("<< D2P_Drho2 <<") is/are greater than the tolerance" << tol  
    << ". It could not find critical coordinates." 
    << std::endl; 
    exit(0);
  }
  else
  {
    crtPoint.Tc = X[0];
    crtPoint.rhoc = X[1];
    pcsaft_T_rho(thermoProps,X[0],X[1],z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    crtPoint.Pc = thermoProps.P;     
    std::cout << "Critical coordinates calculation converged\nTc = "<< crtPoint.Tc <<
    "\nrhoc = "<< crtPoint.rhoc <<"\nPc = "<<  crtPoint.Pc <<"\nAbs. error in Temperature = "
    << abs(errT) << "\nAbs. error in rho = " << abs(errRho) << "\nPD = "<< DP_Drho <<"\nPDD = "
    << D2P_Drho2 << std::endl;     
  }
  
}
