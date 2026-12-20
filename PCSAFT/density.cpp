#include "density.hpp"
// Density solvers use the EOS evaluation and parameter accessors locally.
#include "pcsaft_association.hpp"
#include "density_parameter_derivatives.hpp"
#include "pressure_parameter_derivatives.hpp"

auto calculating_density_topliss(pcsaftProp &thermoProps, Vec<double> &rho, int &n_rootsP, double T, double P, Vec<double> &x, 
  param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{ 
  //                Topliss algorithm
  // Topliss, R. J., Dimitrelis, D., & Prausnitz, J. M. (1988). 
  // Computational aspects of a non-cubic equation of state for 
  // phase-equilibrium calculations. Effect of density-dependent mixing rules. 
  // Computers & chemical engineering, 12(5), 483-489.  
  //
  //                Changes:
  // rho_ub (upper boundary) = 0.95*rho_lim  (prevents calculating P and dP/drho multiple times) 
  //
  //                Returns one or two roots
  // type C curve -> supercritical ............-> one root
  // type B curve -> critical or supercritical -> one root
  // type A curve -> Liq/Vap phase envelope ...-> two roots: vapor and liquid

  // General Settings 
  auto n_comp = x.size(); 
  assert(("The number of components should be greater then 0", n_comp > 0));
  auto rho_lim = 0.7405;  // density which P tends to infinity (max packing)

  // Calculating the factor to be multiplied to reduced densites to get densites in mol/m³
  static double factor,di;
  auto summation = 0.;
  if (!parameters.charge.empty())
  {
    for (auto i = 0; i < n_comp; i++)
    {
      if (charge(i) != 0) 
      {
        di = sigma(i)*(1.-0.12); //for ions the diameter is assumed to be temperature independent (see Held et al. 2014) 
        summation += x[i]*m(i)*(di*di*di); // Angs³/parti
      } 
      else
      {
        di = sigma(i)*(1.-0.12*exp(-3.*epsilon(i)/T)); // Angs³ EQ. 3
        summation += x[i]*m(i)*(di*di*di); // Angs³/parti
      }
    }  
  }
  else
  {
    for (auto i = 0; i < n_comp; i++) 
    {
      di = sigma(i)*(1.-0.12*exp(-3.*epsilon(i)/T)); // Angs³ EQ. 3
      summation += x[i]*m(i)*(di*di*di); // Angs³/parti
    }
  }
  factor = 6./pi/summation*1.0e30/n_av;

  // limit density in mol/m³
  rho_lim *= factor;  

  auto rho_lb = factor*1.e-10;  
  auto rho_ub = rho_lim*0.95;

  // Calculating d²P/drho²(rho=0) 
  pcsaft_T_rho(thermoProps,T,rho_lb,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  auto d2P_drho2_lb = thermoProps.PDD;

  // if d2P_drho2_lb > 0 there is no minimum in dP/drho (type-C curve.)
  if (d2P_drho2_lb > 0.)
  {
    n_rootsP = 1;
    auto old_size = rho.size();
    if (n_rootsP != old_size) rho.resize(n_rootsP);    
    newton_bissection(thermoProps,rho[0],rho_lb,rho_ub,P,T,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    return;  // routine finishes here
  } 

  // if d2P_drho2_lb < 0, we can have type-B or type-A curve which depends on 
  // the dP/drho signal at rho_infle (inflection point)  
  
  // Finding location of the inflection point (d2P_drho2 = 0)
  static double rho_inflec;
  newton_bissectionDD(thermoProps,rho_inflec,rho_lb,rho_ub,T,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

  pcsaft_T_rho(thermoProps,T,rho_inflec,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  auto dP_drho_inflec = thermoProps.PD;

  // if dP_drho_inflec > 0, P(rho) contains an inflection but no extrema (type-B curve)
  // the roots has, therefore, been isolated
  if (dP_drho_inflec > 0.)
  {
    n_rootsP = 1;
    auto old_size = rho.size();
    if (n_rootsP != old_size) rho.resize(n_rootsP);    
    newton_bissection(thermoProps,rho[0],rho_lb,rho_ub,P,T,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    return; // routine finishes here
  }   

  // if dP_drho_inflec < 0, P(rho) contains a maximum and a minimum (type-A curve)
   
  // Finding extrema points of P(rho) curve: rho_max, rho_min, P_max, P_min  
  static double rho_max, rho_min;
  newton_bissectionD(thermoProps,rho_max,rho_lb,rho_inflec,T,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  newton_bissectionD(thermoProps,rho_min,rho_inflec,rho_ub,T,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  pcsaft_T_rho(thermoProps,T,rho_max,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  auto P_max = thermoProps.P;
  pcsaft_T_rho(thermoProps,T,rho_min,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  auto P_min = thermoProps.P;  

  static double rho_liq, rho_vap;
  if (P > P_max) // only liquid phase
  {
    n_rootsP = 1;
    auto old_size = rho.size();
    if (n_rootsP != old_size) rho.resize(n_rootsP);    
    newton_bissection(thermoProps,rho[0],rho_min,rho_ub,P,T,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    return;
  }  
  else if (P_min > P) // only gas phase
  {
    n_rootsP = 1;
    auto old_size = rho.size();
    if (n_rootsP != old_size) rho.resize(n_rootsP);    
    newton_bissection(thermoProps,rho[0],rho_lb,rho_max,P,T,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    return;
  }   
  else // liquid and gas phases
  {
    newton_bissection(thermoProps,rho_vap,rho_lb,rho_max,P,T,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    newton_bissection(thermoProps,rho_liq,rho_min,rho_ub,P,T,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    n_rootsP = 2;
    auto old_size = rho.size();
    if (n_rootsP != old_size) rho.resize(n_rootsP); 
    rho[0] = rho_vap; 
    rho[1] = rho_liq;    
    return;
  }
 
}

auto calculating_density_zbrak(pcsaftProp &thermoProps, Vec<double> &rho,int &n_rootsP, double T, double P, Vec<double> &x, 
  param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components, bool log_density_failures) -> void
{
  // Keep the existing empty-composition guard but avoid noisy terminal tracing in production runs.
  if (x.size() == 0)
  {
    std::cerr << "DENSITY_CRASH: T=" << T << " P=" << P
              << " x.size()=" << x.size()
              << " params.m.size()=" << parameters.m.size() << '\n';
    std::cerr.flush();
  }

  //if ((P < 100.) || (P > 200.e6) || (T < 200.) || (T > 2000.0) || (std::isnan(T)) || (std::isnan(P))) {n_rootsP == 0; std::cout << "Extreme temperature (" << T <<" K) or pressure (" << P <<" Pa)" << std::endl; return;}  

  // General Settings
  auto n_comp = x.size();
  if (n_comp == 0) { n_rootsP = 0; return; }
  assert(("The number of components should be greater than 0", n_comp > 0));
  static Vec<double> rho_range(2);

  // Calculating the factor to be multiplied to reduced densites to get densities in mol/m³
  static double factor,di;
  auto summation = 0.;
  if (!parameters.charge.empty())
  {
    for (auto i = 0; i < n_comp; i++)
    {
      if (charge(i) != 0) 
      {
        di = sigma(i)*(1.-0.12); //for ions the diameter is assumed to be temperature independent (see Held et al. 2014) 
        summation += x[i]*m(i)*(di*di*di); // Angs³/parti
      } 
      else
      {
        di = sigma(i)*(1.-0.12*exp(-3.*epsilon(i)/T)); // Angs³ EQ. 3
        summation += x[i]*m(i)*(di*di*di); // Angs³/parti
      }
    }  
  }
  else
  {
    for (auto i = 0; i < n_comp; i++) 
    {
      di = sigma(i)*(1.-0.12*exp(-3.*epsilon(i)/T)); // Angs³ EQ. 3
      summation += x[i]*m(i)*(di*di*di); // Angs³/parti
    }
  }
  factor = 6./pi/summation*1.0e30/n_av; // mol/m³, Based on EQ. 9
  rho_range[0] = 1.e-10*factor;   // low boundary for finding densities (in mol/m³), 1e-10 is the reduced low boundary density 
  rho_range[1] = 0.7405*factor; // upper boundary for finding densities (in mol/m³), 0,7405 is the reduced upper boundary density (max packing)

  // Zbrak method for determining the nº of roots of PD (Pressure derivative wrt density) 
  // within the reduced density range 1.e-10 - 0.7405
  auto n_intervals = 15;
  constexpr int max_roots = zbrak_max_pressure_roots - 1;  // maximum number of derivative roots
  int n_rootsPD; // nº of roots of the Pressure derivative wrt density 
  
  // Keep separate fixed-capacity brackets for derivative roots and pressure roots.
  static Vec<double> rhob1PD(max_roots), rhob2PD(max_roots);
  static Vec<double> rhob1(zbrak_max_pressure_roots), rhob2(zbrak_max_pressure_roots);
  std::fill(rhob1PD.begin(),rhob1PD.end(),0.);
  std::fill(rhob2PD.begin(),rhob2PD.end(),0.);

  zbrakPD(thermoProps,rho_range[0],rho_range[1],n_intervals,rhob1PD,rhob2PD,n_rootsPD,T,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

  n_rootsP = 0; // nº of roots of the Pressure , must be initialized as 0
  // Reuse the full bounded storage for the extrema and the two endpoints.
  static Vec<double> rho_extr(max_roots + 2);
  std::fill(rhob1.begin(),rhob1.end(),0.);
  std::fill(rhob2.begin(),rhob2.end(),0.);
  if (n_rootsPD > 0)
  {
    // In this case the pressure curve has some extreme values
    // It can be a gas, liquid or a gas-liquid equilibrium depending on the
    // system pressure and temperature

    std::fill(rho_extr.begin(),rho_extr.end(),0.);
    // Refine pressure extrema using the caller's diagnostics policy.
    for (int i = 0; i < n_rootsPD; i++)
      newton_bissectionD(thermoProps, rho_extr[i], rhob1PD[i], rhob2PD[i], T, x, parameters,
        sigma_function_of_T, SigmaComponents, kij_function_of_T, components, log_density_failures);
      
    
    // Finding rho for which P is infinity (1e9 Pa)
    auto rho_aux = rho_extr[n_rootsPD-1];
    auto incre = rho_aux*0.1;
    pcsaft_T_rho(thermoProps,T,rho_aux,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    auto P_aux = thermoProps.P;
    for(int max_it=0; P_aux<1.0e9 && max_it < 1000; max_it++)
    {
      rho_aux += incre;
      incre *= 1.2; // Geometric growth to avoid millions of iterations
      pcsaft_T_rho(thermoProps,T,rho_aux,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      P_aux = thermoProps.P;
    }
    rho_extr[n_rootsPD+1] = rho_aux-incre; // It is the rho for which P > 1e9 Pa (Pinf)

    // Ordering rho_extr
    for (int i = n_rootsPD; i > 0  ; i--)
    {
      rho_extr[i] = rho_extr[i-1];
    }
    rho_extr[0] = 1.e-40;
  
    // Obtaining rhob1, rhob2, and the number of roots for Pressure
    // Now, the Pressure density roots will be between rhob1[0] and rhob2[0], rhob1[1] and rhob2[1] ... and so on    
    double P1,P2;
    for (int i = 0; i < n_rootsPD + 1; i++)
    {
      pcsaft_T_rho(thermoProps,T,rho_extr[i],x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      P1 = thermoProps.P;
      pcsaft_T_rho(thermoProps,T,rho_extr[i+1],x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      P2 = thermoProps.P;      
      if (((P1 < P) && (P < P2)) || ((P1 > P) && (P > P2)))
      {
        rhob1[n_rootsP] = rho_extr[i];
        rhob2[n_rootsP] = rho_extr[i+1];
        n_rootsP += 1;
      }
    } 

  } else
  {
    // The Pressure density roots will be between rhob1[0] and rhob2[0]. 
    // In this case the pressure curve has no extreme values
    // It is a supercritical fluid
    zbrakP(thermoProps,rho_range[0],rho_range[1],n_intervals,rhob1,rhob2,n_rootsP,P,T,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  }
  
  //assert(("The number of density roots for pressure should be greater than 0 ",
  //   n_rootsP > 0));
  
  if (n_rootsP == 0)
  {
    // Let quiet callers report the missing bracket at the case level.
    if (log_density_failures)
      std::cout << "ERROR: NO DENSITY ROOTS HAVE BEEN DETECTED AT " << T
        << " K, AND " << P << " Pa" << '\n' << std::flush;
    return;  
  }

  auto old_size = rho.size();
  if (n_rootsP != old_size) rho.resize(n_rootsP);
  // Refine pressure roots using the same diagnostics policy.
  for (int i = 0; i < n_rootsP; i++)
    newton_bissection(thermoProps, rho[i], rhob1[i], rhob2[i], P, T, x, parameters,
      sigma_function_of_T, SigmaComponents, kij_function_of_T, components, log_density_failures);
}  

// Reuse the legacy liquid-root selection and stage-06 pressure derivatives to expose drho/dtheta.
auto evaluate_liquid_density_parameter_derivatives_analytic(
  DensityParameterDerivativesResult &out_result, double T, double P,
  const Vec<double> &x, const param &parameters,
  double mixture_molar_mass_kg_per_mol) -> bool
{
  out_result = DensityParameterDerivativesResult{};
  if ((T <= 0.0) || (P <= 0.0) || x.empty() ||
      (mixture_molar_mass_kg_per_mol <= 0.0))
  {
    out_result.status = "invalid_state";
    return false;
  }

  // Preserve the production density route by solving all roots and selecting the largest liquid root.
  auto x_work = x;
  auto parameters_work = parameters;
  pcsaftProp density_props;
  Vec<double> density_roots;
  int n_roots = 0;
  calculating_density_zbrak(density_props, density_roots, n_roots, T, P, x_work,
    parameters_work);
  out_result.n_roots = n_roots;
  out_result.density_roots_mol_m3 = density_roots;
  if ((n_roots <= 0) || density_roots.empty())
  {
    out_result.status = "density_solve_failed";
    return false;
  }

  // Re-evaluate the selected liquid root to obtain the exact production PD used in the implicit derivative.
  const auto rho_liq = density_roots.back();
  auto base_params = parameters;
  auto base_x = x;
  pcsaftProp base_props;
  pcsaft_T_rho(base_props, T, rho_liq, base_x, base_params);
  if (!std::isfinite(base_props.PD) || (std::abs(base_props.PD) <= 1.0e-16))
  {
    out_result.status = "invalid_pressure_density_derivative";
    return false;
  }

  // Pull the stage-06 analytical pressure sensitivities at the same fixed state.
  PressureParameterDerivativesResult pressure_result;
  if (!evaluate_pressure_parameter_derivatives_analytic(pressure_result, T, rho_liq, x,
      parameters) || !pressure_result.valid)
  {
    out_result.status = pressure_result.status.empty() ?
      String("pressure_derivative_unavailable") : pressure_result.status;
    return false;
  }

  // Propagate dP/dtheta to drho/dtheta and then to the final mass density observed by the driver.
  const auto chain_scale = -1.0 / base_props.PD;
  out_result.valid = true;
  out_result.status = "ok";
  out_result.rho_molar_mol_m3 = rho_liq;
  out_result.rho_mass_kg_m3 = mixture_molar_mass_kg_per_mol * rho_liq;
  out_result.dP_drho_pa_m3_per_mol = base_props.PD;
  out_result.drho_molar_dm.resize(pressure_result.dP_dm.size());
  out_result.drho_molar_dsigma.resize(pressure_result.dP_dsigma.size());
  out_result.drho_molar_depsilon.resize(pressure_result.dP_depsilon.size());
  out_result.drho_molar_dkij.resize(pressure_result.dP_dkij.size());
  out_result.drho_mass_dm.resize(pressure_result.dP_dm.size());
  out_result.drho_mass_dsigma.resize(pressure_result.dP_dsigma.size());
  out_result.drho_mass_depsilon.resize(pressure_result.dP_depsilon.size());
  out_result.drho_mass_dkij.resize(pressure_result.dP_dkij.size());
  for (std::size_t i = 0; i < pressure_result.dP_dm.size(); ++i)
  {
    out_result.drho_molar_dm[i] = chain_scale * pressure_result.dP_dm[i];
    out_result.drho_mass_dm[i] = mixture_molar_mass_kg_per_mol *
      out_result.drho_molar_dm[i];
  }
  for (std::size_t i = 0; i < pressure_result.dP_dsigma.size(); ++i)
  {
    out_result.drho_molar_dsigma[i] = chain_scale * pressure_result.dP_dsigma[i];
    out_result.drho_mass_dsigma[i] = mixture_molar_mass_kg_per_mol *
      out_result.drho_molar_dsigma[i];
  }
  for (std::size_t i = 0; i < pressure_result.dP_depsilon.size(); ++i)
  {
    out_result.drho_molar_depsilon[i] = chain_scale * pressure_result.dP_depsilon[i];
    out_result.drho_mass_depsilon[i] = mixture_molar_mass_kg_per_mol *
      out_result.drho_molar_depsilon[i];
  }
  for (std::size_t i = 0; i < pressure_result.dP_dkij.size(); ++i)
  {
    out_result.drho_molar_dkij[i] = chain_scale * pressure_result.dP_dkij[i];
    out_result.drho_mass_dkij[i] = mixture_molar_mass_kg_per_mol *
      out_result.drho_molar_dkij[i];
  }
  return true;
}
