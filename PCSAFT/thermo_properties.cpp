#include "thermo_properties.hpp"
// The pressure-based property implementation evaluates the EOS at each root.
#include "pcsaft_association.hpp"

auto pcsaft_T_P(result_T_P &res, double T, double P, Vec<double> &x,
    param &parameters, 
    pcsaft_par_as_func_of_T sigma_function_of_T,
    const Vec<Pair<String, int>> &SigmaComponents,
    kij_as_func_of_T kij_function_of_T,
    const Vec<String> &components, bool log_density_failures) -> void
{
  // Input
  //     T: Temperature (K)
  //     P: Pressure (Pa)
  //     x: mole fractions of species (vector(n_comp))
  //     parameters: struct containing parameters of PC-SAFT
  //
  //
  // Output
  //     rho: liquid and/or gas densities (mol/m³) (vector(n_phases))
  //     ln(phi) : ln of fugacity coefficient of species (vector(n_phases*n_comp))
  //     mi: Chemical Potential of species (vector(n_phases*n_comp))
  // --------------------------------------------------------------------------------

  // General Settings
  static pcsaftProp thermoProps;
  auto n_comp = x.size();
  if (n_comp == 0) { res.rho.clear(); return; }

  // Calculating density
  static int n_rootsP;
  // calculating_density_topliss(res.rho,n_rootsP,T,P,x,parameters);
  calculating_density_zbrak(thermoProps, res.rho, n_rootsP, T, P, x, parameters,
    sigma_function_of_T, SigmaComponents, kij_function_of_T, components, log_density_failures);
  if (n_rootsP == 0) 
  {
    res.rho.clear();
    return;
  }

  // Calculating Thermodynamic properties
  res.mu.resize(n_comp * n_rootsP);
  res.ln_fugacity_coefficients.resize(n_comp * n_rootsP);
  res.Ares.resize(n_rootsP);
  res.Gres.resize(n_rootsP);
  auto idx = 0;
  for (auto i = 0; i < n_rootsP; i++)
  {
    pcsaft_T_rho(thermoProps, T, res.rho[i], x, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    res.Ares[i] = thermoProps.Ares;
    res.Gres[i] = thermoProps.Gres;
    for (auto j = 0; j < n_comp; j++)
    {
      res.ln_fugacity_coefficients[idx] = thermoProps.ln_fugacity_coefficients[j];
      res.mu[idx] = thermoProps.mu[j];
      idx++;
    }
  }
}
