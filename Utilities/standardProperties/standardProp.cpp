#include "standardProp.hpp"

// Calculate standard Gibbs free energy at arbitrary temperature and pressure
auto standard_G_at_T_P(double &G_T_P, const StandardProperties &p,
  double T, double Tr, double Pr, double P, result_T_P &propTP, 
  pcsaftProp &propTrho, param &parameters, int idxComp, 
  enum PcsaftEOSModel pcsaft_type,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{

  auto G_T_Pr = 0.0;
  standard_G_at_T_Pr(G_T_Pr, p, T, Tr, Pr); // G_T_Pr in J/mol
  static Vec<double> integrals(2);
  static unsigned int neval;  
  static int idx_of_SigmaComponents_in_components;

  // lambda function que verifica se components[idxComp] é um componente de SigmaComponents e 
  // retorna o índice de SigmaComponents que corresponde a components[idxComp] 
  auto idx_Comp_in_SigmaComponents = [&]() -> int
  {
    for (auto i = 0; i < SigmaComponents.size(); ++i)
    {
      if (SigmaComponents[i].first == components[idxComp])
      {
        return i;
      }
    }
    return -1; // Not found
  };

  switch (pcsaft_type)
  {
  case PCSAFT:
    static param single_comp_parameters; // Parameters for a single component
    static Vec<String> single_components(1); single_components[0] = components[idxComp];
    static Vec<Pair<String, int>> single_SigmaComponents(1);
    idx_of_SigmaComponents_in_components = idx_Comp_in_SigmaComponents();
    if (idx_of_SigmaComponents_in_components >= 0)
    {
      single_SigmaComponents[0].first = SigmaComponents[idx_of_SigmaComponents_in_components].first;
      single_SigmaComponents[0].second = SigmaComponents[idx_of_SigmaComponents_in_components].second;
    }
    else 
    {
      single_SigmaComponents[0].first = components[idxComp];
      single_SigmaComponents[0].second = 0; // Default value if not in SigmaComponents
    }
    extract_single_component_parameters(parameters, idxComp, single_comp_parameters, pcsaft_type);
    integrals_from_Pr_to_P(p, propTP, propTrho, T, Pr, P, single_comp_parameters,
      neval, integrals,sigma_function_of_T,single_SigmaComponents,kij_function_of_T,single_components);
    break;
  case A_PCSAFT:
    static param single_comp_parameters_apcsaft; // Parameters for a single component in A-PCSAFT
    static Vec<String> single_components_apcsaft(1); 
      single_components_apcsaft[0] = components[idxComp];
    static Vec<Pair<String, int>> single_SigmaComponents_apcsaft(1);
    idx_of_SigmaComponents_in_components = idx_Comp_in_SigmaComponents();
    if (idx_of_SigmaComponents_in_components >= 0)
    {
      single_SigmaComponents_apcsaft[0].first = SigmaComponents[idx_of_SigmaComponents_in_components].first;
      single_SigmaComponents_apcsaft[0].second = SigmaComponents[idx_of_SigmaComponents_in_components].second;
    }
    else 
    {
      single_SigmaComponents_apcsaft[0].first = components[idxComp];
      single_SigmaComponents_apcsaft[0].second = 0; // Default value if not in SigmaComponents
    }
    extract_single_component_parameters(parameters, idxComp, single_comp_parameters_apcsaft, pcsaft_type);
    integrals_from_Pr_to_P(p, propTP, propTrho, T, Pr, P, single_comp_parameters_apcsaft,
      neval, integrals,sigma_function_of_T,single_SigmaComponents_apcsaft,kij_function_of_T,single_components_apcsaft);
    break;
  case E_PCSAFT:
    static param single_comp_parameters_epcsaft; // Parameters for a single component in E-PCSAFT
    static Vec<String> single_components_epcsaft(1);
      single_components_epcsaft[0] = components[idxComp];
    static Vec<Pair<String, int>> single_SigmaComponents_epcsaft(1);
    idx_of_SigmaComponents_in_components = idx_Comp_in_SigmaComponents();
    if (idx_of_SigmaComponents_in_components >= 0)
    {
      single_SigmaComponents_epcsaft[0].first = SigmaComponents[idx_of_SigmaComponents_in_components].first;
      single_SigmaComponents_epcsaft[0].second = SigmaComponents[idx_of_SigmaComponents_in_components].second;
    }
    else 
    {
      single_SigmaComponents_epcsaft[0].first = components[idxComp];
      single_SigmaComponents_epcsaft[0].second = 0; // Default value if not in SigmaComponents
    }
    extract_single_component_parameters(parameters, idxComp, single_comp_parameters_epcsaft, pcsaft_type);
    integrals_from_Pr_to_P(p, propTP, propTrho, T, Pr, P, single_comp_parameters_epcsaft,
      neval, integrals,sigma_function_of_T,single_SigmaComponents_epcsaft,kij_function_of_T,single_components_epcsaft);
    break;
  
  default:
    break;
  }

  // Add pressure contribution from PC-SAFT integral
  G_T_P = G_T_Pr + integrals[0]; // in J/mol
  G_T_P /= (R*T); // Convert to dimensionless form
}


auto standard_G_at_T_Pr(double &G_T_Pr, const StandardProperties& p, double T, double Tr, 
  double Pr) -> void
{
    static double theta = 200.;//293.15; // 20ºC

    // safeguards
    assert(T > 0.0 && "Temperature must be positive");
    assert(T != theta && Tr != theta && "T or Tr equals θ (division by zero).");

    // Term‑by‑term evaluation
    auto term1 = p.G_r * (T / Tr);
    auto term2 = p.H_r * (1.0 - Tr / T);
    auto term3 = -p.a * T * ( std::log(T / Tr) + Tr / T - 1.0 );
    auto term4 = -0.5 * p.b * (T - Tr) * (T - Tr);

    auto ln_ratio_T_theta = std::log( (T - theta) / (Tr - theta) );
    auto term5 = -p.c * T / theta * ( ((T - theta) / T) * ln_ratio_T_theta - std::log(T / Tr) );

    G_T_Pr = term1 + term2 + term3 + term4 + term5; // J/mol
}

// Function that returns the molar volume for specified T and P
auto V_func_of_P(const StandardProperties &sp, result_T_P &prop, double T, double P, 
  param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> double
{

  if (testing_integrals) return 0.0; // Return 0.0 if testing_integrals is true to avoid unnecessary calculations

  static Vec<double> x(1, 1.0); // pure component

  pcsaft_T_P(prop, T, P, x, parameters, 
    sigma_function_of_T, SigmaComponents, kij_function_of_T, components);

  // If the density is empty, return 0.0 to avoid division by zero
  if (prop.rho.empty()) 
  {
    std::cerr << "Error in function V_func_of_P() at T = " << T << " and P = " << P << "\nDensity is empty in function pcsaft_T_P()\nReturned molar volume = 0.0" << std::endl;
    return 0.0;
  }

  // Choose density based on desired phase from standard properties
  auto idx = 0; // Default index for vapor phase
  if (sp.phase == "l" && !prop.rho.empty()) 
  {
    idx = prop.rho.size() - 1; // liquid density is usually the highest root
  }

  // Return the molar volume from selected density
  return 1.0 / prop.rho[idx];
}

// Function that returns V°ᵢ and [V°ᵢ - T(∂V°ᵢ/∂T)ₚ]
auto V_minus_T_dVdT_at_P(const StandardProperties &sp, result_T_P &propTP, pcsaftProp &propTrho, 
  double T, double P, param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> Vec<double>
{
  if (testing_integrals) {
    return {1.0 / P, log(P)}; // Return 1/P and log(P) for testing purposes
  }

  // Calculate V°ᵢ
  auto V = V_func_of_P(sp, propTP, T, P, parameters,
    sigma_function_of_T, SigmaComponents, kij_function_of_T, components);

  static Vec<double> x(1, 1.0); // pure component

  auto calc_rho = 1./V; // Calculate density from molar volume

  // Get derivative (∂ρ/∂T)ₚ from pcsaft_T_rho
  pcsaft_T_rho(propTrho, T, calc_rho, x, parameters,
    sigma_function_of_T, SigmaComponents, kij_function_of_T, components);

  // Calculate (∂V/∂T)ₚ = -(1/ρ²)(∂ρ/∂T)ₚ
  auto dVdT = (1.0 / (calc_rho * calc_rho)) * propTrho.PT / propTrho.PD;

  // Return V°ᵢ and [V°ᵢ - T(∂V°ᵢ/∂T)ₚ]'
  return {V,V - T * dVdT};

}

// Function that calculates ∫[V°ᵢ - T(∂V°ᵢ/∂T)ₚ]dP and ∫V°ᵢ(T,P)dP
auto integrals_from_Pr_to_P(const StandardProperties &sp, result_T_P &propTP, pcsaftProp &propTrho, const double T,
  const double Pr, const double P, param &parameters,
  unsigned int &neval, Vec<double> &integrals,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  static std::chrono::_V2::system_clock::time_point start,end;

  // Check if vector integrals has the correct size
  if (integrals.size() != 2) {
    std::cerr << "Error: integrals vector must have size 2." << std::endl;
    return;
  }
  // Reset the evaluation counter
  neval = 0;

  // Structure to hold parameters needed by the integrand using references
  struct IntegrandParams {
    const StandardProperties &sp;
    result_T_P &propTP;
    pcsaftProp &propTrho;
    const double T;
    param &parameters;
    pcsaft_par_as_func_of_T sigma_function_of_T;
    const Vec<Pair<String, int>> &SigmaComponents;
    kij_as_func_of_T kij_function_of_T;
    const Vec<String> &components;
    unsigned int &neval; // Reference to the evaluation counter
  };

  // Create params instance
  static IntegrandParams* current_params = nullptr;
  IntegrandParams params{sp, propTP, propTrho, T, parameters,
    sigma_function_of_T, SigmaComponents, kij_function_of_T, components, neval};
  current_params = &params;

  // Integration function
  static auto integrand_func = [](double pressure, double* y) -> int {
    auto result = V_minus_T_dVdT_at_P(current_params->sp,
      current_params->propTP, current_params->propTrho,
      current_params->T, pressure, current_params->parameters,
      current_params->sigma_function_of_T, current_params->SigmaComponents,
      current_params->kij_function_of_T, current_params->components);

    current_params->neval++;  // Increment the evaluation counter
    y[0] = result[0];  // V°ᵢ
    y[1] = result[1];  // V°ᵢ - T(∂V°ᵢ/∂T)ₚ
    return 0;
  };

  // Parameters for automatic_quadrature
  constexpr int n_funcs = 2;      // number of functions to integrate
  constexpr int n_points = 7;     // number of enterlaced quadratures
  static Vec<double> f_values(n_funcs);  // function values
  static Vec<double> work(n_funcs * n_points); // work array
  static double prec = 1.e-8;             // precision reduced for better stability
  const int nsubdiv = 20;         // increased number of subdivisions

  static Vec<double> a(1);  // lower bound
  a[0] = Pr; // ensure lower bound is set to Pr
  static Vec<double> b(1);   // upper bound
  b[0] = P;
  static Vec<double> precs(1); // precision array
  precs[0] = prec;
  static Vec<int> done(1);   // completion status
  static Vec<double> Idone(n_funcs); // integrated values for done intervals
  double precIg;      // overall precision achieved

  if (testing_integrals) start = std::chrono::high_resolution_clock::now();

  int status = automatic_quadrature(n_funcs, integrand_func, 1, a.data(), b.data(),
    &prec, f_values.data(), nullptr, &precIg,
    Idone.data(), done.data(), nsubdiv, n_points);

  if (testing_integrals) {
    end = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start);
    std::cout << "Time taken for integration: " << duration.count() << " microseconds" << std::endl;
  }

  if (status != 0) {
    std::cerr << "Warning: automatic_quadrature returned status " << status << std::endl;
  }

  current_params = nullptr;  // Clear the pointer after use
  
  // Store the results in the integrals vector
  integrals[0] = Idone[0]; // ∫V°ᵢ(T,P)dP
  integrals[1] = Idone[1]; // ∫[V°ᵢ - T(∂V°ᵢ/∂T)ₚ]dP

}

// Function that calculates ∫[V°ᵢ - T(∂V°ᵢ/∂T)ₚ]dP and ∫V°ᵢ(T,P)dP using Simpson's rule
auto integrals_from_Pr_to_P_simpson(const StandardProperties &sp, result_T_P &propTP, pcsaftProp &propTrho,
  const double T, const double Pr, const double P,
  param &parameters, unsigned int &neval, Vec<double> &integrals,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  // Check if vector integrals has the correct size
  if (integrals.size() != 2) {
    std::cerr << "Error: integrals vector must have size 2." << std::endl;
    return;
  }

  // Reset evaluation counter
  neval = 0;

  // Number of intervals (must be even)
  const int n = 1000; // Can be adjusted for accuracy/performance trade-off
  const double h = (P - Pr) / n;  // Step size
  
  // Vectors to store function values
  Vec<double> f0(2, 0.0); // Values at x0 (Pr)
  Vec<double> f1(2, 0.0); // Values at middle points
  Vec<double> f2(2, 0.0); // Values at end point (P)
  
  // Get initial values (at Pr)
  f0 = V_minus_T_dVdT_at_P(sp, propTP, propTrho, T, Pr,
    const_cast<param&>(parameters),
    sigma_function_of_T, SigmaComponents, kij_function_of_T, components);
  neval++;

  // Initialize sums
  Vec<double> sum_odd(2, 0.0);   // Sum of odd terms
  Vec<double> sum_even(2, 0.0);  // Sum of even terms

  // Calculate sums
  for (int i = 1; i < n; i++) {
    double p = Pr + i * h;
    f1 = V_minus_T_dVdT_at_P(sp, propTP, propTrho, T, p,
      const_cast<param&>(parameters),
      sigma_function_of_T, SigmaComponents, kij_function_of_T, components);
    neval++;

    if (i % 2 == 0) {
      sum_even[0] += f1[0];
      sum_even[1] += f1[1];
    } else {
      sum_odd[0] += f1[0];
      sum_odd[1] += f1[1];
    }
  }

  // Get final values (at P)
  f2 = V_minus_T_dVdT_at_P(sp, propTP, propTrho, T, P,
    const_cast<param&>(parameters),
    sigma_function_of_T, SigmaComponents, kij_function_of_T, components);
  neval++;

  // Apply Simpson's rule: h/3 * [f(x₀) + 4∑f(x_{2i-1}) + 2∑f(x_{2i}) + f(xₙ)]
  integrals[0] = (h/3.0) * (f0[0] + 4.0*sum_odd[0] + 2.0*sum_even[0] + f2[0]);
  integrals[1] = (h/3.0) * (f0[1] + 4.0*sum_odd[1] + 2.0*sum_even[1] + f2[1]);
}

auto extract_single_component_parameters(const param &full_parameters, 
    int component_index, param &single_comp_parameters, enum PcsaftEOSModel pcsaft_type) -> void 
{

  switch (pcsaft_type)
  {
  case PCSAFT:
    single_comp_parameters.set_elements_size(1);
    single_comp_parameters.m[0] = full_parameters.m[component_index];
    single_comp_parameters.sigma[0] = full_parameters.sigma[component_index];
    single_comp_parameters.epsilon[0] = full_parameters.epsilon[component_index];
    break;
  case A_PCSAFT:
    single_comp_parameters.set_elements_size_assoc(1);
    single_comp_parameters.m[0] = full_parameters.m[component_index];
    single_comp_parameters.sigma[0] = full_parameters.sigma[component_index];
    single_comp_parameters.epsilon[0] = full_parameters.epsilon[component_index];
    single_comp_parameters.eassoc[0] = full_parameters.eassoc[component_index];
    single_comp_parameters.kappa[0] = full_parameters.kappa[component_index];
    single_comp_parameters.n_donor_sites[0] = full_parameters.n_donor_sites[component_index];
    single_comp_parameters.n_accep_sites[0] = full_parameters.n_accep_sites[component_index];
    break;
  case E_PCSAFT:
    single_comp_parameters.set_elements_size_ion(1);
    single_comp_parameters.m[0] = full_parameters.m[component_index];
    single_comp_parameters.sigma[0] = full_parameters.sigma[component_index];
    single_comp_parameters.epsilon[0] = full_parameters.epsilon[component_index];
    single_comp_parameters.eassoc[0] = full_parameters.eassoc[component_index];
    single_comp_parameters.kappa[0] = full_parameters.kappa[component_index];
    single_comp_parameters.n_donor_sites[0] = full_parameters.n_donor_sites[component_index];
    single_comp_parameters.n_accep_sites[0] = full_parameters.n_accep_sites[component_index];
    single_comp_parameters.charge[0] = full_parameters.charge[component_index];
    single_comp_parameters.dielec_const[0] = full_parameters.dielec_const[component_index];
    break;

  default:
    break;
  }

  // Set kij for single component
  single_comp_parameters.kij[0] = 0.0; // No binary interaction for single component

}