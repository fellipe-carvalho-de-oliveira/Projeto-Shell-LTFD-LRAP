#include "../../../../../PCSAFT/PCSAFT.hpp"
#include "../../../../../databases/pcsaft/reading.hpp"
#include "../../../../../Utilities/equilibrium/equilibrium.hpp"

void sigma_function_of_T(int ncomp_changing_sigma, double T, 
  const Vec<Pair<String,int>> &components, Vec<double> &sigma0, Vec<double> &sigma, 
  Vec<double> &sigmaT, Vec<double> &sigmaTT);

void kij_function_of_T(double T,const  Vec<String> &components, Vec<double> &kij, 
  Vec<double> &kijT, Vec<double> &kijTT, int n);

int main() {
  auto penalizeObjFunc = false;

  Vec<double> molFracCo2;

  // Caminho para o banco de dados PC-SAFT
  auto databasePath = "../../../../../databases/pcsaft/pabsch_et_al.yml";

  // Caminho para o banco de dados de propriedades padrão
  auto standardPropsPath = "../../../../../databases/pcsaft/standardProps.yaml";

  Vec<double> EsteqCoeff_ions; // no electrolytes, dummy parameter

  // System setup for liquid phase
  Vec<String> species_names_Liq_with_phase{"Water2B(l)", "CO2_induced(l)"}; //to get standard properties at Tr Pr
  Vec<String> species_names_Liq{"Water2B", "CO2_induced"}; //to get pcsaft parameters
  auto waterIdx = 0; // Index of water in the components list
  auto xco20 = 0.02; auto xh2o0 = 1.0 - xco20; // initial composition
  int ncomp_Liq = species_names_Liq.size();
  Vec<double> n_liq{xh2o0, xco20}; // initial moles of each component in liquid phase
  //n_liq.resize(ncomp_Liq, 1.0);
  Vec<String> changingSigma_Liq {"Water2B"};
  auto ncompChangindSigma_Liq = changingSigma_Liq.size();
  Vec<Pair<String,int>> SigmaComponents_Liq(ncompChangindSigma_Liq);
  getSigmaComponentsPair(ncomp_Liq, ncompChangindSigma_Liq, species_names_Liq,
      changingSigma_Liq, SigmaComponents_Liq);

  // Parameters setup
  param parameters_Liq;
  parameters_Liq.set_elements_size_assoc(ncomp_Liq);
  Vec<String> pcsaft_type_Liq(ncomp_Liq);
  Map<String,PcsaftEOSModel> types_Liq{{"PCSAFT", PCSAFT},{"A_PCSAFT", A_PCSAFT},{"E_PCSAFT", E_PCSAFT}};
  read_pcsaft_database(ncomp_Liq, species_names_Liq, databasePath, types_Liq, pcsaft_type_Liq, parameters_Liq);

  // System setup for gas phase
  Vec<String> species_names_Vap_with_phase{"Water2B(g)", "CO2_induced(g)"}; //to get standard properties at Tr Pr
  Vec<String> species_names_Vap{"Water2B", "CO2_induced"}; //to get pcsaft parameters
  auto yco20 = 0.98; auto yh2o0 = 1.0 - yco20; // initial composition
  int ncomp_Vap = species_names_Vap.size();
  Vec<double> n_vap{yh2o0, yco20}; // initial moles of each component in vapor phase
  //n_vap.resize(ncomp_Vap, 1.0); 
  Vec<String> changingSigma_Vap {"Water2B"};
  auto ncompChangindSigma_Vap = changingSigma_Vap.size();
  Vec<Pair<String,int>> SigmaComponents_Vap(ncompChangindSigma_Vap);
  getSigmaComponentsPair(ncomp_Vap, ncompChangindSigma_Vap, species_names_Vap,
      changingSigma_Vap, SigmaComponents_Vap);

  // Parameters setup
  param parameters_Vap;
  parameters_Vap.set_elements_size_assoc(ncomp_Vap);
  Vec<String> pcsaft_type_Vap(ncomp_Vap);
  Map<String,PcsaftEOSModel> types_Vap{{"PCSAFT", PCSAFT},{"A_PCSAFT", A_PCSAFT},{"E_PCSAFT", E_PCSAFT}};
  read_pcsaft_database(ncomp_Vap, species_names_Vap, databasePath, types_Vap, pcsaft_type_Vap, parameters_Vap);

  // O número de componentes em ambas fases deve ser igual
  assert(ncomp_Liq == ncomp_Vap && "Number of components in liquid and vapor phases must be equal.");
  auto nc = ncomp_Liq; // número total de componentes em qualquer fase
  auto nphases = 2; // número de fases (líquida e vapor)

  // Vetores para armazenar propriedades padrao
  Vec<StandardProperties> liquid_props;
  Vec<StandardProperties> vapor_props;

  // Carregando propriedades para cada conjunto de componentes
  read_standard_properties(standardPropsPath, species_names_Liq_with_phase, liquid_props);
  read_standard_properties(standardPropsPath, species_names_Vap_with_phase, vapor_props);

  // Condições para cálculo
  std::vector<double> T{328.15,328.15,328.15,328.15,328.15,328.15,328.15,323.15,323.15,323.15,323.15,323.15,323.15,374.41,374.18,374.91,374.15,374.99};
  std::vector<double> P{4370000,6110000,8480000,9990000,12200000,13190000,15230000,4110000,6120000,8100000,10100000,12040000,15990000,7210000,14440000,18860000,22340000,27260000};
  Vec<double> molality(18,0.0);
  auto npoints = T.size(); 

  std::cout << std::fixed << std::setprecision(16);

  auto nvar = 2*nc; // número total de variáveis independentes (moles de cada componente em ambas fases)
  Vec<double> n_feed(nvar);
  // Inicializando os vetores de moles
  for (auto i = 0; i < nc; i++) n_feed[i] = n_liq[i]; // moles de cada componente na fase líquida
  for (auto i = 0; i < nc; i++) n_feed[i + nc] = n_vap[i]; // moles de cada componente na fase vapor
  auto total_moles = std::accumulate(n_feed.begin(), n_feed.end(), 0.0); // total moles in system
  Vec<double> charges(nc,0.0); // charge[i] is the charge of the i-th component in both phases, 0.0 for non-ionic components
  auto has_electrolytes = false;

  // creating output file
  std::ofstream outputFile("output.txt");
  if (!outputFile)
  {
    std::cerr << "Error creating output file." << std::endl;
    return 1;
  }

  // printing values of liquid and vapor molar fractions in the same line
  outputFile << std::setprecision(16) << std::scientific 
    << "nEvalObjFunc\tT(K)\t\t\t\t\tP(Pa)\t\t\t\t\txLiqH2O\t\t\t\t\txLiqCO2\t\t\t\t\txVapH2O\t\t\t\t\txVapCO2\t\t\t\t\tG_min\n";

  //npoints = 1;
  for (auto k = 0; k < npoints; k++)
  {  
    // Configurar o otimizador NLOPT LD_SLSQP

    // local com derivada
    nlopt::opt optl(nlopt::LD_SLSQP, nvar); // n_liq e n_vap

    // local sem derivada
    //nlopt::opt optl(nlopt::LN_COBYLA, nvar); // n_liq e n_vap

    // global com derivada
    /*nlopt::opt opt(nlopt::GD_MLSL, nvar); // não aceita restrições de igualdade
    penalizeObjFunc = true;
    nlopt::opt local(nlopt::LD_SLSQP, nvar);
    opt.set_local_optimizer(local);  */
    //nlopt::opt opt(nlopt::LD_AUGLAG_EQ, nvar);  // aceita restrições de igualdade
    //nlopt::opt local(nlopt::GD_STOGO, nvar); // não aceita restrições de igualdade
    //opt.set_local_optimizer(local);
    //penalizeObjFunc = false;

    // global sem derivada (penalidade para restrição de igualdade, não posso usar com restrição de igualdade)
    //nlopt::opt optl(nlopt::GN_DIRECT_L, nvar); // n_liq e n_vap
    //penalizeObjFunc = true;
    //nlopt::opt local(nlopt::LD_SLSQP, nvar);
    //optl.set_local_optimizer(local);


    // global sem derivada (único global com restrição de igualdade)
    /*nlopt::opt optg(nlopt::GN_ISRES, nvar); // n_liq e n_vap
    optg.set_population(100000*nvar);          // maior população
    optg.set_param("pf", 0.5);             // ranking p_f
    optg.set_param("sigma0", 0.3); */        // mutações moderadas */
    //nlopt::opt local(nlopt::LD_SLSQP, nvar);
    //opt.set_local_optimizer(local);  

    // para lagrangeano aumentado
    //nlopt::opt opt(nlopt::AUGLAG, nvar); // n_liq e n_vap
    //nlopt::opt optLocal(nlopt::LD_SLSQP, nvar); // n_liq e n_vap
    //opt.set_local_optimizer(optLocal);

    // Configurar tolerâncias
    //optl.set_xtol_rel(1.e-8); // Tolerância relativa para a solução
    //optg.set_xtol_rel(1.e-3); // Tolerância relativa para a solução
    optl.set_ftol_abs(1.e-20); // Tolerância absoluta para a função objetivo
    //opt.set_ftol_rel(1.e-5); // Tolerância absoluta para a função objetivo
    optl.set_xtol_abs(1.e-20); // Tolerância absoluta para as variáveis
    //opt.set_maxtime(60.0); // Tempo máximo de execução em segundos
    optl.set_maxeval(10000);
    //optg.set_maxeval(1000);
  
    // Dados para a otimização
    auto chemical_reaction = false; // Não há reação química neste caso
    auto debug_nlopt = true; // Flag to enable/disable NLOPT debugging
    // Zero-initialized: the report below may run before the optimizer assigns them.
    double bestFobj = 0.0;
    int bestIter = 0; // Iteração com melhor função objetivo
    auto temp = T[k];
    auto press = P[k];

    // calculation os standard properties at T, P
    Vec<double> G_std_Liq(nc, 0.0);
    Vec<double> G_std_Vap(nc, 0.0);

    result_T_P propTP;
    pcsaftProp propTrho;
    auto Tr = 298.15; // K, Temperatura de referência para propriedades padrão
    auto Pr = 1.e5; // Pa, Pressão de referência para propriedades padrão = 1 bar

    if (chemical_reaction)
    {
      for (auto i = 0; i < nc; i++)
      {
        // Calcula propriedades padrão para a fase líquida
        standard_G_at_T_P(G_std_Liq[i], liquid_props[i], temp, Tr, Pr, press, 
          propTP, propTrho, parameters_Liq, i, types_Liq[pcsaft_type_Liq[i]],
          sigma_function_of_T, SigmaComponents_Liq,
          kij_function_of_T, species_names_Liq);
        
        // Calcula propriedades padrão para a fase vapor
        standard_G_at_T_P(G_std_Vap[i], vapor_props[i], temp, Tr, Pr, press, 
          propTP, propTrho, parameters_Vap, i, types_Vap[pcsaft_type_Vap[i]],
          sigma_function_of_T, SigmaComponents_Vap,
          kij_function_of_T, species_names_Vap);
      }
    }
    
    /*MinimizationData min_datal{penalizeObjFunc,debug_nlopt,bestFobj,bestIter,temp,press,Pr,n_feed,
      total_moles,parameters_Liq, parameters_Vap,charges,G_std_Liq,G_std_Vap,
      SigmaComponents_Liq,SigmaComponents_Vap,species_names_Liq,species_names_Vap,
      sigma_function_of_T,kij_function_of_T,has_electrolytes};*/

    MinimizationData min_datal{penalizeObjFunc,debug_nlopt,bestFobj,bestIter,temp,press,Pr,molality[k],
      EsteqCoeff_ions,waterIdx,n_feed,ncomp_Liq,ncomp_Vap,
      parameters_Liq, parameters_Vap,G_std_Liq,G_std_Vap,
      SigmaComponents_Liq,SigmaComponents_Vap,species_names_Liq,species_names_Vap,
      sigma_function_of_T,kij_function_of_T,has_electrolytes};      

    /*  // Dados para a otimização global
    MinimizationData min_datag{penalizeObjFunc,debug_nlopt,bestFobj,bestIter,temp,press,Pr,n_feed,
      total_moles,parameters_Liq, parameters_Vap,liquid_props,vapor_props,charges,
      SigmaComponents_Liq,SigmaComponents_Vap,species_names_Liq,species_names_Vap,
      sigma_function_of_T,kij_function_of_T,has_electrolytes,A_PCSAFT,A_PCSAFT};*/

    // Definir limites inferiores (não-negatividade)
    Vec<double> lb(nvar, 1.e-8); // Evitar zero para evitar problemas numéricos
    optl.set_lower_bounds(lb);
    //optg.set_lower_bounds(lb);
    // Definir limites superiores (nº total de moles)
    Vec<double> ub(nvar, total_moles);
    optl.set_upper_bounds(ub);
    //optg.set_upper_bounds(ub);

    // Adicionar restrições de igualdade se penalização não for usada
    if (!penalizeObjFunc)
    {
      auto n_constraints = nc + (has_electrolytes ? 1 : 0);
      Vec<double> constraint_tolerances(n_constraints, 1.e-12);
      optl.add_equality_mconstraint(equality_constraints, &min_datal, constraint_tolerances);
    }

    // Definir a função objetivo
    optl.set_min_objective(gibbs_objective, &min_datal);
    //optg.set_min_objective(gibbs_objective, &min_datag);

    // Minimizar
    double min_G, beta;
    auto n = n_feed;
    Vec<double> x_liq(nc), x_vap(nc);
    try 
    {

      auto start = std::clock();
      //nlopt::result resultg = optg.optimize(n, min_g);
      nlopt::result resultl = optl.optimize(n, min_G);
      auto duration = (std::clock() - start) / (double) CLOCKS_PER_SEC;
      std::cout << "-------------------- " <<  optl.get_algorithm_name() << " --------------------" << std::scientific << std::endl;
      //std::cout << "-------------------- " <<  optg.get_algorithm_name() << " --------------------" << std::scientific << std::endl;
      std::cout << "Set tolerances:" << std::scientific << std::endl;
      std::cout << "Relative tolerance (xtol_rel): " << optl.get_xtol_rel() << std::endl;
      std::cout << "Max evaluations: " << optl.get_maxeval() << std::endl;    
      std::cout << "\nOptimization at T = " << std::fixed << temp << " K and P = " << press/1e5 << " bar\n";
      std::cout << "Number of evaluations: " << optl.get_numevals() << std::endl;
      std::cout << "Optimization time: " << duration << " seconds" << std::endl;
      std::cout << "Last objective function value: " << min_G << std::endl;   

      // Construir resultado
      auto n_liq_total = 0.0, n_vap_total = 0.0;
      
      for(auto i = 0; i < nc; i++) 
      {
        n_liq_total += n[i];
        n_vap_total += n[i + nc];
      }

      beta = n_vap_total / (n_liq_total + n_vap_total); // fração molar do vapor
      
      // Cálculo das frações molares dos componentes em cada fase após minimização
      for(auto i = 0; i < nc; i++) x_liq[i] = n[i]/n_liq_total;
      for(auto i = 0; i < nc; i++) x_vap[i] = n[i + nc]/n_vap_total;
      molFracCo2.push_back(x_liq[1]);
    }
    catch(std::exception &e) 
    {
      std::cout << "NLOPT failed: " << e.what() << std::endl;
      throw;
      //std::cout << "Return code: " << opt.last_optimize_result() << std::endl;
      //std::cout << "Error message: " << opt.get_errmsg() << std::endl;
      //return 1;    
    }

    std::cout << "\nComponent\t\tLiquid(x)\tVapor(y)\n";
    std::cout << "----------------------------------------\n";

    for(auto i = 0; i < nc; i++) 
    {
      std::cout << std::left << std::setw(20) << species_names_Liq[i] 
        << "\t" << std::fixed 
        << x_liq[i] << "\t" << x_vap[i] << "\n";
    }
    
    std::cout << "----------------------------------------\n";
    std::cout << "Vapor fraction (beta) = " << beta << "\n\n";

    // best results
    std::cout << "\nBest objective function value: " << min_datal.bestFobj << std::endl;
    std::cout << "Best iteration: " << min_datal.bestIter << std::endl;


    // printing nEvalObjFunc, T(K), P(Pa), xLiqH2O, xLiqCO2, xVapH2O, xVapCO2, G_min in output file
    outputFile << optl.get_numevals() << "\t\t\t\t" << temp << "\t" << press << "\t"
      << x_liq[0] << "\t" << x_liq[1] << "\t" << x_vap[0] << "\t" << x_vap[1] << "\t"
      << min_G << "\n";
  }

  return 0;
}

void sigma_function_of_T(int ncomp_changing_sigma, double T,
  const Vec<Pair<String,int>> &components, Vec<double> &sigma0, Vec<double> &sigma,
  Vec<double> &sigmaT, Vec<double> &sigmaTT)
{
  static int index;
  static const double a1 = 10.11,a2 = -0.01775,b1 = -1.417,b2 = -0.01146; // parameters for water2B
  for (auto i = 0; i < ncomp_changing_sigma; i++)
  {
    index = components[i].second;
    if (components[i].first == "Water2B")
    {
      sigma[index] = sigma0[index] + a1 * std::exp(a2 * T) + b1 * std::exp(b2 * T);
      sigmaT[index] = a1 * a2 * std::exp(a2 * T) + b1 * b2 * std::exp(b2 * T);
      sigmaTT[index] = a1 * a2 * a2 * std::exp(a2 * T) + b1 * b2 * b2 * std::exp(b2 * T);        
    }  
    else
    {
      sigma[index] = sigma0[index];
      sigmaT[index] = 0.0;
      sigmaTT[index] = 0.0;
    }
  }
}

void kij_function_of_T(double T,const  Vec<String> &components, Vec<double> &kij, 
  Vec<double> &kijT, Vec<double> &kijTT, int n)
{
  static double a, b, Tstar = 298.15; // Modeling the CO2 Solubility in Aqueous Electrolyte Solutions Using ePC-SAFT (2020) Daniel Pabsch, Christoph Held,* and Gabriele Sadowski
  
  if (components.size() == 1) return; // No binary interaction parameters for single component systems

  for (auto i = 0; i < n; i++)
  {
    for (auto j = i+1; j < n; j++)
    {
      if (((components[i] == "Water2B") && (components[j] == "CO2_induced")) 
        || ((components[i] == "CO2_induced") && (components[j] == "Water2B"))) 
      {
        a = 0.0122;
        b = 0.0003016;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      } 
      else std::cout << "No binary interaction parameters could be calculated between the components: " 
        << components[i] << " - " << components[j] << std::endl;

    }
  }

}
