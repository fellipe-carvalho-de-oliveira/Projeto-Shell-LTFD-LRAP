#include "../../../../../PCSAFT/PCSAFT.hpp"
#include "../../../../../databases/pcsaft/reading.hpp"
#include "../../../../../Utilities/equilibrium/equilibrium.hpp"

void sigma_function_of_T(int ncomp_changing_sigma, double T, 
  const Vec<Pair<String,int>> &components, Vec<double> &sigma0, Vec<double> &sigma, 
  Vec<double> &sigmaT, Vec<double> &sigmaTT);

void kij_function_of_T(double T,const Vec<String> &components, Vec<double> &kij, 
  Vec<double> &kijT, Vec<double> &kijTT, int n);

  
int main ()
{
  auto databasePath = "../../../../../databases/pcsaft/pabsch_et_al.yml";
  auto components_Liq = "Water2B CO2_induced Cl- K+";
  auto components_Vap = "Water2B CO2_induced";
  Vec<int> liq_indx{1,0,3,2}; 
  Vec<double> ElecEstechiCoeff{1.,1.}; 
  Vec<int> vap_indx{1,0};  
  Vec<String> changingSigma_Liq {"Water2B"};
  Vec<String> changingSigma_Vap {"Water2B"};
  auto idxCO2 = 1; // should be the same in both phases
  auto idxH20 = 0; // should be the same in both phases 
  Vec<double> T{373.00,323.00,423.00,323.00,373.00,423.00,373.05,373.05,373.05,313.15,298.15,298.15,298.15,298.15,323.15,348.15,323.15,348.15,323.15,348.15,323.15,348.15,318.15,333.10,333.10,333.10,333.10,333.10,353.10,353.10,353.10,353.10,373.10,373.10,373.10,373.10,373.10};
  Vec<double> P{15000000.0,15000000.0,15000000.0,15000000.0,15000000.0,15000000.0,9031000.0,6653000.0,8500000.0,101315.0,101315.0,101315.0,101315.0,101315.0,101315.0,101315.0,101315.0,101315.0,101315.0,101315.0,101315.0,101315.0,15000000.0,3482000.0,4927000.0,6292000.0,7337000.0,9137000.0,3896000.0,5405000.0,6833000.0,8909000.0,4508000.0,6653000.0,6755000.0,8156000.0,9031000.0};
  Vec<double> molality{4.000,4.000,4.000,2.500,2.500,2.500,3.998,3.998,2.500,1.000,0.100,1.000,2.000,4.000,0.500,0.500,1.000,1.000,2.500,2.500,4.000,4.000,1.500,4.000,4.000,4.000,4.000,4.000,4.000,4.000,4.000,4.000,4.000,4.000,4.000,4.000,4.000};
  auto ndataPoints = T.size(); 

  // Creating output data file  
  String outputFileName = "output.dat";
  std::ofstream output_file (outputFileName);
  output_file << std::scientific << std::setprecision(16);
  if (!output_file.is_open()) {
    std::cout << "Error opening output file: `" << outputFileName << "`." << std::endl; 
    return 0;
  }      
  // End Creating output data file 

  Map<String,PcsaftEOSModel> types{{"PCSAFT", PCSAFT},{"A_PCSAFT", A_PCSAFT},{"E_PCSAFT", E_PCSAFT}};

  // System Specifications for liquid phase 
  auto species_names_Liq = split_string(components_Liq);
  auto ncomp_Liq = species_names_Liq.size();
  auto ncompChangindSigma_Liq = changingSigma_Liq.size();
  Vec<Pair<String,int>> SigmaComponents_Liq(ncompChangindSigma_Liq);
  getSigmaComponentsPair(ncomp_Liq,ncompChangindSigma_Liq,species_names_Liq,
    changingSigma_Liq,SigmaComponents_Liq);
  param parameters_Liq;
  parameters_Liq.set_elements_size_ion(ncomp_Liq);
  Vec<String> pcsaft_type_Liq(ncomp_Liq);
  read_pcsaft_database(ncomp_Liq,species_names_Liq,databasePath,types,pcsaft_type_Liq,parameters_Liq);

  // System Specifications for vapor phase 
  auto species_names_Vap = split_string(components_Vap);
  auto ncomp_Vap = species_names_Vap.size();
  auto ncompChangindSigma_Vap = changingSigma_Vap.size();
  Vec<Pair<String,int>> SigmaComponents_Vap(ncompChangindSigma_Vap);
  getSigmaComponentsPair(ncomp_Vap,ncompChangindSigma_Vap,species_names_Vap,
    changingSigma_Vap,SigmaComponents_Vap);
  param parameters_Vap;
  parameters_Vap.set_elements_size_assoc(ncomp_Vap);
  Vec<String> pcsaft_type_Vap(ncomp_Vap);
  read_pcsaft_database(ncomp_Vap,species_names_Vap,databasePath,types,pcsaft_type_Vap,parameters_Vap);


  Vec<double> x(ncomp_Liq); // all components in aqueous phase
  Vec<double> x_liq_CO2(ndataPoints);
  Vec<double> y(ncomp_Vap); // only water and CO2 in gas phase
  auto nMaxIter = 300;
  auto tol = 1.e-15;
  auto verbose = true;

  std::cout << "Equilibrum Water + Other Component (as CO2) + fully dissociated electrolytes (only in aqueous phase)\n" << std::endl;

  //auto i = 0;
  for(auto i = 0; i < ndataPoints; i++)
  {
    // initial guesses for liquid phase 
    x[idxH20] = 0.8; x[idxCO2] = 0.1; 
    for (auto j = 0; j < ncomp_Liq; j++) 
      if (j != idxH20 && j != idxCO2) x[j] = (1. - x[idxH20] - x[idxCO2])/2.; // two electrolytes

      // initial guesses for vapor phase
    y[idxH20] = 0.01; y[idxCO2] = 0.99;    
    
    /*equilibrium_H2O_otherVolatileComponent_and_electrolytes(T[i],P[i],molality[i],
      ElecEstechiCoeff,liq_indx,vap_indx, nMaxIter,tol,x,y,parameters_Liq,parameters_Vap,
      SigmaComponents_Liq,species_names_Liq,ncomp_Liq,
      SigmaComponents_Vap,species_names_Vap,ncomp_Vap,
      sigma_function_of_T,kij_function_of_T,verbose);*/

    equilibrium_H2O_otherVolatileComponent_and_electrolytes3(T[i],P[i],molality[i],nMaxIter,tol,x,y,
      parameters_Liq,parameters_Vap,liq_indx,vap_indx,ElecEstechiCoeff,SigmaComponents_Liq,species_names_Liq,ncomp_Liq,
      SigmaComponents_Vap,species_names_Vap,ncomp_Vap,
      sigma_function_of_T,kij_function_of_T,verbose);    

    x_liq_CO2[i] = x[idxCO2];

    // imprimir as frações molares das fases líquida e vapor em forma de linha, primeiro a líquida depois a vapor.
    for (auto j = 0; j < ncomp_Liq; j++) {
      output_file << x[j] << "\t";
    }
    for (auto j = 0; j < ncomp_Vap; j++) {
      output_file << y[j] << "\t";
    }
    output_file << std::endl;

    // gerar números de moles compatíveis com a rotina de minimização da energia de Gibbs
    /* =====================  TESTE DE COMPATIBILIDADE 1 (CASO A)  ===================== */
    /* Ajuste aqui se quiser testar outro ponto i */
    auto iTest = 0;     // índice do ponto (T,P,m) a testar
    auto beta = 0.50; // fração de vapor na base "não-eletrolítica" (H2O+CO2)
    auto NnvT = 1.0;  // nº mols total de (H2O+CO2) (só voláteis)
    auto M_H2O = 0.01801528; // kg/mol (massa molar da água)

    /* Só executa no ponto escolhido */
    if (i == iTest)
    {
      // estequiometrias dos íons (ex.: KCl => [ν_+, ν_-] = [1, 1])
      auto nu_plus  = 1.0;
      auto nu_minus = 1.0;

      // parâmetros da molalidade (a = m M_H2O ν_+, b = m M_H2O ν_-)
      auto a = molality[i] * M_H2O * nu_plus;
      auto b = molality[i] * M_H2O * nu_minus;

      // somatório dos NÃO-eletrolíticos na fase líquida (H2O + CO2)
      auto sum_nv_xL = x[idxH20] + x[idxCO2];
      if (sum_nv_xL <= 0.0) {
        std::cerr << "[Compat1] sum_nv_xL <= 0; verifique x^L" << std::endl;
      }

      // (1) monta quantidades em base NÃO-eletrolítica
      auto nL_nv = (1.0 - beta) * NnvT;
      auto nV_nv =        beta  * NnvT;

      // (2) reconstroi n^L total a partir de x^L* do flash (que inclui íons)
      //     nL_nv = (x_H2O^L + x_CO2^L) * n^L  =>  n^L = nL_nv / sum_nv_xL
      auto nL = nL_nv / sum_nv_xL;

      // (3) números de mol em cada fase, por espécie
      auto nH2O_L = x[idxH20] * nL;
      auto nCO2_L = x[idxCO2] * nL;
      auto nPlus_L  = a * nH2O_L;
      auto nMinus_L = b * nH2O_L;

      auto nH2O_V = y[idxH20] * nV_nv;
      auto nCO2_V = y[idxCO2] * nV_nv;
      auto nV     = nH2O_V + nCO2_V; // (no vapor só há H2O e CO2)

      // (4) totais globais compatíveis para alimentar a minimização de G
      auto N_H2O_T = nH2O_L + nH2O_V;
      auto N_CO2_T = nCO2_L + nCO2_V;

      // (5) verificação rápida de consistência das frações líquidas (devem somar ~1)
      auto x_sum_check = (nH2O_L + nCO2_L + nPlus_L + nMinus_L) / nL;

      // (6) chutes iniciais para a minimização de G (Caso A com u1=nH2O^L, u2=nCO2^L)
      auto u1_0 = nH2O_L;
      auto u2_0 = nCO2_L;

      // (7) imprime no console
      std::cout << "\n[Compat1] --- Ponto teste i=" << iTest << " ---\n";
      std::cout << "[Compat1] T(K)=" << T[i] << "  P(bar)=" << P[i]/1.e5
                << "  m=" << molality[i] << " (mol/kg)\n";
      std::cout << "[Compat1] beta=" << beta << "  NnvT=" << NnvT << "\n";
      std::cout << "[Compat1] x^L* = [H2O=" << x[idxH20] << ", CO2=" << x[idxCO2]
                << ", +=" << a*x[idxH20] << ", -=" << b*x[idxH20] << "]\n";
      std::cout << "[Compat1] y^V* = [H2O=" << y[idxH20] << ", CO2=" << y[idxCO2] << "]\n";
      std::cout << "[Compat1] n^L=" << nL << "  n^V=" << nV
                << "  (x_sum_check=" << x_sum_check << ")\n";
      std::cout << "[Compat1] N_H2O^T=" << N_H2O_T << "  N_CO2^T=" << N_CO2_T << "\n";
      std::cout << "[Compat1] u0 = [nH2O_L=" << u1_0 << ", nCO2_L=" << u2_0 << "]\n";

      // (8) grava um arquivo com dados de entrada para a minimização de G (Caso A)
      {
        std::ofstream fct("compat_test_caseA.dat");
        fct << std::scientific << std::setprecision(16);
        fct << "# Teste de Compatibilidade 1 (Caso A)\n";
        fct << "# T(K)  P(Pa)  molality(mol/kg)  beta  NnvT  M_H2O(kg/mol)  nu_plus  nu_minus\n";
        fct << T[i] << "  " << P[i] << "  " << molality[i] << "  "
            << beta << "  " << NnvT << "  " << M_H2O << "  "
            << nu_plus << "  " << nu_minus << "\n\n";

        fct << "# x^L*(H2O CO2 + -)  y^V*(H2O CO2)\n";
        fct << x[idxH20] << "  " << x[idxCO2] << "  " << (a*x[idxH20]) << "  " << (b*x[idxH20]) << "   "
            << y[idxH20] << "  " << y[idxCO2] << "\n\n";

        fct << "# Totais globais compatíveis (para a minimização de G)\n";
        fct << "N_H2O_T  " << N_H2O_T << "\n";
        fct << "N_CO2_T  " << N_CO2_T << "\n\n";

        fct << "# Chute inicial recomendado (Caso A): u1=nH2O_L, u2=nCO2_L\n";
        fct << "u1_0  " << u1_0 << "\n";
        fct << "u2_0  " << u2_0 << "\n";
        fct.close();
      }
    }
    /* ===================  FIM DO TESTE DE COMPATIBILIDADE 1 (CASO A)  =================== */


  }

  std::cout << "\n\nResultados para o flash PT a temperatura constante" << std::endl;
  std::cout << "P(bar)\tT(K)\tBeta\t\txCO2" << std::endl;
  std::cout << std::setprecision(8);
  for(auto i = 0; i < ndataPoints; i++) std::cout << P[i]/1.e5 << "\t" << T[i] << "\t" << x_liq_CO2[i] << std::endl; 

  return 0;
}


void sigma_function_of_T(int ncomp_changing_sigma, double T, 
  const Vec<Pair<String,int>> &components, Vec<double> &sigma0, Vec<double> &sigma, 
  Vec<double> &sigmaT, Vec<double> &sigmaTT)
{
  static int index;
  static auto a1 = 10.11,a2 = -0.01775,b1 = -1.417,b2 = -0.01146; // parameters for water2B
  for (auto i = 0; i < ncomp_changing_sigma; i++)
  {
    index = components[i].second;
    if (components[i].first == "Water2B")
    {
      sigma[index] = sigma0[index] + a1 * std::exp(a2 * T) + b1 * std::exp(b2 * T);
      sigmaT[index] = a1 * a2 * std::exp(a2 * T) + b1 * b2 * std::exp(b2 * T);
      sigmaTT[index] = a1 * a2 * a2 * std::exp(a2 * T) + b1 * b2 * b2 * std::exp(b2 * T);        
    }  
  }
}

void kij_function_of_T(double T,const  Vec<String> &components, Vec<double> &kij, 
  Vec<double> &kijT, Vec<double> &kijTT, int n)
{
  static double a, b, Tstar = 298.15; // Modeling the CO2 Solubility in Aqueous Electrolyte Solutions Using ePC-SAFT (2020) Daniel Pabsch, Christoph Held,* and Gabriele Sadowski
   
  for (auto i = 0; i < n - 1; i++)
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
      else if (((components[i] == "Water2B") && (components[j] == "Na+"))
        || ((components[i] == "Na+") && (components[j] == "Water2B"))) 
      {
        a = 0.000455; // deveria ser 2.37999 segundo held(2014) epc-saft  revised
        b = -0.007981;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }       
      else if (((components[i] == "Water2B") && (components[j] == "K+"))
        || ((components[i] == "K+") && (components[j] == "Water2B"))) 
      {
        a = 0.199; 
        b = -4.012e-3;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      } 
      else if (((components[i] == "Water2B") && (components[j] == "Mg+2"))
        || ((components[i] == "Mg+2") && (components[j] == "Water2B"))) 
      {
        a = -0.25; 
        b = 0.;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }                    
      else if (((components[i] == "Water2B") && (components[j] == "Cl-"))
        || ((components[i] == "Cl-") && (components[j] == "Water2B")))
      {
        a = -0.25;
        b = 0.0;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }
      else if (((components[i] == "CO2_induced") && (components[j] == "Na+"))
        || ((components[i] == "Na+") && (components[j] == "CO2_induced"))) 
      {
        a = 0.178;
        b = -0.005642;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }   
      else if (((components[i] == "CO2_induced") && (components[j] == "K+"))
        || ((components[i] == "K+") && (components[j] == "CO2_induced")))
      {
        a = 0.297;
        b = 2.210e-3;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }           
      else if (((components[i] == "CO2_induced") && (components[j] == "Mg+2"))
        || ((components[i] == "Mg+2") && (components[j] == "CO2_induced")))
      {
        a = -0.619;
        b = 5.691e-3;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }              
      else if (((components[i] == "CO2_induced") && (components[j] == "Cl-"))
        || ((components[i] == "Cl-") && (components[j] == "CO2_induced")))
      {
        a = 0.699;
        b = -0.00675;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }
      else if (((components[i] == "Na+") && (components[j] == "Cl-"))
        || ((components[i] == "Cl-") && (components[j] == "Na+"))) 
      {
        a = 0.317;
        b = 0.0;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }      
      else if (((components[i] == "K+") && (components[j] == "Cl-"))
        || ((components[i] == "Cl-") && (components[j] == "K+")))
      {
        a = 0.064;
        b = 0.0;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }  
      else if (((components[i] == "Mg+2") && (components[j] == "Cl-"))
        || ((components[i] == "Cl-") && (components[j] == "Mg+2")))
      {
        a = 0.817;
        b = 0.0;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }               
      else std::cout << "No binary interaction parameters could be calculated between the components: " 
        << components[i] << " - " << components[j] << std::endl;

    }
  }

}
