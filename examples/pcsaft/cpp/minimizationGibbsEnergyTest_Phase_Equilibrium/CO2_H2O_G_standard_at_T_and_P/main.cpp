#include "../../../../../PCSAFT/PCSAFT.hpp"
#include "../../../../../databases/pcsaft/reading.hpp"
#include "../../../../../Utilities/equilibrium/equilibrium.hpp"

void sigma_function_of_T(int ncomp_changing_sigma, double T, 
  const Vec<Pair<String,int>> &components, Vec<double> &sigma0, Vec<double> &sigma, 
  Vec<double> &sigmaT, Vec<double> &sigmaTT);

void kij_function_of_T(double T,const  Vec<String> &components, Vec<double> &kij, 
  Vec<double> &kijT, Vec<double> &kijTT, int n);

int main() {

    // Caminho para o banco de dados PC-SAFT
    auto databasePath = "../../../../../databases/pcsaft/pabsch_et_al.yml";

    // Caminho para o banco de dados de propriedades padrão
    auto standardPropsPath = "../../../../../databases/pcsaft/standardProps.yaml";

    // System setup for liquid phase
    Vec<String> species_names_Liq_with_phase{"Water2B(l)", "CO2_induced(l)"}; //to get standard properties at Tr Pr
    Vec<String> species_names_Liq{"Water2B", "CO2_induced"}; //to get pcsaft parameters
    auto ncomp_Liq = species_names_Liq.size();
    Vec<String> changingSigma_Liq {"Water2B"};
    auto ncompChangindSigma_Liq = changingSigma_Liq.size();
    Vec<Pair<String,int>> SigmaComponents_Liq(ncompChangindSigma_Liq);
    getSigmaComponentsPair(ncomp_Liq, ncompChangindSigma_Liq, species_names_Liq,
        changingSigma_Liq, SigmaComponents_Liq);

    // Parameters setup
    param parameters_Liq;
    parameters_Liq.set_elements_size_ion(ncomp_Liq);
    Vec<String> pcsaft_type_Liq(ncomp_Liq);
    Map<String,PcsaftEOSModel> types_Liq{{"PCSAFT", PCSAFT},{"A_PCSAFT", A_PCSAFT},{"E_PCSAFT", E_PCSAFT}};
    read_pcsaft_database(ncomp_Liq, species_names_Liq, databasePath, types_Liq, pcsaft_type_Liq, parameters_Liq);

    // System setup for gas phase
    Vec<String> species_names_Vap_with_phase{"Water2B(g)", "CO2_induced(g)"}; //to get standard properties at Tr Pr
    Vec<String> species_names_Vap{"Water2B", "CO2_induced"}; //to get pcsaft parameters
    auto ncomp_Vap = species_names_Vap.size();
    Vec<String> changingSigma_Vap {"Water2B"};
    auto ncompChangindSigma_Vap = changingSigma_Vap.size();
    Vec<Pair<String,int>> SigmaComponents_Vap(ncompChangindSigma_Vap);
    getSigmaComponentsPair(ncomp_Vap, ncompChangindSigma_Vap, species_names_Vap,
        changingSigma_Vap, SigmaComponents_Vap);

    // Parameters setup
    param parameters_Vap;
    parameters_Vap.set_elements_size_ion(ncomp_Vap);
    Vec<String> pcsaft_type_Vap(ncomp_Vap);
    Map<String,PcsaftEOSModel> types_Vap{{"PCSAFT", PCSAFT},{"A_PCSAFT", A_PCSAFT},{"E_PCSAFT", E_PCSAFT}};
    read_pcsaft_database(ncomp_Vap, species_names_Vap, databasePath, types_Vap, pcsaft_type_Vap, parameters_Vap);


    // Vetores para armazenar propriedades padrao
    Vec<StandardProperties> liquid_props;
    Vec<StandardProperties> vapor_props;

    // Carregando propriedades para cada conjunto de componentes
    read_standard_properties(standardPropsPath, species_names_Liq_with_phase, liquid_props);
    read_standard_properties(standardPropsPath, species_names_Vap_with_phase, vapor_props);

    // Condições para cálculo
    double T = 300.0;               // Temperatura em K
    double P = 1.0e6;               // Pressão em Pa
    double Tr = 298.15;             // Temperatura de referência
    double Pr = 1.0e5;              // Pressão de referência

    std::cout << std::fixed << std::setprecision(6);

    result_T_P propTP;
    pcsaftProp propTrho;

    // Calcular e exibir G° para cada componente
    for (auto i = 0; i < ncomp_Liq; i++) {
        double G;
        standard_G_at_T_P(G, liquid_props[i], T, Tr, Pr, P, propTP, propTrho, parameters_Liq,
          i, A_PCSAFT, sigma_function_of_T, SigmaComponents_Liq,
          kij_function_of_T, species_names_Liq);
        std::cout << "\nGibbs padrão de " << liquid_props[i].species << " em T=" << T
                  << " K e P=" << P << " Pa = " << G << " J/mol" << std::endl;
    }

    for (auto i = 0; i < ncomp_Vap; i++) {
        double G;
        standard_G_at_T_P(G, vapor_props[i], T, Tr, Pr, P, propTP, propTrho, parameters_Vap,
          i, A_PCSAFT, sigma_function_of_T, SigmaComponents_Vap,
          kij_function_of_T, species_names_Vap);
        std::cout << "\nGibbs padrão de " << vapor_props[i].species << " em T=" << T
                  << " K e P=" << P << " Pa = " << G << " J/mol" << std::endl;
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
  }
}

void kij_function_of_T(double T,const  Vec<String> &components, Vec<double> &kij, 
  Vec<double> &kijT, Vec<double> &kijTT, int n)
{
  static double a, b, Tstar = 298.15; // Modeling the CO2 Solubility in Aqueous Electrolyte Solutions Using ePC-SAFT (2020) Daniel Pabsch, Christoph Held,* and Gabriele Sadowski
   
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
