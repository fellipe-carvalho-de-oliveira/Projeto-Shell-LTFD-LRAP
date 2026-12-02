#include "../../../../../PCSAFT/PCSAFT.hpp"
#include "../../../../../databases/pcsaft/reading.hpp"
#include "../../../../../Utilities/equilibrium/equilibrium.hpp"

void sigma_function_of_T(int ncomp_changing_sigma, double T, 
  const Vec<Pair<String,int>> &components, Vec<double> &sigma0, Vec<double> &sigma, 
  Vec<double> &sigmaT, Vec<double> &sigmaTT);

void kij_function_of_T(double T,const  Vec<String> &components, Vec<double> &kij, 
  Vec<double> &kijT, Vec<double> &kijTT, int n);

int main() 
{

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
    parameters_Liq.set_elements_size_assoc(ncomp_Liq);
    Vec<String> pcsaft_type_Liq(ncomp_Liq);
    Map<String,PcsaftEOSModel> types_Liq{{"PCSAFT", PCSAFT},{"A_PCSAFT", A_PCSAFT},{"E_PCSAFT", E_PCSAFT}};
    read_pcsaft_database(ncomp_Liq, species_names_Liq, databasePath, types_Liq, pcsaft_type_Liq, parameters_Liq);

    // Dados para a otimização
    auto chemical_reaction = false; // Não há reação química neste caso

    // Condições para cálculo
    double T = 300.0;               // Temperatura em K
    double P = 1.0e6;               // Pressão em Pa
    //Vec<double> z{0.8,0.2};
    //Vec<double> z{0.5,0.5};
    Vec<double> z{0.2,0.8};
    Vec<double> mu_anali(ncomp_Liq);
    Vec<double> mu_num_plus(ncomp_Liq);
    Vec<double> mu_num_minus(ncomp_Liq);
    Vec<double> dmui_dnj_anali(ncomp_Liq*ncomp_Liq);
    Vec<double> dmui_dnj_numer(ncomp_Liq*ncomp_Liq);
    Vec<double> dmui_dnj_aux(ncomp_Liq*ncomp_Liq);

    // vetor de standard properties
    Vec<StandardProperties> standard_props_Liq(ncomp_Liq);

    std::cout << std::scientific << std::setprecision(16);

    auto Gstd = Vec<double>(ncomp_Liq,0.0);
    auto Pr = 1.e5;

    // derivadas analiticas
    calculate_absolute_chemical_potentials(mu_anali, dmui_dnj_anali, 1., 0, Gstd,
      z, 2, parameters_Liq, T, P, Pr, sigma_function_of_T,
      SigmaComponents_Liq, kij_function_of_T, species_names_Liq);

    // Teste derivadas analiticas e numéricas do potencial químico com relação a número de mols
    
    for (auto i = 0; i < ncomp_Liq; i++)
    {
      //auto dz = z[i]*dbl_epsilon*10;
      auto dz = z[i]*1.e-4;
      auto z_num_plus = z;
      auto z_num_minus = z;
      z_num_plus[i] += dz; // Perturbação numérica positiva
      z_num_minus[i] -= dz; // Perturbação numérica negativa

      // renormalizando a composição plus
      auto sum_z_plus = std::accumulate(z_num_plus.begin(), z_num_plus.end(), 0.0);
      for (auto j = 0; j < ncomp_Liq; j++)
        z_num_plus[j] /= sum_z_plus;

      calculate_absolute_chemical_potentials(mu_num_plus, dmui_dnj_aux, 1., 0, Gstd,
      z_num_plus, 2, parameters_Liq, T, P, Pr, sigma_function_of_T,
      SigmaComponents_Liq, kij_function_of_T, species_names_Liq);

      // renormalizando a composição minus
      auto sum_z_minus = std::accumulate(z_num_minus.begin(), z_num_minus.end(), 0.0);
      for (auto j = 0; j < ncomp_Liq; j++)
        z_num_minus[j] /= sum_z_minus;

      calculate_absolute_chemical_potentials(mu_num_minus, dmui_dnj_aux, 1., 0, Gstd,
      z_num_minus, 2, parameters_Liq, T, P, Pr, sigma_function_of_T,
      SigmaComponents_Liq, kij_function_of_T, species_names_Liq);

      // Derivada numérica
      for (auto j = 0; j < ncomp_Liq; j++)
        dmui_dnj_numer[j+i*ncomp_Liq] = (mu_num_plus[j] - mu_num_minus[j]) / 2. / dz;
      
    }

    // printando a comparação das derivadas
    std::cout << "Comparação das derivadas do potencial químico com relação a número de mols:\n";
    std::cout << "Componente\tDerivada Analítica\tDerivada Numérica\tErro Relativo\n";
    for (auto i = 0; i < ncomp_Liq; i++)
    {
      for (auto j = 0; j < ncomp_Liq; j++)
      {
        auto error = std::abs((dmui_dnj_numer[i+j*ncomp_Liq] - dmui_dnj_anali[i+j*ncomp_Liq]) / 
          (dmui_dnj_anali[i+j*ncomp_Liq]));
        std::cout << i << "\t\t" << dmui_dnj_anali[i+j*ncomp_Liq] << "\t" << dmui_dnj_numer[i+j*ncomp_Liq] << "\t" << error << "\n";
      }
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