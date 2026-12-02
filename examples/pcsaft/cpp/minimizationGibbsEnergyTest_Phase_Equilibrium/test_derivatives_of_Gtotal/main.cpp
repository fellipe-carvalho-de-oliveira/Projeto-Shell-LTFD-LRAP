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

  // Unused standard-property reads removed; G_std vectors remain zero.

  // Liquid phase
  Vec<String> species_names_Liq{"Water2B", "CO2_induced"};
  auto ncomp_Liq = species_names_Liq.size();
  Vec<String> changingSigma_Liq{"Water2B"};
  auto ncompChangindSigma_Liq = changingSigma_Liq.size();
  Vec<Pair<String,int>> SigmaComponents_Liq(ncompChangindSigma_Liq);
  getSigmaComponentsPair(ncomp_Liq, ncompChangindSigma_Liq, species_names_Liq,
      changingSigma_Liq, SigmaComponents_Liq);
  param parameters_Liq;
  parameters_Liq.set_elements_size_assoc(ncomp_Liq);
  Vec<String> pcsaft_type_Liq(ncomp_Liq);
  Map<String,PcsaftEOSModel> types{{"PCSAFT", PCSAFT},{"A_PCSAFT", A_PCSAFT},{"E_PCSAFT", E_PCSAFT}};
  read_pcsaft_database(ncomp_Liq, species_names_Liq, databasePath, types, pcsaft_type_Liq, parameters_Liq);

  // Vapor phase
  Vec<String> species_names_Vap{"Water2B", "CO2_induced"};
  auto ncomp_Vap = species_names_Vap.size();
  Vec<String> changingSigma_Vap{"Water2B"};
  auto ncompChangindSigma_Vap = changingSigma_Vap.size();
  Vec<Pair<String,int>> SigmaComponents_Vap(ncompChangindSigma_Vap);
  getSigmaComponentsPair(ncomp_Vap, ncompChangindSigma_Vap, species_names_Vap,
      changingSigma_Vap, SigmaComponents_Vap);
  param parameters_Vap;
  parameters_Vap.set_elements_size_assoc(ncomp_Vap);
  Vec<String> pcsaft_type_Vap(ncomp_Vap);
  read_pcsaft_database(ncomp_Vap, species_names_Vap, databasePath, types, pcsaft_type_Vap, parameters_Vap);

  assert(ncomp_Liq == ncomp_Vap);
  auto nc = ncomp_Liq;
  auto nvar = 2*nc;


  double T = 300; // K
  double P = 1e5; // Pa

  Vec<double> n_liq(nc,1.0);
  Vec<double> n_vap(nc,1.0);
  Vec<double> n_feed(nvar);
  for(int i=0;i<nc;i++) n_feed[i] = n_liq[i];
  for(int i=0;i<nc;i++) n_feed[i+nc] = n_vap[i];
  double total_moles = std::accumulate(n_feed.begin(), n_feed.end(), 0.0);
  Vec<double> charges(nc,0.0);

  bool penalizeObjFunc = false;
  bool debug_nlopt = false;
  double bestFobj = 1.e20;
  int bestIter = -1;
  double Pr = 101325.;
  double molality = 0.0;
  int water_index = 0;
  Vec<double> G_std_Liq(ncomp_Liq, 0.0);
  Vec<double> G_std_Vap(ncomp_Vap, 0.0);

  MinimizationData data{
    penalizeObjFunc, debug_nlopt, bestFobj, bestIter,
    T, P, Pr, molality,
    charges, water_index, n_feed,
    static_cast<int>(ncomp_Liq), static_cast<int>(ncomp_Vap),
    parameters_Liq, parameters_Vap,
    G_std_Liq, G_std_Vap,
    SigmaComponents_Liq, SigmaComponents_Vap,
    species_names_Liq, species_names_Vap,
    sigma_function_of_T, kij_function_of_T,
    false, {}, {}, total_moles,
    "", 1, ""
  };

  Vec<double> grad_an(nvar);
  double G_base = gibbs_objective(n_feed, grad_an, &data);

  Vec<double> grad_num(nvar);
  Vec<double> n_pert;
  Vec<double> dummy;
  for(int i=0;i<nvar;i++) 
  {
    auto dz = 0.0001;//n_feed[i]*dbl_epsilon;
    auto n_plus = n_feed;
    auto n_minus = n_feed;
    n_plus[i] += dz;
    n_minus[i] -= dz;
    double G_plus = gibbs_objective(n_plus, dummy, &data);
    double G_minus = gibbs_objective(n_minus, dummy, &data);
    grad_num[i] = (G_plus - G_minus)/(2.0*dz);
  }

  std::cout << std::scientific << std::setprecision(16);
  std::cout << "Var\tAnalytic\t\t\tNumeric\t\t\tRelError\n";
  for(int i=0;i<nvar;i++) {
      double err = std::abs((grad_num[i]-grad_an[i])/grad_an[i]);
      std::cout << "n[" << i << "]\t" << grad_an[i] << "\t" << grad_num[i] << "\t" << err << "\n";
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
