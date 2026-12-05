#include "../../../../../PCSAFT/PCSAFT.hpp"
#include "../../../../../databases/pcsaft/reading.hpp"
#include "../../../../../Utilities/equilibrium/equilibrium.hpp"

void sigma_function_of_T(int ncomp_changing_sigma, double T, 
  const Vec<Pair<String,int>> &components, Vec<double> &sigma0, Vec<double> &sigma, 
  Vec<double> &sigmaT, Vec<double> &sigmaTT);

void kij_function_of_T(double T, const Vec<String> &components, Vec<double> &kij, 
  Vec<double> &kijT, Vec<double> &kijTT, int n);


int main ()
{
  auto databasePath = "../../../../../databases/pcsaft/pabsch_et_al.yml";
  auto components = "Water2B CO2_induced";
  Vec<String> changingSigma {"Water2B"};
  std::vector<double> T{328.15,328.15,328.15,328.15,328.15,328.15,328.15,323.15,323.15,323.15,323.15,323.15,323.15,374.41,374.18,374.91,374.15,374.99};
  std::vector<double> P{4370000,6110000,8480000,9990000,12200000,13190000,15230000,4110000,6120000,8100000,10100000,12040000,15990000,7210000,14440000,18860000,22340000,27260000};
  auto npoints = T.size(); 

  // System Specifications  
  auto species_names = split_string(components);
  auto ncomp = species_names.size();
  auto ncompChangindSigma = changingSigma.size();
  Vec<Pair<String,int>> SigmaComponents(ncompChangindSigma);
  getSigmaComponentsPair(ncomp,ncompChangindSigma,species_names,
    changingSigma,SigmaComponents);
  param parameters;
  parameters.set_elements_size_assoc(ncomp);
  Vec<String> pcsaft_type(ncomp);
  Map<String,PcsaftEOSModel> types{{"PCSAFT", PCSAFT},{"A_PCSAFT", A_PCSAFT},{"E_PCSAFT", E_PCSAFT}};
  read_pcsaft_database(ncomp,species_names,databasePath,types,pcsaft_type,parameters);
  
  FlashOpts opts;
  createFlashOpts(opts,true,50,1.e-9,false);
  // Stop on the physical equations (isofugacity, balance, pressure roots) instead of the composition step.
  opts.PhysicalStopPolicy = true;

  std::vector<double> x_liq(ncomp),x_liq_CO2(npoints),beta(npoints), x_vap(ncomp),z{0.9,0.1}, lnK(ncomp);
  int idx = ncomp,nIterNewton; // temperature
  double betaAux;

  for(auto i = 0; i < npoints; i++)
  {
    x_liq[1] = 0.01; x_liq[0] = 1. - x_liq[1]; 
    x_vap[1] = 0.99; x_vap[0] = 1. - x_vap[1]; 
    flashAtConst_T_and_P_finding_beta(lnK,T[i],P[i],x_liq,x_vap,z,betaAux,parameters,opts,nIterNewton,
      sigma_function_of_T,SigmaComponents,kij_function_of_T,species_names); 
    beta[i] = betaAux;
    x_liq_CO2[i] = x_liq[1];
  }

  std::cout << "\n\nResultados para o flash PT a temperatura constante" << std::endl;
  std::cout << "P(bar)\tT(K)\tBeta\t\txCO2" << std::endl;
  std::cout << std::setprecision(8);
  for(auto i = 0; i < npoints; i++) std::cout << P[i]/1.e5 << "\t" << T[i] << "\t" << beta[i] << "\t" << x_liq_CO2[i] << std::endl; 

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

void kij_function_of_T(double T,const Vec<String> &components, Vec<double> &kij, 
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