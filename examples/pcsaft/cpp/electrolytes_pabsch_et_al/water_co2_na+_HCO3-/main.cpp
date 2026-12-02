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
  auto components_Liq = "Water2B CO2_induced HCO3- Na+";
  auto components_Vap = "Water2B CO2_induced";
  Vec<int> liq_indx{1,0,3,2}; 
  Vec<double> ElecEstechiCoeff{1.,1.}; 
  Vec<int> vap_indx{1,0};  
  Vec<String> changingSigma_Liq {"Water2B"};
  Vec<String> changingSigma_Vap {"Water2B"};
  auto idxCO2 = 1; // should be the same in both phases
  auto idxH20 = 0; // should be the same in both phases 
  std::vector<double> T{313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    283.15,    283.15,    283.15,    283.15,    283.15,    288.15,    288.15,    288.15,    288.15,    288.15,    293.15,    293.15,    293.15,    293.15,    293.15,    298.15,    298.15,    298.15,    298.15,    298.15};
  std::vector<double> P{357000.0,    708000.0,    913000.0,    1289000.0,    1990000.0,    310000.0,    856000.0,    1200000.0,    1605000.0,    1901000.0,    371000.0,    824000.0,    1221000.0,    1605000.0,    1990000.0,    376000.0,    826000.0,    1222000.0,    1619000.0,    2035000.0,    579000.0,    939000.0,    1292000.0,    1695000.0,    1975000.0,    362000.0,    793000.0,    1210000.0,    1599000.0,    2017000.0,    399000.0,    807000.0,    1188000.0,    1605000.0,    1993000.0,    346000.0,    830000.0,    1204000.0,    1603000.0,    1958000.0,    369000.0,    762000.0,    1363000.0,    1592000.0,    1792000.0,    378000.0,    822000.0,    1185000.0,    1593000.0,    1988000.0,    404000.0,    790000.0,    1191000.0,    1598000.0,    2016000.0,    342000.0,    853000.0,    1200000.0,    1595000.0,    1955000.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0};
  std::vector<double> molality{0.05000,    0.05000,    0.05000,    0.05000,    0.05000,    0.10000,    0.10000,    0.10000,    0.10000,    0.10000,    0.50000,    0.50000,    0.50000,    0.50000,    0.50000,    1.00000,    1.00000,    1.00000,    1.00000,    1.00000,    0.05000,    0.05000,    0.05000,    0.05000,    0.05000,    0.10000,    0.10000,    0.10000,    0.10000,    0.10000,    0.50000,    0.50000,    0.50000,    0.50000,    0.50000,    1.00000,    1.00000,    1.00000,    1.00000,    1.00000,    0.05000,    0.05000,    0.05000,    0.05000,    0.05000,    0.10000,    0.10000,    0.10000,    0.10000,    0.10000,    0.50000,    0.50000,    0.50000,    0.50000,    0.50000,    1.00000,    1.00000,    1.00000,    1.00000,    1.00000,    0.10333,    0.20179,    0.30049,    0.39971,    0.50043,    0.09957,    0.20046,    0.30001,    0.39899,    0.50885,    0.10314,    0.20110,    0.30064,    0.39754,    0.49825,    0.10843,    0.19909,    0.29908,    0.40206,    0.49876};
  auto ndataPoints = T.size(); 

  // Creating output data file  
  String outputFileName = "output.dat";
  std::ofstream output_file (outputFileName);
  output_file << std::scientific << std::setprecision(10);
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


  std::vector<double> x(ncomp_Liq); // all components in aqueous phase
  std::vector<double> x_liq_CO2(ndataPoints);
  std::vector<double> y(ncomp_Vap); // only water and CO2 in gas phase
  auto nMaxIter = 100;
  auto tol = tol_new_bissec;
  auto verbose = true;

  std::cout << "Equilibrum Water + Other Component (as CO2) + fully dissociated electrolytes (only in aqueous phase)\n" << std::endl;

  for(auto i = 0; i < ndataPoints; i++)
  {
    // initial guesses for liquid phase 
    x[idxH20] = 0.8; x[idxCO2] = 0.005; 
    for (auto j = 0; j < ncomp_Liq; j++) 
      if (j != idxH20 && j != idxCO2) x[j] = (1. - x[idxH20] - x[idxCO2])/2.; // two electrolytes

      // initial guesses for vapor phase
    y[idxH20] = 0.1; y[idxCO2] = 0.99;    
    
    equilibrium_H2O_otherVolatileComponent_and_electrolytes(T[i],P[i],molality[i],
      ElecEstechiCoeff,liq_indx,vap_indx, nMaxIter,tol,x,y,parameters_Liq,parameters_Vap,
      SigmaComponents_Liq,species_names_Liq,ncomp_Liq,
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
  }

  std::cout << "\n\nResultados para o flash PT a temperatura constante" << std::endl;
  std::cout << "P(bar)\tT(K)\txCO2" << std::endl;
  std::cout << std::setprecision(8);
  for(auto i = 0; i < ndataPoints; i++) std::cout << P[i]/1.e5 << "\t" << T[i] << "\t" << x_liq_CO2[i] << std::endl; 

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
      else if (((components[i] == "Water2B") && (components[j] == "Cl-"))
        || ((components[i] == "Cl-") && (components[j] == "Water2B")))
      {
        a = -0.25;
        b = 0.0;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }
      else if (((components[i] == "Water2B") && (components[j] == "NO3-"))
        || ((components[i] == "NO3-") && (components[j] == "Water2B")))
      {
        a = 0.098;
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
      else if (((components[i] == "CO2_induced") && (components[j] == "Cl-"))
        || ((components[i] == "Cl-") && (components[j] == "CO2_induced")))
      {
        a = 0.699;
        b = -0.00675;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }
      else if (((components[i] == "CO2_induced") && (components[j] == "NO3-"))
        || ((components[i] == "NO3-") && (components[j] == "CO2_induced")))
      {
        a = 0.898;
        b = -4.150e-3;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      } 
      else if (((components[i] == "CO2_induced") && (components[j] == "HCO3-"))
        || ((components[i] == "HCO3-") && (components[j] == "CO2_induced")))
      {
        a = 1.;
        b = 0.;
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
      else if (((components[i] == "Na+") && (components[j] == "NO3-"))
        || ((components[i] == "NO3-") && (components[j] == "Na+")))
      {
        a = -0.30;
        b = 0.0;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }       
      else if (((components[i] == "Na+") && (components[j] == "HCO3-"))
        || ((components[i] == "HCO3-") && (components[j] == "Na+")))
      {
        a = -0.514;
        b = 0.0;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }              
      else if (((components[i] == "K+") && (components[j] == "NO3-"))
        || ((components[i] == "NO3-") && (components[j] == "K+")))
      {
        a = -0.585;
        b = 0.0;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }    
      else if (((components[i] == "Mg+2") && (components[j] == "NO3-"))
        || ((components[i] == "NO3-") && (components[j] == "Mg+2")))
      {
        a = 0.285;
        b = 0.0;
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
      else if (((components[i] == "CO2_induced") && (components[j] == "K+"))
        || ((components[i] == "K+") && (components[j] == "CO2_induced")))
      {
        a = 0.297;
        b = 2.210e-3;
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
      else if (((components[i] == "Water2B") && (components[j] == "HCO3-"))
        || ((components[i] == "HCO3-") && (components[j] == "Water2B"))) 
      {
        a = 0.; 
        b = 0.;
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
      else std::cout << "No binary interaction parameters could be calculated between the components: " 
        << components[i] << " - " << components[j] << std::endl;

    }
  }

}
