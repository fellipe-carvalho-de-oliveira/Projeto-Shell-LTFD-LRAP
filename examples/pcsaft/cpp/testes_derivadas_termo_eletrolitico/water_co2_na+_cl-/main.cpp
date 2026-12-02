#include "../../../../../PCSAFT/PCSAFT.hpp"
#include "../../../../../databases/pcsaft/reading.hpp"

void sigma_function_of_T(int ncomp_changing_sigma, double T, 
  const Vec<Pair<String,int>> &components, Vec<double> &sigma0, Vec<double> &sigma, 
  Vec<double> &sigmaT, Vec<double> &sigmaTT);

void kij_function_of_T(double T,const Vec<String> &components, Vec<double> &kij, 
  Vec<double> &kijT, Vec<double> &kijTT, int n);


int main ()
{
  double T = 323.15;
  double rho = 1000.;
  auto databasePath = "../../../../../databases/pcsaft/pabsch_et_al.yml";
  auto components = "Cl- Na+ Water2B CO2_induced";
  Vec<String> changingSigma {"Water2B"};
  std::vector<double> z{0.25,0.25,0.25,0.25};


  // System Specifications  
  auto species_names = split_string(components);
  auto ncomp = species_names.size();
  auto ncompChangindSigma = changingSigma.size();
  Vec<Pair<String,int>> SigmaComponents(ncompChangindSigma);
  getSigmaComponentsPair(ncomp,ncompChangindSigma,species_names,
    changingSigma,SigmaComponents);
  param parameters;
  parameters.set_elements_size_ion(ncomp);
  Vec<String> pcsaft_type(ncomp);
  Map<String,PcsaftEOSModel> types{{"PCSAFT", PCSAFT},{"A_PCSAFT", A_PCSAFT},{"E_PCSAFT", E_PCSAFT}};
  read_pcsaft_database(ncomp,species_names,databasePath,types,pcsaft_type,parameters);
  
  pcsaftProp props;

  /*
  // Testing derivatives wrt Density for scalar function
  auto func = [&](double rho) -> double
  { 
    pcsaft_T_rho(props,T,rho,z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,species_names);
    return props.Z;
  };  
  auto h = 0.3;
  double d1,d2;
  std::cout << std::setprecision(16) << "d1\t\t\td2" <<std::endl;
  d1 = -func(rho+2*h) + 8.*func(rho+h) - 8.*func(rho-h) + func(rho-2*h);
  d1 /= (12.*h);
  d2 = -func(rho+2*h) + 16.*func(rho+h) - 30.*func(rho) + 16.*func(rho-h) - func(rho-2*h);
  d2 /= (12.*h*h);
  std::cout << std::endl;
  //std::cout << d1 << "\t" << d2 <<std::endl;
    std::cout << d1 <<std::endl;
  std::cout << std::endl;
  pcsaft_T_rho(props,T,rho,z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,species_names);
  //std::cout << props.ZT << "\t" << props.ZTT <<std::endl; 
  */
  
/*
  // Testing derivatives wrt Temperature for scalar function
  auto func = [&](double T) -> double
  { 
    pcsaft_T_rho(props,T,rho,z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,species_names);
    return props.Z;
  };  
  auto h = 0.3;
  double d1,d2;
  std::cout << std::setprecision(16) << "d1\t\t\td2" <<std::endl;
  d1 = -func(T+2*h) + 8.*func(T+h) - 8.*func(T-h) + func(T-2*h);
  d1 /= (12.*h);
  d2 = -func(T+2*h) + 16.*func(T+h) - 30.*func(T) + 16.*func(T-h) - func(T-2*h);
  d2 /= (12.*h*h);
  std::cout << std::endl;
  //std::cout << d1 << "\t" << d2 <<std::endl;
    std::cout << d1 <<std::endl;
  std::cout << std::endl;
  pcsaft_T_rho(props,T,rho,z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,species_names);
  //std::cout << props.ZT << "\t" << props.ZTT <<std::endl; 
  */

  
  // Testing derivatives wrt molar fraction for scalar function
  auto func = [&](double xi, int i) -> double
  { 
    auto zz = z;
    zz[i] = xi;
    pcsaft_T_rho(props,T,rho,zz,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,species_names);
    return props.Z;
  };  
  auto h = 0.001;
  double d1[ncomp];
  std::cout << std::setprecision(16) << "d1" <<std::endl;
  for (auto i = 0; i < ncomp; i++)
  {
    d1[i] = -func(z[i]+2*h,i) + 8.*func(z[i]+h,i) - 8.*func(z[i]-h,i) + func(z[i]-2*h,i);
    d1[i] /= (12.*h);
  }
  std::cout << std::endl;
  for (auto i = 0; i < ncomp; i++) std::cout << d1[i] <<std::endl; 
  std::cout << std::endl;
  pcsaft_T_rho(props,T,rho,z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,species_names);


  /*
  // Testing derivatives wrt density for vector function
  auto func = [&](double rho) -> Vec<double>
  { 
    pcsaft_T_rho(props,T,rho,z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,species_names);
    return props.Zxj;
  };  
  auto h = 0.3;
  double d1[ncomp];
  std::cout << std::setprecision(16) << "d1" <<std::endl;
  auto auxF1 = func(rho+2*h);
  auto auxF2 = func(rho+h);
  auto auxF3 = func(rho-h);
  auto auxF4 = func(rho-2*h);
  for (auto i = 0; i < ncomp; i++)
  {
    d1[i] = -auxF1[i] + 8.*auxF2[i] - 8.*auxF3[i] + auxF4[i];
    d1[i] /= (12.*h);
  }
  std::cout << std::endl;
  for (auto i = 0; i < ncomp; i++) std::cout << d1[i] <<std::endl; 
  std::cout << std::endl;
  pcsaft_T_rho(props,T,rho,z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,species_names);
  */

  /*
  // Testing derivatives wrt temperature for vector function
  auto func = [&](double T) -> Vec<double>
  { 
    pcsaft_T_rho(props,T,rho,z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,species_names);
    return props.Zxj;
  };  
  auto h = 0.2;
  double d1[ncomp];
  std::cout << std::setprecision(16) << "d1" <<std::endl;
  auto auxF1 = func(T+2*h);
  auto auxF2 = func(T+h);
  auto auxF3 = func(T-h);
  auto auxF4 = func(T-2*h);
  for (auto i = 0; i < ncomp; i++)
  {
    d1[i] = -auxF1[i] + 8.*auxF2[i] - 8.*auxF3[i] + auxF4[i];
    d1[i] /= (12.*h);
  }
  std::cout << std::endl;
  for (auto i = 0; i < ncomp; i++) std::cout << d1[i] <<std::endl; 
  std::cout << std::endl;
  pcsaft_T_rho(props,T,rho,z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,species_names);
  */
  
  
  /*// Testing derivatives wrt molar fraction for vector function
  auto func = [&](double xi, int i) -> Vec<double>
  { 
    auto zz = z;
    zz[i] = xi;    
    pcsaft_T_rho(props,T,rho,zz,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,species_names);
    return props.Zxj;
  };  
  auto h = 0.001;
  double d1[ncomp*ncomp];
  std::cout << std::setprecision(16) << "d1" <<std::endl;
  for (auto j = 0; j < ncomp; j++)
  {
    auto auxF1 = func(z[j]+2*h,j);
    auto auxF2 = func(z[j]+h,j);
    auto auxF3 = func(z[j]-h,j);
    auto auxF4 = func(z[j]-2*h,j);
    for (auto i = 0; i < ncomp; i++)
    {
      d1[j+i*ncomp] = -auxF1[i] + 8.*auxF2[i] - 8.*auxF3[i] + auxF4[i];
      d1[j+i*ncomp] /= (12.*h);
    }
  }
  std::cout << std::endl;
  std::cout << std::endl;
  std::cout << std::endl;
  for (auto i = 0; i < ncomp; i++) 
    for (auto j = 0; j < ncomp; j++) std::cout << d1[j+i*ncomp] <<std::endl; 
  std::cout << std::endl;
  std::cout << std::endl;
  std::cout << std::endl;
  pcsaft_T_rho(props,T,rho,z,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,species_names);
  */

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
      else if (((components[i] == "Water2B") && (components[j] == "Na+"))
        || ((components[i] == "Na+") && (components[j] == "Water2B"))) 
      {
        a = 0.000455;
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
      else if (((components[i] == "Na+") && (components[j] == "Cl-"))
        || ((components[i] == "Cl-") && (components[j] == "Na+")))
      {
        a = 0.317;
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
