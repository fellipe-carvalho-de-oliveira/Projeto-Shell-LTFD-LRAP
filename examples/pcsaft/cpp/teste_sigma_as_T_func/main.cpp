#include "../../../../PCSAFT/PCSAFT.hpp"
#include "../../../../databases/pcsaft/reading.hpp"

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


int main ()
{
  double T = 323.15;
  double rho = 1000.;
  auto databasePath = "../../../../databases/pcsaft/params-pcsaft.yml";
  //auto components = "CO2 Water2B";
  auto components = "Methanol Water2B";
  Vec<String> changingSigma {"Water2B"};
  std::vector<double> x{0.5,0.5};


  // System Specifications  
  auto species_names = split_string(components);
  auto ncomp = species_names.size();
  auto ncompChangindSigma = changingSigma.size();
  Vec<Pair<String,int>> SigmaComponents(ncompChangindSigma);
  getSigmaComponentsPair(ncomp,ncompChangindSigma,species_names,
    changingSigma,SigmaComponents);
  param parameters;
  parameters.set_elements_size_assoc(ncomp);
  //parameters.set_elements_size_ion(ncomp);
  Vec<String> pcsaft_type(ncomp);
  Map<String,PcsaftEOSModel> types{{"PCSAFT", PCSAFT},{"A_PCSAFT", A_PCSAFT}};
  read_pcsaft_database(ncomp,species_names,databasePath,types,pcsaft_type,parameters);
  
  pcsaftProp props;
  
  /*// Testing derivatives of d
  auto func = [&](double T, int i) -> double
  { 
    static double res;
    // d[T]
    auto aux = exp(-3.*epsilon(i)/T);
    //res = sigma(i)*(1.-0.12*aux);
    if (i == 0) res = sigma(i)*(1.-0.12*aux); // EQ. 3
    else res = (sigma(i) + 10.11 * std::exp(-0.01775 * T) - 1.417 * std::exp(0.01146 * T))*(1.-0.12*aux);
    return res;
  };

  auto h = 0.1;//T*dbl_epsilon; 
  double d1,d2;
  std::cout << std::setprecision(16) << "d1\t\t\td2" <<std::endl;
  for (auto i = 0; i < ncomp; i++)
  {
    d1 = -func(T+2*h,i) + 8.*func(T+h,i) - 8.*func(T-h,i) + func(T-2*h,i);
    d1 /= (12.*h);
    d2 = -func(T+2*h,i) + 16.*func(T+h,i) - 30.*func(T,i) + 16.*func(T-h,i) - func(T-2*h,i);
    d2 /= (12.*h*h);
    //d1 = (func(T+h,i)-func(T,i))/h;
    //d2 = (func(T+h,i)-2*func(T,i)+func(T-h,i))/h/h;
    std::cout << d1 << "\t" << d2 <<std::endl;
  }*/

  /*// Testing derivatives of zeta
  auto func = [&](double T, int i) -> double
  { 
    static double res,d,p_dj;
    num_den = rho*n_av/1.e30;
  
    summation = 0.;
    for (auto j = 0; j < ncomp; j++)
    {
      // d[T]
      auto aux = exp(-3.*epsilon(j)/T);
      //d = sigma(j)*(1.-0.12*aux); 
      if (j == 0) d = sigma(j)*(1.-0.12*aux); // EQ. 3
      else d = (sigma(j) + 10.11 * std::exp(-0.01775 * T) - 
        1.417 * std::exp(0.01146 * T))*(1.-0.12*aux);

      aux = x[j]*m(j)*pow(d,i);
      summation += aux;   
    }
    res = pi/6.*num_den*summation; // EQ. 9 , zetas are functions of T and rho  
    
    return res;
  };

  auto h = 0.1;//T*dbl_epsilon; 
  double d1,d2;
  std::cout << std::setprecision(16) << "d1\t\t\td2" <<std::endl;
  for (auto i = 0; i < 4; i++)
  {
    d1 = -func(T+2*h,i) + 8.*func(T+h,i) - 8.*func(T-h,i) + func(T-2*h,i);
    d1 /= (12.*h);
    d2 = -func(T+2*h,i) + 16.*func(T+h,i) - 30.*func(T,i) + 16.*func(T-h,i) - func(T-2*h,i);
    d2 /= (12.*h*h);
    std::cout << d1 << "\t" << d2 <<std::endl;
  }*/

  /*// Testing derivatives of m2epsilonsigma3 and m2epsilon2sigma3
  auto func = [&](double T) -> double
  { 
    pcsaft_T_rho(props,T,rho,x,parameters,sigma_function_of_T,SigmaComponents);
    return props.Z;
  };  
  auto h = 0.05;
  double d1,d2;
  std::cout << std::setprecision(16) << "d1\t\t\td2" <<std::endl;
  d1 = -func(T+2*h) + 8.*func(T+h) - 8.*func(T-h) + func(T-2*h);
  d1 /= (12.*h);
  d2 = -func(T+2*h) + 16.*func(T+h) - 30.*func(T) + 16.*func(T-h) - func(T-2*h);
  d2 /= (12.*h*h);
  std::cout << std::endl;
  std::cout << d1 << "\t" << d2 <<std::endl;
  std::cout << std::endl;*/

  /*// Testing derivatives of Z
  auto func = [&](double T) -> double
  { 
    pcsaft_T_rho(props,T,rho,x,parameters,sigma_function_of_T,SigmaComponents);
    return props.Z;
  };  
  auto h = 0.1;
  double d1,d2;
  std::cout << std::setprecision(16) << "d1\t\t\td2" <<std::endl;
  d1 = -func(T+2*h) + 8.*func(T+h) - 8.*func(T-h) + func(T-2*h);
  d1 /= (12.*h);
  d2 = -func(T+2*h) + 16.*func(T+h) - 30.*func(T) + 16.*func(T-h) - func(T-2*h);
  d2 /= (12.*h*h);
  std::cout << std::endl;
  std::cout << d1 << "\t" << d2 <<std::endl;
  std::cout << std::endl;
  pcsaft_T_rho(props,T,rho,x,parameters,sigma_function_of_T,SigmaComponents);
  std::cout << props.ZT << "\t" << props.ZTT <<std::endl; 
  std::cout << std::endl;*/


  /*// Testing derivatives of Ares
  auto func = [&](double T) -> double
  { 
    pcsaft_T_rho(props,T,rho,x,parameters,sigma_function_of_T,SigmaComponents);
    return props.Ares;
  };  
  auto h = 0.1;
  double d1,d2;
  std::cout << std::setprecision(16) << "d1\t\t\td2" <<std::endl;
  d1 = -func(T+2*h) + 8.*func(T+h) - 8.*func(T-h) + func(T-2*h);
  d1 /= (12.*h);
  d2 = -func(T+2*h) + 16.*func(T+h) - 30.*func(T) + 16.*func(T-h) - func(T-2*h);
  d2 /= (12.*h*h);
  std::cout << std::endl;
  std::cout << d1 << "\t" << d2 <<std::endl;  
  std::cout << std::endl;
  pcsaft_T_rho(props,T,rho,x,parameters,sigma_function_of_T,SigmaComponents);
  std::cout << props.AresT << "\t" << props.AresTT <<std::endl; 
  std::cout << std::endl;*/
  
  /*// Testing derivatives of mu
  auto func = [&](double T, int i) -> double
  { 
    pcsaft_T_rho(props,T,rho,x,parameters,sigma_function_of_T,SigmaComponents);
    return props.mu[i];
  };  
  auto h = 0.1;
  double d1[ncomp];
  std::cout << std::setprecision(16) << "d1" <<std::endl;
  for (auto i = 0; i < ncomp; i++)
  {
    d1[i] = -func(T+2*h,i) + 8.*func(T+h,i) - 8.*func(T-h,i) + func(T-2*h,i);
    d1[i] /= (12.*h);
  }
  std::cout << std::endl;
  for (auto i = 0; i < ncomp; i++) std::cout << d1[i] <<std::endl; 
  std::cout << std::endl;
  pcsaft_T_rho(props,T,rho,x,parameters,sigma_function_of_T,SigmaComponents);*/

  /*// Testing derivatives of deltaT
  auto func = [&](double T) -> Vec<double>
  { 
    pcsaft_T_rho(props,T,rho,x,parameters,sigma_function_of_T,SigmaComponents);
    return props.mu;
  };  
  auto order = ncomp*s;
  auto h = 0.05;
  double d1[order*order];
  std::cout << std::setprecision(16) << "d1" <<std::endl;
  auto a = func(T+2*h); 
  auto b = func(T+h);
  auto c = func(T-h);
  auto d = func(T-2*h);
  for (auto i = 0; i < order*order; i++)
  {
    d1[i] = -a[i] + 8.*b[i] - 8.*c[i] + d[i];
    d1[i] /= (12.*h);
  }
  std::cout << std::endl;
  for (auto i = 0; i < order*order; i++) std::cout << d1[i] <<std::endl; 
  std::cout << std::endl;*/


  return 0;
}



