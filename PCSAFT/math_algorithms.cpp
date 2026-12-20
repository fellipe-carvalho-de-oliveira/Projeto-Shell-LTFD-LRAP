#include "math_algorithms.hpp"
// Keep EOS implementation details out of the algorithms interface.
#include "pcsaft_association.hpp"

namespace
{
struct DensityLog
{
  std::ofstream file;

  DensityLog()
    : file("density.log", std::ios::out)
  {
  }
};

auto log_density_state(std::ostream& log,
                       const char* context,
                       double T,
                       const Vec<double>& x,
                       const Vec<String>& components,
                       double rho_a,
                       double rho_b) -> void
{
  log << "[DensityDebug] context=" << context << '\n';
  log << "T = " << T << " K\n";
  log << "Density between " << rho_a << " mol/m³ and " << rho_b << " mol/m³\n";
  log << "components=[";
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    if (i > 0) log << ", ";
    log << components[i];
  }
  log << "]\n";
  log << "x=[";
  for (std::size_t i = 0; i < x.size(); ++i)
  {
    if (i > 0) log << ", ";
    const auto label = i < components.size() ? components[i] : ("idx" + std::to_string(i));
    log << label << '=' << x[i];
  }
  log << "]\n";
}
}

auto density_log_stream() -> std::ostream&
{
  static DensityLog density_log;
  return density_log.file;
}

auto determinant(double &D, Vec<double> &A, int order, Vec<int> &idx) -> void    
{    
  for(auto j=0;j<order-1;j++)
  {
    for(auto i=j+1;i<order;i++)
    {
      auto t=A[j+i*order]/A[j+j*order];
      for(auto k=0;k<order;k++) A[k+i*order] -= A[k+j*order]*t;
    } 
  }
  D = 1.;
  for(auto j=0;j<order;j++) D *= A[j+j*order];
}

auto lubksb(Vec<double> &a, int n, Vec<int> &idx, Vec<double> &b) -> void
{
	int i,ii=0,ip,j;
	double sum;

	for (i=0;i<n;i++) {
		ip=idx[i];
		sum=b[ip];
		b[ip]=b[i];
		if (ii != 0)
      for (j=ii-1;j<i;j++) sum -= a[j+n*i]*b[j];
		else if (sum != 0.0)
			ii=i+1;
		b[i]=sum;
	}
	for (i=n-1;i>=0;i--) {
		sum=b[i];
		for (j=i+1;j<n;j++) sum -= a[j+n*i]*b[j];
		b[i]=sum/a[i+n*i];
	}
  
}

auto ludcmp(Vec<double> &a, int n, Vec<int> &idx, double &d) -> void
{
	const double TINY = 1.0e-20;
	// imax starts at the diagonal so a NaN pivot column never leaves it undefined.
	int i,imax=0,j,k;
	double big,dum,sum,temp;

	static Vec<double> vv; // different values of n can be used in the same run
  vv.resize(n);
	d=1.0;
	for (i=0;i<n;i++) {
		big=0.0;
		for (j=0;j<n;j++)
			if ((temp=abs(a[j+n*i])) > big) big=temp;
		if (big == 0.0) std::cout << "Singular matrix in routine ludcmp" << std::endl; 
    vv[i]=1.0/big;
	}
	for (j=0;j<n;j++) {
		for (i=0;i<j;i++) {
			sum=a[j+n*i];
			for (k=0;k<i;k++) sum -= a[k+n*i]*a[j+n*k];
			a[j+n*i]=sum;
		}
		big=0.0;
		// Default pivot is the diagonal element; replaced when a valid larger pivot exists.
		imax=j;
		for (i=j;i<n;i++) {
			sum=a[j+n*i];
			for (k=0;k<j;k++) sum -= a[k+n*i]*a[j+n*k];
			a[j+n*i]=sum;
			if ((dum=vv[i]*abs(sum)) >= big) {
				big=dum;
				imax=i;
			}
		}
		if (j != imax) {
			for (k=0;k<n;k++) {
				dum=a[k+n*imax];
				a[k+n*imax]=a[k+n*j];
				a[k+n*j]=dum;
			}
			d = -d;
			vv[imax]=vv[j];
		}
		idx[j]=imax;
		if (a[j+n*j] == 0.0) a[j+n*j]=TINY;
		if (j != n-1) {
			dum=1.0/(a[j+n*j]);
			for (i=j+1;i<n;i++) a[j+n*i] *= dum;
		}
	}
  
}

auto zbrakPD(pcsaftProp &thermoProps, const double rho1, const double rho2, const int n,
	Vec<double> &rhob1, Vec<double> &rhob2, int &nroot,
  double T, Vec<double> &x, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
	int i;
	double rho,fp,fc,drho;

	int nb=rhob1.size(); // maximum number of roots to be found for DP/Drho x rho
	nroot=0;
	drho=(rho2-rho1)/n;
  pcsaft_T_rho(thermoProps,T,rho=rho1,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  fp = thermoProps.PD;
  for (i=0;i<n;i++) 
  {
    pcsaft_T_rho(thermoProps,T,rho+=drho,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    fc = thermoProps.PD;
		if (fc*fp <= 0.0) 
    {
			rhob1[nroot]=rho-drho;
			rhob2[nroot++]=rho;
			if(nroot == nb) return;
		}
		fp=fc;
	}
}

auto zbrakP(pcsaftProp &thermoProps, const double rho1, const double rho2, const int n,
	Vec<double> &rhob1, Vec<double> &rhob2, int &nroot,
  double P, double T, Vec<double> &x, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
	int i;
	double rho,fp,fc,drho;

	int nb=rhob1.size(); // maximum number of roots to be found for P x rho
	nroot=0;
	drho=(rho2-rho1)/n;
  pcsaft_T_rho(thermoProps,T,rho=rho1,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  fp = thermoProps.P/P - 1.; 
  for (i=0;i<n;i++) {
    pcsaft_T_rho(thermoProps,T,rho+=drho,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
		fc = thermoProps.P/P - 1.;
		if (fc*fp <= 0.0) {
			rhob1[nroot]=rho-drho;
			rhob2[nroot++]=rho;
			if(nroot == nb) return;
		}
		fp=fc;
	}
}

auto newton_bissection(pcsaftProp &thermoProps, double &rho_c, double rho_a, double rho_b, double P, double T, 
  Vec<double> &x, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components, bool log_density_failures) -> void
{
  bool testP_equals_0, testP_infty; 
  auto count = 0, max_ite = 50;
  auto tol = dbl_epsilon*dbl_epsilon*1000; // max tolerance reaching the machine precision
  auto a = rho_a, b = rho_b;
  double drho = 0.0, fprime_c = 0.0, rho_new = rho_c;
  pcsaft_T_rho(thermoProps,T,rho_a,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  auto fa = thermoProps.P/P - 1.;

  pcsaft_T_rho(thermoProps,T,rho_b,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  auto fb = thermoProps.P/P - 1.;

  rho_c = (rho_a+rho_b)/2.;
  pcsaft_T_rho(thermoProps,T,rho_c,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  auto fc = thermoProps.P/P - 1.;  
  
  do 
  { 
    pcsaft_T_rho(thermoProps,T,rho_c,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    fprime_c = thermoProps.PD/P;  

    if(std::isfinite(fprime_c) && abs(fprime_c) > 1.e-16)
    {
      drho = -fc/fprime_c;
      rho_new = rho_c+drho;
    }
    else
    {
      rho_new = rho_a - 1.0;
    }    

    const auto rho_prev = rho_c;
    bissection(rho_c,rho_a,rho_b,rho_new,fa,fb,fc);
    drho = rho_c - rho_prev;

    pcsaft_T_rho(thermoProps,T,rho_c,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components); 
    fc = thermoProps.P/P - 1.;

    testP_equals_0 = (std::abs(thermoProps.P) < 1.e-10); 
    testP_infty = (std::abs(thermoProps.P) > 1.e10); 

    count++;
  }  
  //while ((count < max_ite) && (abs(fc) > tol_new_bissec) && (abs(drho/rho_c) > tol));
  while ((!testP_infty) && (!testP_equals_0) && (count < max_ite) && (abs(fc) > tol_new_bissec) && (abs(drho/rho_c) > tol));

  // Keep quiet callers off the lazy log stream on every failure path.
  if (!log_density_failures || abs(fc) < tol_new_bissec) return;
  if ((abs(drho/rho_c) < tol) || (testP_equals_0) || (testP_infty))
  {
    auto& log = density_log_stream();
    log << '\n';
    log_density_state(log, "newton_bissection:max_precision_or_invalid_pressure", T, x, components, a, b);
    log << "P = " << P << " Pa\n";
    log << "Algorithm reached the maximum machine precision without matching convergence (fc = Pcalc/Psystem - 1 = " << tol_new_bissec << ")\n";
    log << "fc = "<< fc << '\n';
    log << "fc' = " << fprime_c << '\n';
    log << "rho (density, mol/m³) = " << rho_c << '\n';
    log << "drho (mol/m³) = " << drho << '\n';
    log << "drho/rho = " << drho/rho_c << '\n';
    log << "dbl_epsilon(machine)*1000 = " << tol << '\n';
    log << "Nº iterations = " << count << "\n\n";
    return;
  }

  auto& log = density_log_stream();
  log << '\n';
  log_density_state(log, "newton_bissection:failed_root_of_pressure", T, x, components, a, b);
  log << "Newton's method failed calculating density for Pcalc/Psystem - 1 = 0\n";
  log << "fc = "<< fc << '\n';
  log << "fc' = " << fprime_c << '\n';
  log << "rho (density, mol/m³) = " << rho_c << '\n';
  log << "drho (mol/m³) = " << drho << '\n';
  log << "drho/rho = " << drho/rho_c << '\n';
  log << "dbl_epsilon(machine)*1000 = " << tol << '\n';
  log << "Nº iterations = " << count << '\n';

}

auto newton_bissectionD(pcsaftProp &thermoProps, double &rho_c, double rho_a, double rho_b, double T, 
  Vec<double> &x, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components, bool log_density_failures) -> void
{
  auto count = 0, max_ite = 50;
  auto tol = dbl_epsilon*dbl_epsilon*1000; // max tolerance reaching the machine precision
  auto a = rho_a, b = rho_b;
  double drho = 0.0, fprime_c = 0.0, rho_new = rho_c;

  pcsaft_T_rho(thermoProps,T,rho_a,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  auto fa = thermoProps.PD;
  
  pcsaft_T_rho(thermoProps,T,rho_b,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  auto fb = thermoProps.PD;  

  rho_c = (rho_a+rho_b)/2.;
  pcsaft_T_rho(thermoProps,T,rho_c,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  auto fc = thermoProps.PD;  

  do   
  { 
    pcsaft_T_rho(thermoProps,T,rho_c,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);  
    fprime_c = thermoProps.PDD;  

    if(std::isfinite(fprime_c) && abs(fprime_c) > 1.e-16)
    {
      drho = -fc/fprime_c; 
      rho_new = rho_c+drho;
    }
    else
    {
      rho_new = rho_a - 1.0;
    }    

    const auto rho_prev = rho_c;
    bissection(rho_c,rho_a,rho_b,rho_new,fa,fb,fc);
    drho = rho_c - rho_prev;
    pcsaft_T_rho(thermoProps,T,rho_c,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components); 
    fc = thermoProps.PD;

    count++;
  } 
  while ((count < max_ite) && (abs(fc) > tol_new_bissec) && (abs(drho/rho_c) > tol));

  // Keep quiet callers off the lazy log stream on every failure path.
  if (!log_density_failures || abs(fc) < tol_new_bissec) return;
  if (abs(drho/rho_c) < tol) 
  {
    auto& log = density_log_stream();
    log << '\n';
    log_density_state(log, "newton_bissectionD:max_precision", T, x, components, a, b);
    log << "Algorithm reached the maximum machine precision without matching convergence (fc = PD = " << tol_new_bissec << ")\n";
    log << "fc (derivative of pressure, PD) = "<< fc << '\n';
    log << "fc' (PDD) = " << fprime_c << '\n';
    log << "rho (density, mol/m³) = " << rho_c << '\n';
    log << "drho (mol/m³) = " << drho << '\n';
    log << "drho/rho = " << drho/rho_c << '\n';
    log << "dbl_epsilon(machine)*1000 = " << tol << '\n';
    log << "Nº iterations = " << count << "\n\n";
    return;
  }

  auto& log = density_log_stream();
  log << '\n';
  log_density_state(log, "newton_bissectionD:failed_root_of_PD", T, x, components, a, b);
  log << "Newton's method failed calculating dP_drho = PD = 0\n";
  log << "P = "<< thermoProps.P << '\n';
  log << "fc (derivative of pressure, PD) = "<< fc << '\n';
  log << "fc' (PDD) = " << fprime_c << '\n';
  log << "rho (density, mol/m³) = " << rho_c << '\n';
  log << "drho (mol/m³) = " << drho << '\n';
  log << "drho/rho = " << drho/rho_c << '\n';
  log << "dbl_epsilon(machine)*1000 = " << tol << '\n';
  log << "Nº iterations = " << count << '\n';

}

auto newton_bissectionDD(pcsaftProp &thermoProps, double &rho_c, double rho_a, double rho_b, double T, 
  Vec<double> &x, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  auto count = 0, max_ite = 50;
  auto tol = dbl_epsilon*dbl_epsilon*1000; // max tolerance reaching the machine precision
  auto a = rho_a, b = rho_b;
  double drho = 0.0, fprime_c = 0.0, rho_new = rho_c;

  pcsaft_T_rho(thermoProps,T,rho_a,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  auto fa = thermoProps.PDD;
  double fb;
  
  rho_c = (rho_a+rho_b)/2.;
  pcsaft_T_rho(thermoProps,T,rho_c,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  auto fc = thermoProps.PDD;  
  
  do   
  { 
    pcsaft_T_rho(thermoProps,T,rho_c,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);  
    fprime_c = thermoProps.PDDD;  

    if(std::isfinite(fprime_c) && abs(fprime_c) > 1.e-16)
    {
      drho = -fc/fprime_c;
      rho_new = rho_c+drho;
    }
    else
    {
      rho_new = rho_a - 1.0;
    }    

    const auto rho_prev = rho_c;
    bissection(rho_c,rho_a,rho_b,rho_new,fa,fb,fc);
    drho = rho_c - rho_prev;
    pcsaft_T_rho(thermoProps,T,rho_c,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components); 
    fc = thermoProps.PDD;

    count++;
  } 
  while ((count < max_ite) && (abs(fc) > tol_new_bissec) && (abs(drho/rho_c) > tol));

  if (abs(fc) < tol_new_bissec) return;
  if (abs(drho/rho_c) < tol) 
  {
    auto& log = density_log_stream();
    log << '\n';
    log_density_state(log, "newton_bissectionDD:max_precision", T, x, components, a, b);
    log << "Algorithm reached the maximum machine precision without matching convergence (fc = PDD = " << tol_new_bissec << ")\n";
    log << "fc (2nd derivative of pressure, PDD) = "<< fc << '\n';
    log << "fc' (PDDD) = " << fprime_c << '\n';
    log << "rho (density, mol/m³) = " << rho_c << '\n';
    log << "drho (mol/m³) = " << drho << '\n';
    log << "drho/rho = " << drho/rho_c << '\n';
    log << "dbl_epsilon(machine)*1000 = " << tol << '\n';
    log << "Nº iterations = " << count << "\n\n";
    return;
  }

  auto& log = density_log_stream();
  log << '\n';
  log_density_state(log, "newton_bissectionDD:failed_root_of_PDD", T, x, components, a, b);
  log << "Newton's method failed calculating d2P_drho2 = PDD = 0\n";
  log << "fc (2nd derivative of pressure, PDD) = "<< fc << '\n';
  log << "fc' (PDDD) = " << fprime_c << '\n';
  log << "rho (density, mol/m³) = " << rho_c << '\n';
  log << "drho (mol/m³) = " << drho << '\n';
  log << "drho/rho = " << drho/rho_c << '\n';
  log << "dbl_epsilon(machine)*1000 = " << tol << '\n';
  log << "Nº iterations = " << count << '\n';

}

auto bissection(double &rho_c, double &rho_a, double &rho_b, double &rho_new, 
  double &fa, double &fb, double &fc) -> void
{
  // Always contract the bracketing interval using the current point before
  // deciding whether the Newton step is acceptable. Otherwise the hybrid
  // method can stagnate with a tiny Newton step while keeping the original
  // bracket unchanged.
  if(fc*fa > 0.)
  {
    rho_a = rho_c;
    fa = fc; 
  } 
  else 
  {
    rho_b = rho_c;
    fb = fc;
  }

  const auto rho_tol = dbl_epsilon * std::max(1.0, std::abs(rho_c));
  if (std::isfinite(rho_new) && (rho_new > rho_a) && (rho_new < rho_b) &&
      std::abs(rho_new - rho_c) > rho_tol)
  {
    rho_c = rho_new;
  } 
  else 
  {
    rho_c = (rho_a+rho_b)/2.;
  } 
}
