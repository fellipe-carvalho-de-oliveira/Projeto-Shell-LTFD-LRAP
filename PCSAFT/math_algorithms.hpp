#pragma once 

#include "includes.hpp"
#include "definitions.hpp"

auto density_log_stream() -> std::ostream&;

// ludcmp and lubksb are Numerical Recipes functions to calculate matrix inverse
auto ludcmp(Vec<double> &a, int n, Vec<int> &idx, double &d) -> void;
auto lubksb(Vec<double> &a, int n, Vec<int> &idx, Vec<double> &b) -> void;

// newton_bissection calculates the density root of P (Pressure) between rho_a and rho_b
auto newton_bissection(pcsaftProp &thermoProps, double &rho_c, double rho_a, double rho_b, double P, double T, 
  Vec<double> &x, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}, bool log_density_failures = true) -> void;

// newton_bissectionD calculates the density root of PD (Pressure Derivative) between rho_a and rho_b
auto newton_bissectionD(pcsaftProp &thermoProps, double &rho_c, double rho_a, double rho_b, double T, 
  Vec<double> &x, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}, bool log_density_failures = true) -> void;

// newton_bissectionDD calculates the density root of PDD (Pressure Second Derivative) between rho_a and rho_b
auto newton_bissectionDD(pcsaftProp &thermoProps, double &rho_c, double rho_a, double rho_b, double T, 
  Vec<double> &x, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

// Given the interval [rho1,rho2], it finds the number of Pressure density roots (nroot).
// It also gives the intervals where those roots are, which are given by the vectors
// rhob1 and rhob2
auto zbrakP(pcsaftProp &thermoProps, const double rho1, const double rho2, const int n,
	Vec<double> &rhob1, Vec<double> &rhob2, int &nroot,
  double P, double T, Vec<double> &x, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

// Given the interval [rho1,rho2], it finds the number of PD (Pressure derivative) density roots (nroot).
// It also gives the intervals where those roots are, which are given by the vectors
// rhob1 and rhob2
auto zbrakPD(pcsaftProp &thermoProps, const double rho1, const double rho2, const int n,
	Vec<double> &rhob1, Vec<double> &rhob2, int &nroot,
  double T, Vec<double> &x, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T = nullptr,
  const Vec<Pair<String, int>> &SigmaComponents = Vec<Pair<String, int>>{},
  kij_as_func_of_T kij_function_of_T = nullptr,
  const Vec<String> &components = Vec<String> {}) -> void;

// Given the interval [rhoa,rhob], verifies if rho_new (the updated value of rho) is
// within those bounds, if so, this value is passed to rho_c, otherwise 
// it updates the bounds and places rho_c at the middle of the interval 
auto bissection(double &rho_c, double &rho_a, double &rho_b, double &rho_new, 
  double &fa, double &fb, double &fc) -> void;  

// Calculates the determinant of a matrix A(order X order) using Gauss-Jordan Elimination
// Returns D, the determinant
auto determinant(double &D, Vec<double> &A, int order, Vec<int> &idx) -> void;    

// Calculates mixed error
template<typename T>
auto mixed_error(Vec<T> const& deltaX, Vec<T> const& X, T const& absE) -> double
{
  auto n = X.size();
  assert(("Calculating mixed error: deltaX and X should be non-empty vectors",(!deltaX.empty() && !X.empty())));
  assert(("Calculating mixed error: deltaX and X should have the same size",(deltaX.size() == n)));

  auto sqr_sum = 0.;
  auto relE = absE*100.;
//  for (auto i = 0; i < n; i++) sqr_sum += (std::abs(deltaX[i]) / (std::abs(X[i])*relE + absE))* 
//                                     (std::abs(deltaX[i]) / (std::abs(X[i])*relE + absE));
  for (auto i = 0; i < n; i++) sqr_sum += (deltaX[i] / (X[i]*relE + absE))* 
                                      (deltaX[i] / (X[i]*relE + absE));
  return std::sqrt(sqr_sum/n);
} 

// Calculate the average value of a vector
template<typename T>
auto getVectorAverage(Vec<T> const& v) -> double
{
  if (v.empty()) return 0.;
  return std::reduce(v.begin(), v.end(), 0.0) / v.size();
}  

// Calculates the norm of a vector
template<typename T>
auto norm(Vec<T> const& v, int flag) -> double
{
  if (v.empty()) return 0.;
  auto sum = 0.;
  auto n = v.size();
  
  switch (flag)
  {
    case 0:  // Maximum norm
      static Vec<double> vaux;
      vaux.resize(n);
      for (auto i = 0; i < n; i++) vaux[i] = std::abs(v[i]);
      return *std::max_element(vaux.begin(),vaux.end());
      break;
    case 1:  // Taxicab Norm or Manhattan norm
      for (auto i = 0; i < n; i++) sum += std::abs(v[i]);
      return sum;
      break;
    default: // Euclidian Norm
      for (auto i = 0; i < n; i++) sum += v[i]*v[i];
      return std::sqrt(sum);
  }
}  

// Calculates the inf norm of a matrix A (nlines X ncol)
template<typename T>
auto normInfMatrix(Vec<T> const& A, int ncol, int nlines) -> double
{
  if (A.empty()) return 0.;
  auto normVal = 1.e-80;

  for (auto i = 0; i < nlines; i++)
  {
    auto aux = 0.;
    for (auto j = 0; j < ncol; j++) aux += std::abs(A[j+i*ncol]);
    normVal = (aux > normVal)? aux : normVal;
  }
  return normVal;
}  


// Function that returns the index of the maximum absolute value of a vector
template<typename T>
auto idxMaxAbsVec(Vec<T> &v) -> int
{
  if (v.empty()) return 0.;
  for (auto i = 0; i < v.size(); i++) v[i] = std::abs(v[i]);
  return std::max_element(v.begin(),v.end()) - v.begin();
  //return std::min_element(v.begin(),v.end()) - v.begin();
}  

// Function that returns the index of the minimum absolute value of a vector
template<typename T>
auto idxMinAbsVec(Vec<T> &v) -> int
{
  if (v.empty()) return 0.;
  for (auto i = 0; i < v.size(); i++) v[i] = std::abs(v[i]);
  return std::min_element(v.begin(),v.end()) - v.begin();
}  



// Function that multiply matrices
// a (r1 X c2) = M (r1 X c1) * b (r2 X c2)
template<typename T>
auto matMul(Vec<T> &a, Vec<T> const&M, Vec<T> const&b, int r1, int c1, int r2, int c2, 
  bool print_a) -> void
{
  auto verifySize = (a.size() > 0) && (b.size() > 0) && (M.size() > 0);
  assert(("Matrices a,b, and M should not be empty during matrix multiplying a (r1 X c2) = M (r1 X c1) * b (r2 X c2)",
    verifySize));
  assert(("c1 should be = r2",c1==r2));

  for(auto i=0;i<r1;i++)
  {
    for(auto j=0;j<c2;j++)
    {
      a[j+c2*i] = 0.;
      for(auto k=0;k<r2;k++) a[j+c2*i] += M[k+i*r2] * b[j+k*c2];  // a[i][j] = M[i][k]*b[k][j];
    }
  }

  if (print_a)
  {
    std::cout << std::setprecision(5) << "Resultant Matrix: \n";
    for(auto i=0; i<r1; i++)
    {
      for(auto j=0; j<c2; j++)
      {
        std::cout << a[j+c2*i] << "\t";
      }
      std::cout << "\n";
    }    
  }

}  
