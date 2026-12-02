#include "statistical_analysis.hpp"

auto absoluteErrors(Vec<double> &errors, Vec<double> &x_prediction, 
  Vec<double> &x_experimental) -> void
{
  bool test1, test2;
  auto x_size = x_prediction.size();
  test1 = (x_size == x_experimental.size());
  test2 = (x_size == errors.size());
  assert(("Error in function absoluteErrors()\nx_prediction, x_experimental, and errors should have the same size",(test1 && test2)));  

  for(auto i = 0; i < x_size; i++) errors[i] = x_prediction[i] - x_experimental[i];
}

auto relativeErrors(Vec<double> &errors, Vec<double> &x_prediction, 
  Vec<double> &x_experimental, int &countZeroes) -> void
{
  bool test1, test2;
  auto x_size = x_prediction.size();
  test1 = (x_size == x_experimental.size());
  test2 = (x_size == errors.size());
  assert(("Error in function relativeErrors()\nx_prediction, x_experimental, and errors should have the same size",(test1 && test2)));  

  auto zero = 1.e-16;
  countZeroes = 0;
  for(auto i = 0; i < x_size; i++) 
  {
    if (std::abs(x_experimental[i]) < zero) 
    {
      //std::cout << "Error in relativeErrors() function x_experimental[i] < 1.0e-16\n";
      errors[i] = 0.;
      countZeroes++;
      continue;  
    }
    errors[i] = x_prediction[i] / x_experimental[i] - 1.0;
  }
}

auto average(double &x_average, Vec<double> &x) -> void
{
  auto sum = 0.;
  auto x_size = x.size();
  for(auto i = 0; i < x_size; i++) sum += x[i];
  x_average = sum/((double) x_size);
}

auto averageAbsolute(double &x_average, Vec<double> &x) -> void
{
  auto sum = 0.;
  auto x_size = x.size();
  for(auto i = 0; i < x_size; i++) sum += std::abs(x[i]);
  x_average = sum/((double) x_size);
}

auto standardDeviation(double &stdDev, Vec<double> &x) 
{
  double mean;
  stdDev = 0.0;
  auto x_size = x.size();
  average(mean,x);
  for(auto i = 0; i < x_size; i++) stdDev += (x[i] - mean)*(x[i] - mean);
  stdDev = sqrt(stdDev/((double) x_size));
}

auto maxError(double &error_max, Vec<double> &x) 
{
  auto aux = x;
  for(auto i = 0; i < x.size(); i++) aux[i] = std::abs(x[i]);
  error_max = *std::max_element(aux.begin(),aux.end());
}

auto printErrorsAndStdDeviations(std::ofstream &outputFile, Vec<double> &expe, 
  Vec<double> &calc) -> void
{
  // Calculating absolute error vector
  auto abs_err_vec = expe;
  absoluteErrors(abs_err_vec,calc,expe);
  
  // Calculating relative error vector
  auto rel_err_vec = expe;
  int countZeroes;
  relativeErrors(rel_err_vec,calc,expe,countZeroes);

  // Calculating the mean of absolute and relative errors
  double mean_absolute_errors, mean_relative_errors;
  average(mean_absolute_errors,abs_err_vec);
  average(mean_relative_errors,rel_err_vec); 

 // Calculating the standard deviation of absolute 
  double std_absolute_errors, std_relative_errors;
  standardDeviation(std_absolute_errors,abs_err_vec);
  standardDeviation(std_relative_errors,rel_err_vec);   

  // Calculating the mean of magnitude absolute and relative errors (modulus)
  double mean_modulus_absolute_errors, mean_modulus_relative_errors;
  averageAbsolute(mean_modulus_absolute_errors,abs_err_vec);
  averageAbsolute(mean_modulus_relative_errors,rel_err_vec);  

  // Calculating max errors
  double maxAbsError, maxRelError;
  maxError(maxAbsError,abs_err_vec);
  maxError(maxRelError,rel_err_vec);

  outputFile << "\t\t\t\tAbsolute_errors\t\t\t\tRelative_errors" << std::endl;    
  outputFile << "mean:\t\t\t" << mean_absolute_errors << "\t\t" << mean_relative_errors << std::endl; 
  outputFile << "stdDev:\t\t\t" << std_absolute_errors << "\t\t" << std_relative_errors << std::endl;
  outputFile << "mean(modulus):\t" << mean_modulus_absolute_errors << "\t\t" << mean_modulus_relative_errors << std::endl;  
  outputFile << "maxError:\t\t" << maxAbsError << "\t\t" << maxRelError << std::endl;    
  outputFile << "\nnpoints = " << expe.size() - countZeroes << std::endl;

}

/*
auto sampleVariance(double &variance, Vec<double> &x, double mean) -> void
{
  auto x_size = x.size();
  double sum2 = 0.0;
  for (auto value : x) sum2 += (value - mean)*(value - mean);
  variance = sum2 / (x_size - 1);  
}

auto confidente_interval_t_student(std::pair<double,double> &interval, Vec<double> &x,
  double &significance_level) -> void
{
  double mean, variance;
  auto x_size = x.size();
  average(mean,x);
  sampleVariance(variance,x,mean);
  auto sampleStdDev = std::sqrt(variance);
  auto degree_freedom = x_size - 2;

  // Generating t of Student using the random library
  std::default_random_engine generator;  
  std::student_t_distribution<double> distribution(degree_freedom);  
  auto t = quantile(distribution, 1 - significance_level / 2);
}
*/




