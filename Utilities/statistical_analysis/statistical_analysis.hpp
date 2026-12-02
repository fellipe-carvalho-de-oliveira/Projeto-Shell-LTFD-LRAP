#pragma once 

#include "../../PCSAFT/includes.hpp"
#include "../../PCSAFT/definitions.hpp"

auto absoluteErrors(Vec<double> &errors, Vec<double> &x_prediction, 
  Vec<double> &x_experimental) -> void;

auto relativeErrors(Vec<double> &errors, Vec<double> &x_prediction, 
  Vec<double> &x_experimental, int &countZeroes) -> void;

auto average(double &x_average, Vec<double> &x) -> void; 

auto averageAbsolute(double &x_average, Vec<double> &x) -> void;

auto standardDeviation(double &stdDev, Vec<double> &x); 

auto maxError(double &error_max, Vec<double> &x);

auto printErrorsAndStdDeviations(std::ofstream &outputFile, Vec<double> &expe, 
  Vec<double> &calc) -> void;

