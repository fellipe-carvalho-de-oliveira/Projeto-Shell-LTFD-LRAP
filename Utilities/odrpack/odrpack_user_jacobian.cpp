#include "odrpack_user_jacobian.hpp"

#include <cstdlib>

auto parseODRJacobianModeFromEnv(String &out_error) -> ODRJacobianMode
{
  out_error.clear();
  const auto *mode_env = std::getenv("PAPER_ODR_JACOBIAN_MODE");
  if (mode_env == nullptr)
    return ODRJacobianMode::Numeric;

  const String mode_value(mode_env);
  if ((mode_value == "numeric") || (mode_value.empty()))
    return ODRJacobianMode::Numeric;
  if (mode_value == "analytic_check")
    return ODRJacobianMode::AnalyticCheck;
  if (mode_value == "analytic")
    return ODRJacobianMode::Analytic;

  out_error = "invalid PAPER_ODR_JACOBIAN_MODE='" + mode_value +
    "' (accepted: numeric, analytic_check, analytic)";
  return ODRJacobianMode::Numeric;
}

auto odrJacobianModeName(ODRJacobianMode mode) -> const char *
{
  switch (mode)
  {
  case ODRJacobianMode::Numeric:
    return "numeric";
  case ODRJacobianMode::AnalyticCheck:
    return "analytic_check";
  case ODRJacobianMode::Analytic:
    return "analytic";
  }
  return "numeric";
}

auto applyJacobianModeToJob(int base_job, ODRJacobianMode mode) -> int
{
  auto derivative_digit = 0;
  if (mode == ODRJacobianMode::AnalyticCheck)
    derivative_digit = 2;
  else if (mode == ODRJacobianMode::Analytic)
    derivative_digit = 3;

  const auto current_derivative_digit = (base_job / 10) % 10;
  return base_job + (derivative_digit - current_derivative_digit) * 10;
}
