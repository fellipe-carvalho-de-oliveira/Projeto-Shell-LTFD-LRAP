#pragma once

#include "../../databases/pcsaft/reading.hpp"

enum class ODRJacobianMode
{
  Numeric = 0,
  AnalyticCheck = 1,
  Analytic = 2
};

auto parseODRJacobianModeFromEnv(String &out_error) -> ODRJacobianMode;
auto odrJacobianModeName(ODRJacobianMode mode) -> const char *;
auto applyJacobianModeToJob(int base_job, ODRJacobianMode mode) -> int;
