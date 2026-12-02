#pragma once

#include "definitions.hpp"

// Describe one exported gradient slot in the frozen full_beta ordering.
struct GradientParameterDescriptor
{
  std::size_t full_beta_index = 0U;
  int pseudo_index = -1;
  bool is_kij_factor = false;
  String name;
};

// Keep the frozen gradient ordering contract in one explicit object.
struct GradientIndexContract
{
  int npseudo = 0;
  bool fit_kij_factor = false;
  std::size_t full_beta_size = 0U;
  Vec<GradientParameterDescriptor> ordered_parameters;
};

// Hold one scalar value and its gradient vector in exported ordering.
struct ScalarWithGradient
{
  double value = 0.0;
  Vec<double> gradient;
};

// Aggregate deterministic counters for stage-05 synthetic checks.
struct GradientInfraValidationSummary
{
  std::size_t index_conflicts = 0U;
  std::size_t ordering_ambiguities = 0U;
  std::size_t composition_divergences = 0U;
  std::size_t total_checks = 0U;
  std::size_t pass_checks = 0U;
  double max_abs_error = 0.0;
  Vec<String> check_log_rows;
};

// Generate the canonical full_beta parameter name used by the driver contract.
auto full_beta_parameter_name_from_index(int npseudo, bool fit_kij_factor,
  std::size_t full_beta_index) -> String;

// Build the exported gradient index contract from active full-beta indices.
auto build_gradient_index_contract(int npseudo, bool fit_kij_factor,
  const Vec<std::size_t> &active_beta_full_indices) -> GradientIndexContract;

// Reset one scalar-with-gradient object to a deterministic zero state.
auto zero_scalar_with_gradient(ScalarWithGradient &out_state,
  std::size_t gradient_size) -> void;

// Accumulate a scaled gradient contribution into an output vector.
auto add_scaled_gradient(Vec<double> &out_gradient, const Vec<double> &in_gradient,
  double scale) -> bool;

// Compose product-rule gradients for q = lhs * rhs.
auto compose_product_gradient(double lhs_value, const Vec<double> &lhs_gradient,
  double rhs_value, const Vec<double> &rhs_gradient, Vec<double> &out_gradient) -> bool;

// Execute synthetic checks for indexing, zeroing, sum and composition helpers.
auto run_gradient_infra_synthetic_checks(const GradientIndexContract &contract) ->
  GradientInfraValidationSummary;
