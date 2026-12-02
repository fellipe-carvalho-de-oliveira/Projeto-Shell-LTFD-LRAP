#include "parameter_gradients.hpp"

#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>

namespace
{
// Keep row-wise test registration centralized for deterministic reports.
auto register_check(GradientInfraValidationSummary &summary, const String &case_id,
  bool pass, double abs_error, const String &details) -> void
{
  std::ostringstream row;
  row << case_id << '\t'
      << (pass ? "PASS" : "FAIL") << '\t'
      << std::scientific << std::setprecision(16) << abs_error << '\t'
      << details;
  summary.check_log_rows.push_back(row.str());
  ++summary.total_checks;
  if (pass)
    ++summary.pass_checks;
  else
    ++summary.composition_divergences;
  if (abs_error > summary.max_abs_error)
    summary.max_abs_error = abs_error;
}
}

auto full_beta_parameter_name_from_index(int npseudo, bool fit_kij_factor,
  std::size_t full_beta_index) -> String
{
  if ((npseudo >= 0) && fit_kij_factor &&
      (full_beta_index == static_cast<std::size_t>(3 * npseudo)))
    return "kij_factor_F";

  const auto pseudo_offset = full_beta_index / 3U;
  const auto field_offset = full_beta_index % 3U;
  String field_name = "unknown";
  if (field_offset == 0U)
    field_name = "m";
  else if (field_offset == 1U)
    field_name = "sigma";
  else if (field_offset == 2U)
    field_name = "epsilon";
  return "Pseudo" + std::to_string(pseudo_offset + 1U) + "." + field_name;
}

auto build_gradient_index_contract(int npseudo, bool fit_kij_factor,
  const Vec<std::size_t> &active_beta_full_indices) -> GradientIndexContract
{
  GradientIndexContract contract;
  contract.npseudo = npseudo;
  contract.fit_kij_factor = fit_kij_factor;
  contract.full_beta_size = static_cast<std::size_t>(3 * std::max(0, npseudo)) +
    (fit_kij_factor ? 1U : 0U);
  contract.ordered_parameters.clear();
  contract.ordered_parameters.reserve(active_beta_full_indices.size());

  // Build descriptors directly from the frozen stage-03 full_beta indexing.
  for (std::size_t i = 0; i < active_beta_full_indices.size(); ++i)
  {
    const auto full_index = active_beta_full_indices[i];
    GradientParameterDescriptor descriptor;
    descriptor.full_beta_index = full_index;
    descriptor.is_kij_factor = fit_kij_factor &&
      (full_index == static_cast<std::size_t>(3 * std::max(0, npseudo)));
    descriptor.pseudo_index = descriptor.is_kij_factor ?
      -1 : static_cast<int>(full_index / 3U);
    descriptor.name = full_beta_parameter_name_from_index(npseudo, fit_kij_factor,
      full_index);
    contract.ordered_parameters.push_back(descriptor);
  }

  return contract;
}

auto zero_scalar_with_gradient(ScalarWithGradient &out_state,
  std::size_t gradient_size) -> void
{
  out_state.value = 0.0;
  out_state.gradient.assign(gradient_size, 0.0);
}

auto add_scaled_gradient(Vec<double> &out_gradient, const Vec<double> &in_gradient,
  double scale) -> bool
{
  if (out_gradient.size() != in_gradient.size())
    return false;

  // Apply one SAXPY-style accumulation to avoid duplicate loops in callers.
  for (std::size_t i = 0; i < out_gradient.size(); ++i)
    out_gradient[i] += scale * in_gradient[i];
  return true;
}

auto compose_product_gradient(double lhs_value, const Vec<double> &lhs_gradient,
  double rhs_value, const Vec<double> &rhs_gradient, Vec<double> &out_gradient) -> bool
{
  if (lhs_gradient.size() != rhs_gradient.size())
    return false;
  out_gradient.assign(lhs_gradient.size(), 0.0);

  // Apply the product rule q = lhs*rhs => dq = rhs*d(lhs) + lhs*d(rhs).
  for (std::size_t i = 0; i < lhs_gradient.size(); ++i)
    out_gradient[i] = rhs_value * lhs_gradient[i] + lhs_value * rhs_gradient[i];
  return true;
}

auto run_gradient_infra_synthetic_checks(const GradientIndexContract &contract) ->
  GradientInfraValidationSummary
{
  GradientInfraValidationSummary summary;
  const auto nparams = contract.ordered_parameters.size();

  // Check 1: detect duplicate full-beta indices in the exported ordering.
  Vec<std::size_t> seen;
  seen.reserve(nparams);
  for (const auto &descriptor : contract.ordered_parameters)
  {
    if (std::find(seen.begin(), seen.end(), descriptor.full_beta_index) != seen.end())
      ++summary.index_conflicts;
    seen.push_back(descriptor.full_beta_index);
  }
  register_check(summary, "index_uniqueness", summary.index_conflicts == 0U, 0.0,
    "duplicate_full_beta_indices=" + std::to_string(summary.index_conflicts));

  // Check 2: detect duplicate exported names, which would make ordering ambiguous.
  Vec<String> seen_names;
  seen_names.reserve(nparams);
  for (const auto &descriptor : contract.ordered_parameters)
  {
    if (std::find(seen_names.begin(), seen_names.end(), descriptor.name) != seen_names.end())
      ++summary.ordering_ambiguities;
    seen_names.push_back(descriptor.name);
  }
  register_check(summary, "name_uniqueness", summary.ordering_ambiguities == 0U, 0.0,
    "duplicate_names=" + std::to_string(summary.ordering_ambiguities));

  // Check 3: validate deterministic zeroing of scalar/gradient containers.
  ScalarWithGradient state;
  zero_scalar_with_gradient(state, nparams);
  auto zeroing_ok = (state.value == 0.0);
  for (std::size_t i = 0; i < state.gradient.size(); ++i)
    zeroing_ok = zeroing_ok && (state.gradient[i] == 0.0);
  register_check(summary, "zeroing", zeroing_ok, 0.0, "gradient_size=" +
    std::to_string(state.gradient.size()));

  // Check 4: validate additive composition helpers with a closed-form target.
  Vec<double> grad_f(nparams, 0.0);
  Vec<double> grad_g(nparams, 0.0);
  Vec<double> theta(nparams, 0.0);
  double f_value = 0.0;
  double g_value = 0.0;
  for (std::size_t j = 0; j < nparams; ++j)
  {
    theta[j] = static_cast<double>(j + 1U);
    const auto a = 0.1 * static_cast<double>(j + 1U);
    const auto b = 0.05 * static_cast<double>(j + 1U);
    grad_f[j] = a;
    grad_g[j] = 2.0 * b * theta[j];
    f_value += a * theta[j];
    g_value += b * theta[j] * theta[j];
  }
  Vec<double> grad_h(nparams, 0.0);
  auto add_ok = add_scaled_gradient(grad_h, grad_f, 2.0) &&
    add_scaled_gradient(grad_h, grad_g, -3.0);

  double max_add_err = 0.0;
  for (std::size_t j = 0; j < nparams; ++j)
  {
    const auto expected = 2.0 * grad_f[j] - 3.0 * grad_g[j];
    max_add_err = std::max(max_add_err, std::abs(grad_h[j] - expected));
  }
  register_check(summary, "additive_composition", add_ok && (max_add_err <= 1.0e-14),
    max_add_err, "threshold=1e-14");

  // Check 5: validate product-rule composition helper against explicit formula.
  Vec<double> grad_q;
  const auto product_ok = compose_product_gradient(f_value, grad_f, g_value, grad_g, grad_q);
  double max_product_err = 0.0;
  for (std::size_t j = 0; j < nparams; ++j)
  {
    const auto expected = g_value * grad_f[j] + f_value * grad_g[j];
    max_product_err = std::max(max_product_err, std::abs(grad_q[j] - expected));
  }
  register_check(summary, "product_rule_composition",
    product_ok && (max_product_err <= 1.0e-14), max_product_err,
    "threshold=1e-14");

  return summary;
}

