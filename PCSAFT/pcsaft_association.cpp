#include "pcsaft_association.hpp"
#include "pressure_parameter_derivatives.hpp"
#include "fugacity_parameter_derivatives.hpp"

namespace
{
// Carry one scalar value and its full analytical gradient vector.
struct PressureADScalar
{
  double value = 0.0;
  Vec<double> grad;
};

// Carry one scalar with parametric AD coefficients plus one directional x-derivative.
struct FugacityNestedAD
{
  PressureADScalar value;
  PressureADScalar dx;
};

// Allocate one AD scalar initialized as a constant.
auto make_ad_constant(double value, std::size_t ngrad) -> PressureADScalar
{
  PressureADScalar out;
  out.value = value;
  out.grad.assign(ngrad, 0.0);
  return out;
}

// Allocate one AD scalar initialized as one independent variable.
auto make_ad_variable(double value, std::size_t ngrad, std::size_t index) -> PressureADScalar
{
  auto out = make_ad_constant(value, ngrad);
  if (index < out.grad.size())
    out.grad[index] = 1.0;
  return out;
}

// Build one AD scalar from a real constant matching an existing gradient size.
auto make_ad_constant_like(double value, const PressureADScalar &like) -> PressureADScalar
{
  return make_ad_constant(value, like.grad.size());
}

// Add two AD scalars.
auto operator+(const PressureADScalar &lhs, const PressureADScalar &rhs) -> PressureADScalar
{
  auto out = make_ad_constant(lhs.value + rhs.value, lhs.grad.size());
  for (std::size_t i = 0; i < out.grad.size(); ++i)
    out.grad[i] = lhs.grad[i] + rhs.grad[i];
  return out;
}

// Add a real constant to an AD scalar.
auto operator+(const PressureADScalar &lhs, double rhs) -> PressureADScalar
{
  auto out = lhs;
  out.value += rhs;
  return out;
}

// Add an AD scalar to a real constant.
auto operator+(double lhs, const PressureADScalar &rhs) -> PressureADScalar
{
  return rhs + lhs;
}

// Subtract two AD scalars.
auto operator-(const PressureADScalar &lhs, const PressureADScalar &rhs) -> PressureADScalar
{
  auto out = make_ad_constant(lhs.value - rhs.value, lhs.grad.size());
  for (std::size_t i = 0; i < out.grad.size(); ++i)
    out.grad[i] = lhs.grad[i] - rhs.grad[i];
  return out;
}

// Subtract a real constant from an AD scalar.
auto operator-(const PressureADScalar &lhs, double rhs) -> PressureADScalar
{
  auto out = lhs;
  out.value -= rhs;
  return out;
}

// Subtract an AD scalar from a real constant.
auto operator-(double lhs, const PressureADScalar &rhs) -> PressureADScalar
{
  auto out = make_ad_constant_like(lhs, rhs) - rhs;
  return out;
}

// Apply unary minus to one AD scalar.
auto operator-(const PressureADScalar &arg) -> PressureADScalar
{
  auto out = make_ad_constant(-arg.value, arg.grad.size());
  for (std::size_t i = 0; i < out.grad.size(); ++i)
    out.grad[i] = -arg.grad[i];
  return out;
}

// Multiply two AD scalars.
auto operator*(const PressureADScalar &lhs, const PressureADScalar &rhs) -> PressureADScalar
{
  auto out = make_ad_constant(lhs.value * rhs.value, lhs.grad.size());
  for (std::size_t i = 0; i < out.grad.size(); ++i)
    out.grad[i] = lhs.grad[i] * rhs.value + rhs.grad[i] * lhs.value;
  return out;
}

// Multiply one AD scalar by a real constant.
auto operator*(const PressureADScalar &lhs, double rhs) -> PressureADScalar
{
  auto out = make_ad_constant(lhs.value * rhs, lhs.grad.size());
  for (std::size_t i = 0; i < out.grad.size(); ++i)
    out.grad[i] = lhs.grad[i] * rhs;
  return out;
}

// Multiply one real constant by an AD scalar.
auto operator*(double lhs, const PressureADScalar &rhs) -> PressureADScalar
{
  return rhs * lhs;
}

// Divide two AD scalars.
auto operator/(const PressureADScalar &lhs, const PressureADScalar &rhs) -> PressureADScalar
{
  const auto inv_rhs = 1.0 / rhs.value;
  auto out = make_ad_constant(lhs.value * inv_rhs, lhs.grad.size());
  for (std::size_t i = 0; i < out.grad.size(); ++i)
    out.grad[i] = (lhs.grad[i] * rhs.value - rhs.grad[i] * lhs.value) *
      (inv_rhs * inv_rhs);
  return out;
}

// Divide one AD scalar by a real constant.
auto operator/(const PressureADScalar &lhs, double rhs) -> PressureADScalar
{
  auto out = make_ad_constant(lhs.value / rhs, lhs.grad.size());
  for (std::size_t i = 0; i < out.grad.size(); ++i)
    out.grad[i] = lhs.grad[i] / rhs;
  return out;
}

// Divide one real constant by an AD scalar.
auto operator/(double lhs, const PressureADScalar &rhs) -> PressureADScalar
{
  return make_ad_constant_like(lhs, rhs) / rhs;
}

// Evaluate exp for one AD scalar argument.
auto ad_exp(const PressureADScalar &arg) -> PressureADScalar
{
  const auto value = std::exp(arg.value);
  auto out = make_ad_constant(value, arg.grad.size());
  for (std::size_t i = 0; i < out.grad.size(); ++i)
    out.grad[i] = value * arg.grad[i];
  return out;
}

// Evaluate log for one AD scalar argument.
auto ad_log(const PressureADScalar &arg) -> PressureADScalar
{
  auto out = make_ad_constant(std::log(arg.value), arg.grad.size());
  const auto inv_value = 1.0 / arg.value;
  for (std::size_t i = 0; i < out.grad.size(); ++i)
    out.grad[i] = arg.grad[i] * inv_value;
  return out;
}

// Evaluate sqrt for one AD scalar argument.
auto ad_sqrt(const PressureADScalar &arg) -> PressureADScalar
{
  const auto root = std::sqrt(arg.value);
  auto out = make_ad_constant(root, arg.grad.size());
  const auto factor = 0.5 / root;
  for (std::size_t i = 0; i < out.grad.size(); ++i)
    out.grad[i] = factor * arg.grad[i];
  return out;
}

// Raise one AD scalar to a small non-negative integer power.
auto ad_pow_int(const PressureADScalar &arg, int exponent) -> PressureADScalar
{
  if (exponent == 0)
    return make_ad_constant_like(1.0, arg);
  auto out = arg;
  for (int k = 1; k < exponent; ++k)
    out = out * arg;
  return out;
}

// Allocate one nested AD scalar initialized as a constant.
auto make_nested_constant(double value, std::size_t ngrad) -> FugacityNestedAD
{
  FugacityNestedAD out;
  out.value = make_ad_constant(value, ngrad);
  out.dx = make_ad_constant(0.0, ngrad);
  return out;
}

// Allocate one nested AD scalar initialized as one parameter variable.
auto make_nested_param_variable(double value, std::size_t ngrad,
  std::size_t param_index) -> FugacityNestedAD
{
  FugacityNestedAD out;
  out.value = make_ad_variable(value, ngrad, param_index);
  out.dx = make_ad_constant(0.0, ngrad);
  return out;
}

// Allocate one nested AD scalar initialized as one composition directional variable.
auto make_nested_x_variable(double value, std::size_t ngrad, bool active_x_direction) ->
  FugacityNestedAD
{
  FugacityNestedAD out;
  out.value = make_ad_constant(value, ngrad);
  out.dx = make_ad_constant(active_x_direction ? 1.0 : 0.0, ngrad);
  return out;
}

// Add two nested AD scalars.
auto operator+(const FugacityNestedAD &lhs, const FugacityNestedAD &rhs) ->
  FugacityNestedAD
{
  FugacityNestedAD out;
  out.value = lhs.value + rhs.value;
  out.dx = lhs.dx + rhs.dx;
  return out;
}

// Add one real constant to one nested AD scalar.
auto operator+(const FugacityNestedAD &lhs, double rhs) -> FugacityNestedAD
{
  auto out = lhs;
  out.value = out.value + rhs;
  return out;
}

// Add one nested AD scalar to one real constant.
auto operator+(double lhs, const FugacityNestedAD &rhs) -> FugacityNestedAD
{
  return rhs + lhs;
}

// Subtract two nested AD scalars.
auto operator-(const FugacityNestedAD &lhs, const FugacityNestedAD &rhs) ->
  FugacityNestedAD
{
  FugacityNestedAD out;
  out.value = lhs.value - rhs.value;
  out.dx = lhs.dx - rhs.dx;
  return out;
}

// Subtract one real constant from one nested AD scalar.
auto operator-(const FugacityNestedAD &lhs, double rhs) -> FugacityNestedAD
{
  auto out = lhs;
  out.value = out.value - rhs;
  return out;
}

// Subtract one nested AD scalar from one real constant.
auto operator-(double lhs, const FugacityNestedAD &rhs) -> FugacityNestedAD
{
  auto out = make_nested_constant(lhs, rhs.value.grad.size());
  out.value = out.value - rhs.value;
  out.dx = out.dx - rhs.dx;
  return out;
}

// Apply unary minus to one nested AD scalar.
auto operator-(const FugacityNestedAD &arg) -> FugacityNestedAD
{
  FugacityNestedAD out;
  out.value = -arg.value;
  out.dx = -arg.dx;
  return out;
}

// Multiply two nested AD scalars.
auto operator*(const FugacityNestedAD &lhs, const FugacityNestedAD &rhs) ->
  FugacityNestedAD
{
  FugacityNestedAD out;
  out.value = lhs.value * rhs.value;
  out.dx = lhs.value * rhs.dx + lhs.dx * rhs.value;
  return out;
}

// Multiply one nested AD scalar by one real constant.
auto operator*(const FugacityNestedAD &lhs, double rhs) -> FugacityNestedAD
{
  auto out = lhs;
  out.value = out.value * rhs;
  out.dx = out.dx * rhs;
  return out;
}

// Multiply one real constant by one nested AD scalar.
auto operator*(double lhs, const FugacityNestedAD &rhs) -> FugacityNestedAD
{
  return rhs * lhs;
}

// Divide two nested AD scalars.
auto operator/(const FugacityNestedAD &lhs, const FugacityNestedAD &rhs) ->
  FugacityNestedAD
{
  FugacityNestedAD out;
  out.value = lhs.value / rhs.value;
  const auto rhs_sq = rhs.value * rhs.value;
  out.dx = (lhs.dx * rhs.value - lhs.value * rhs.dx) / rhs_sq;
  return out;
}

// Divide one nested AD scalar by one real constant.
auto operator/(const FugacityNestedAD &lhs, double rhs) -> FugacityNestedAD
{
  auto out = lhs;
  out.value = out.value / rhs;
  out.dx = out.dx / rhs;
  return out;
}

// Divide one real constant by one nested AD scalar.
auto operator/(double lhs, const FugacityNestedAD &rhs) -> FugacityNestedAD
{
  return make_nested_constant(lhs, rhs.value.grad.size()) / rhs;
}

// Evaluate exp for one nested AD scalar argument.
auto ad_exp(const FugacityNestedAD &arg) -> FugacityNestedAD
{
  FugacityNestedAD out;
  out.value = ad_exp(arg.value);
  out.dx = out.value * arg.dx;
  return out;
}

// Evaluate log for one nested AD scalar argument.
auto ad_log(const FugacityNestedAD &arg) -> FugacityNestedAD
{
  FugacityNestedAD out;
  out.value = ad_log(arg.value);
  out.dx = arg.dx / arg.value;
  return out;
}

// Evaluate sqrt for one nested AD scalar argument.
auto ad_sqrt(const FugacityNestedAD &arg) -> FugacityNestedAD
{
  FugacityNestedAD out;
  out.value = ad_sqrt(arg.value);
  out.dx = arg.dx / (2.0 * out.value);
  return out;
}

// Raise one nested AD scalar to a small non-negative integer power.
auto ad_pow_int(const FugacityNestedAD &arg, int exponent) -> FugacityNestedAD
{
  if (exponent == 0)
    return make_nested_constant(1.0, arg.value.grad.size());
  auto out = arg;
  for (int k = 1; k < exponent; ++k)
    out = out * arg;
  return out;
}

// Map one (i,j) pair to the row-major kij slot used by param::kij.
auto kij_flat_index(std::size_t i, std::size_t j, std::size_t ncomp) -> std::size_t;

// Aggregate the fixed-state hc+disp Helmholtz and Z terms used by ln(phi) evaluation.
struct FugacityStage07CoreTerms
{
  FugacityNestedAD a_total;
  FugacityNestedAD z_total;
};

// Evaluate the stage-07 hc+disp base terms for one nested composition direction.
auto evaluate_stage07_core_terms(double T, double rho, const Vec<double> &x,
  const param &parameters, std::size_t active_x_index) -> FugacityStage07CoreTerms
{
  const auto ncomp = x.size();
  const auto ngrad = static_cast<std::size_t>(3U * ncomp + ncomp * ncomp);
  Vec<FugacityNestedAD> m_ad(ncomp);
  Vec<FugacityNestedAD> sigma_ad(ncomp);
  Vec<FugacityNestedAD> epsilon_ad(ncomp);
  Vec<FugacityNestedAD> kij_ad(ncomp * ncomp);
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    m_ad[i] = make_nested_param_variable(parameters.m[i], ngrad, i);
    sigma_ad[i] = make_nested_param_variable(parameters.sigma[i], ngrad, ncomp + i);
    epsilon_ad[i] = make_nested_param_variable(parameters.epsilon[i], ngrad,
      2U * ncomp + i);
  }
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    for (std::size_t j = 0; j < ncomp; ++j)
    {
      const auto flat = kij_flat_index(i, j, ncomp);
      kij_ad[flat] = make_nested_param_variable(parameters.kij[flat], ngrad,
        3U * ncomp + flat);
    }
  }

  // Build one nested composition vector with one active directional derivative.
  Vec<FugacityNestedAD> x_ad(ncomp);
  for (std::size_t i = 0; i < ncomp; ++i)
    x_ad[i] = make_nested_x_variable(x[i], ngrad, i == active_x_index);

  // Evaluate hard-chain segment diameters with the same charge rule used in production.
  Vec<FugacityNestedAD> d_ad(ncomp);
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    const auto charged = (!parameters.charge.empty()) && (parameters.charge[i] != 0);
    if (charged)
    {
      d_ad[i] = sigma_ad[i] * (1.0 - 0.12);
      continue;
    }
    d_ad[i] = sigma_ad[i] * (1.0 - 0.12 * ad_exp((-3.0 / T) * epsilon_ad[i]));
  }

  // Assemble zeta moments and m_avg used by hc and disp contributions.
  const auto num_den_local = rho * n_av / 1.e30;
  Vec<FugacityNestedAD> zeta(4, make_nested_constant(0.0, ngrad));
  auto m_avg_ad = make_nested_constant(0.0, ngrad);
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    m_avg_ad = m_avg_ad + x_ad[i] * m_ad[i];
    zeta[0] = zeta[0] + (pi / 6.0) * num_den_local * x_ad[i] * m_ad[i];
    zeta[1] = zeta[1] + (pi / 6.0) * num_den_local * x_ad[i] * m_ad[i] * d_ad[i];
    zeta[2] = zeta[2] + (pi / 6.0) * num_den_local * x_ad[i] * m_ad[i] *
      ad_pow_int(d_ad[i], 2);
    zeta[3] = zeta[3] + (pi / 6.0) * num_den_local * x_ad[i] * m_ad[i] *
      ad_pow_int(d_ad[i], 3);
  }

  // Build ghs(ii), Dghs(ii), Z_hc and a_hc using the same algebraic identities.
  const auto inv1mz3 = 1.0 / (1.0 - zeta[3]);
  const auto zhs_ad = zeta[3] * inv1mz3 +
    (3.0 * zeta[1] / zeta[0]) * zeta[2] * ad_pow_int(inv1mz3, 2) +
    (ad_pow_int(zeta[2], 3) / zeta[0]) * (3.0 - zeta[3]) *
    ad_pow_int(inv1mz3, 3);
  auto hc_summation = make_nested_constant(0.0, ngrad);
  auto hc_log_summation = make_nested_constant(0.0, ngrad);
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    const auto d_ii = d_ad[i] / 2.0;
    const auto ghs_ii = inv1mz3 + d_ii * (3.0 * zeta[2] * ad_pow_int(inv1mz3, 2)) +
      ad_pow_int(d_ii, 2) * (2.0 * ad_pow_int(zeta[2], 2) *
      ad_pow_int(inv1mz3, 3));
    const auto dghs_ii = zeta[3] * ad_pow_int(inv1mz3, 2) +
      d_ii * (3.0 * zeta[2] * ad_pow_int(inv1mz3, 2) + 6.0 * zeta[2] * zeta[3] *
      ad_pow_int(inv1mz3, 3)) +
      ad_pow_int(d_ii, 2) * (4.0 * ad_pow_int(zeta[2], 2) *
      ad_pow_int(inv1mz3, 3) + 6.0 * ad_pow_int(zeta[2], 2) * zeta[3] *
      ad_pow_int(inv1mz3, 4));
    hc_summation = hc_summation + x_ad[i] * (m_ad[i] - 1.0) * dghs_ii / ghs_ii;
    hc_log_summation = hc_log_summation + x_ad[i] * (m_ad[i] - 1.0) *
      ad_log(ghs_ii);
  }
  const auto z_hc_ad = m_avg_ad * zhs_ad - hc_summation;

  const auto zeta2_cu = ad_pow_int(zeta[2], 3);
  const auto a_hs_ad = (1.0 / zeta[0]) *
    (3.0 * zeta[1] * zeta[2] * inv1mz3 +
    zeta2_cu / (zeta[3] * ad_pow_int(1.0 - zeta[3], 2)) +
    (zeta2_cu / ad_pow_int(zeta[3], 2) - zeta[0]) * ad_log(1.0 - zeta[3]));
  const auto a_hc_ad = m_avg_ad * a_hs_ad - hc_log_summation;

  // Build dispersion moments, I-polynomials and C1/C2 factors for Z_disp and a_disp.
  auto m2es3_ad = make_nested_constant(0.0, ngrad);
  auto m2e2s3_ad = make_nested_constant(0.0, ngrad);
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    for (std::size_t j = 0; j < ncomp; ++j)
    {
      const auto flat = kij_flat_index(i, j, ncomp);
      const auto sigma_ij = 0.5 * (sigma_ad[i] + sigma_ad[j]);
      auto epsilon_ij = ad_sqrt(epsilon_ad[i] * epsilon_ad[j]) *
        (1.0 - kij_ad[flat]);
      if (!parameters.charge.empty() &&
          (parameters.charge[i] * parameters.charge[j] > 0))
      {
        epsilon_ij = make_nested_constant(0.0, ngrad);
      }
      const auto pair_factor = x_ad[i] * x_ad[j] * m_ad[i] * m_ad[j] *
        ad_pow_int(sigma_ij, 3);
      m2es3_ad = m2es3_ad + pair_factor * (epsilon_ij / T);
      m2e2s3_ad = m2e2s3_ad + pair_factor * ad_pow_int(epsilon_ij / T, 2);
    }
  }

  Vec<FugacityNestedAD> a_poly(7, make_nested_constant(0.0, ngrad));
  Vec<FugacityNestedAD> b_poly(7, make_nested_constant(0.0, ngrad));
  const auto m1_over_m = (m_avg_ad - 1.0) / m_avg_ad;
  const auto m2_over_m = (m_avg_ad - 2.0) / m_avg_ad;
  for (int p = 0; p < 7; ++p)
  {
    a_poly[p] = a0[p] + m1_over_m * a1[p] + m1_over_m * m2_over_m * a2[p];
    b_poly[p] = b0[p] + m1_over_m * b1[p] + m1_over_m * m2_over_m * b2[p];
  }

  auto I1_ad = make_nested_constant(0.0, ngrad);
  auto I2_ad = make_nested_constant(0.0, ngrad);
  auto DI1_ad = make_nested_constant(0.0, ngrad);
  auto DI2_ad = make_nested_constant(0.0, ngrad);
  auto eta_pow = make_nested_constant(1.0, ngrad);
  for (int p = 0; p < 7; ++p)
  {
    I1_ad = I1_ad + a_poly[p] * eta_pow;
    I2_ad = I2_ad + b_poly[p] * eta_pow;
    DI1_ad = DI1_ad + a_poly[p] * (p + 1.0) * eta_pow;
    DI2_ad = DI2_ad + b_poly[p] * (p + 1.0) * eta_pow;
    eta_pow = eta_pow * zeta[3];
  }

  const auto eta = zeta[3];
  const auto eta2 = ad_pow_int(eta, 2);
  const auto eta3 = ad_pow_int(eta, 3);
  const auto eta4 = ad_pow_int(eta, 4);
  const auto inv1meta = 1.0 / (1.0 - eta);
  const auto inv2meta = 1.0 / (2.0 - eta);
  const auto c1_denom = 1.0 + m_avg_ad * (8.0 * eta - 2.0 * eta2) *
    ad_pow_int(inv1meta, 4) + (1.0 - m_avg_ad) * (20.0 * eta - 27.0 * eta2 +
    12.0 * eta3 - 2.0 * eta4) * ad_pow_int(inv1meta * inv2meta, 2);
  const auto C1_ad = 1.0 / c1_denom;
  const auto C2_ad = -ad_pow_int(C1_ad, 2) *
    (m_avg_ad * (-4.0 * eta2 + 20.0 * eta + 8.0) * ad_pow_int(inv1meta, 5) +
    (1.0 - m_avg_ad) * (2.0 * eta3 + 12.0 * eta2 - 48.0 * eta + 40.0) *
    ad_pow_int(inv1meta * inv2meta, 3));

  const auto z_disp_ad = -2.0 * pi * num_den_local * DI1_ad * m2es3_ad -
    pi * num_den_local * m_avg_ad * (C1_ad * DI2_ad + C2_ad * eta * I2_ad) *
    m2e2s3_ad;
  const auto a_disp_ad = -2.0 * pi * num_den_local * I1_ad * m2es3_ad -
    pi * num_den_local * m_avg_ad * C1_ad * I2_ad * m2e2s3_ad;

  FugacityStage07CoreTerms out;
  out.a_total = a_hc_ad + a_disp_ad;
  out.z_total = 1.0 + z_hc_ad + z_disp_ad;
  return out;
}

// Map one (i,j) pair to the row-major kij slot used by param::kij.
auto kij_flat_index(std::size_t i, std::size_t j, std::size_t ncomp) -> std::size_t
{
  return j + ncomp * i;
}
}

// Compute stage-06 fixed-state pressure derivatives with strict analytical propagation.
auto evaluate_pressure_parameter_derivatives_analytic(
  PressureParameterDerivativesResult &out_result, double T, double rho,
  const Vec<double> &x, const param &parameters) -> bool
{
  out_result = PressureParameterDerivativesResult{};
  const auto ncomp = x.size();
  if ((ncomp == 0U) || (rho <= 0.0) || (T <= 0.0))
  {
    out_result.status = "invalid_state";
    return false;
  }
  if ((parameters.m.size() != ncomp) || (parameters.sigma.size() != ncomp) ||
      (parameters.epsilon.size() != ncomp) ||
      (parameters.kij.size() != (ncomp * ncomp)))
  {
    out_result.status = "parameter_size_mismatch";
    return false;
  }
  if (!parameters.eassoc.empty() || !parameters.kappa.empty())
  {
    out_result.status = "association_not_supported_in_stage06";
    return false;
  }
  if (!parameters.charge.empty() && (parameters.charge.size() != ncomp))
  {
    out_result.status = "charge_size_mismatch";
    return false;
  }

  // Build one packed AD vector [m | sigma | epsilon | kij] for all components.
  const auto ngrad = static_cast<std::size_t>(3U * ncomp + ncomp * ncomp);
  Vec<PressureADScalar> m_ad(ncomp);
  Vec<PressureADScalar> sigma_ad(ncomp);
  Vec<PressureADScalar> epsilon_ad(ncomp);
  Vec<PressureADScalar> kij_ad(ncomp * ncomp);
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    m_ad[i] = make_ad_variable(parameters.m[i], ngrad, i);
    sigma_ad[i] = make_ad_variable(parameters.sigma[i], ngrad, ncomp + i);
    epsilon_ad[i] = make_ad_variable(parameters.epsilon[i], ngrad, 2U * ncomp + i);
  }
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    for (std::size_t j = 0; j < ncomp; ++j)
    {
      const auto flat = kij_flat_index(i, j, ncomp);
      kij_ad[flat] = make_ad_variable(parameters.kij[flat], ngrad,
        3U * ncomp + flat);
    }
  }

  // Evaluate the hard-chain segment diameters exactly as in the production route.
  Vec<PressureADScalar> d_ad(ncomp);
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    const auto charged = (!parameters.charge.empty()) && (parameters.charge[i] != 0);
    if (charged)
    {
      d_ad[i] = sigma_ad[i] * (1.0 - 0.12);
      continue;
    }
    const auto expo = ad_exp((-3.0 / T) * epsilon_ad[i]);
    d_ad[i] = sigma_ad[i] * (1.0 - 0.12 * expo);
  }

  // Build zeta moments and the average segment number for the fixed composition.
  const auto num_den_local = rho * n_av / 1.e30;
  Vec<PressureADScalar> zeta(4, make_ad_constant(0.0, ngrad));
  auto m_avg_ad = make_ad_constant(0.0, ngrad);
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    m_avg_ad = m_avg_ad + x[i] * m_ad[i];
    zeta[0] = zeta[0] + (pi / 6.0) * num_den_local * x[i] * m_ad[i];
    zeta[1] = zeta[1] + (pi / 6.0) * num_den_local * x[i] * m_ad[i] * d_ad[i];
    zeta[2] = zeta[2] + (pi / 6.0) * num_den_local * x[i] * m_ad[i] *
      ad_pow_int(d_ad[i], 2);
    zeta[3] = zeta[3] + (pi / 6.0) * num_den_local * x[i] * m_ad[i] *
      ad_pow_int(d_ad[i], 3);
  }

  // Evaluate the hard-sphere contribution of Z from the same algebra used in hardChain().
  const auto z3 = zeta[3];
  const auto inv1mz3 = 1.0 / (1.0 - z3);
  const auto zhs_aux = z3 * inv1mz3;
  const auto zhs_aux21 = 3.0 * zeta[1] / zeta[0];
  const auto zhs_aux22 = zeta[2] * ad_pow_int(inv1mz3, 2);
  const auto zhs_aux31 = ad_pow_int(zeta[2], 3) / zeta[0];
  const auto zhs_aux32 = (3.0 - z3) * ad_pow_int(inv1mz3, 3);
  const auto zhs_ad = zhs_aux + zhs_aux21 * zhs_aux22 + zhs_aux31 * zhs_aux32;

  // Evaluate ghs(ii) and Dghs(ii) for the hard-chain correction term in Z_hc.
  auto hc_summation = make_ad_constant(0.0, ngrad);
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    const auto d_ii = d_ad[i] / 2.0;
    const auto ghs_ii = inv1mz3 +
      d_ii * (3.0 * zeta[2] * ad_pow_int(inv1mz3, 2)) +
      ad_pow_int(d_ii, 2) *
      (2.0 * ad_pow_int(zeta[2], 2) * ad_pow_int(inv1mz3, 3));
    const auto dghs_aux = z3 * ad_pow_int(inv1mz3, 2);
    const auto dghs_aux22 = 3.0 * zeta[2] * ad_pow_int(inv1mz3, 2) +
      6.0 * zeta[2] * z3 * ad_pow_int(inv1mz3, 3);
    const auto dghs_aux32 = 4.0 * ad_pow_int(zeta[2], 2) *
      ad_pow_int(inv1mz3, 3) + 6.0 * ad_pow_int(zeta[2], 2) * z3 *
      ad_pow_int(inv1mz3, 4);
    const auto dghs_ii = dghs_aux + d_ii * dghs_aux22 + ad_pow_int(d_ii, 2) *
      dghs_aux32;
    hc_summation = hc_summation +
      x[i] * (m_ad[i] - 1.0) * dghs_ii / ghs_ii;
  }
  const auto z_hc_ad = m_avg_ad * zhs_ad - hc_summation;

  // Evaluate the dispersion m2-epsilon-sigma moments and pair rules exactly.
  auto m2es3_ad = make_ad_constant(0.0, ngrad);
  auto m2e2s3_ad = make_ad_constant(0.0, ngrad);
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    for (std::size_t j = 0; j < ncomp; ++j)
    {
      const auto flat = kij_flat_index(i, j, ncomp);
      const auto sigma_ij_ad = 0.5 * (sigma_ad[i] + sigma_ad[j]);
      auto epsilon_ij_ad = ad_sqrt(epsilon_ad[i] * epsilon_ad[j]) *
        (1.0 - kij_ad[flat]);
      if (!parameters.charge.empty() &&
          (parameters.charge[i] * parameters.charge[j] > 0))
      {
        epsilon_ij_ad = make_ad_constant(0.0, ngrad);
      }
      const auto pair_factor = x[i] * x[j] * m_ad[i] * m_ad[j] *
        ad_pow_int(sigma_ij_ad, 3);
      m2es3_ad = m2es3_ad + pair_factor * (epsilon_ij_ad / T);
      m2e2s3_ad = m2e2s3_ad + pair_factor *
        ad_pow_int(epsilon_ij_ad / T, 2);
    }
  }

  // Evaluate I1, I2, DI1 and DI2 polynomials used by the dispersion Z term.
  Vec<PressureADScalar> a_poly(7, make_ad_constant(0.0, ngrad));
  Vec<PressureADScalar> b_poly(7, make_ad_constant(0.0, ngrad));
  const auto m1_over_m = (m_avg_ad - 1.0) / m_avg_ad;
  const auto m2_over_m = (m_avg_ad - 2.0) / m_avg_ad;
  for (int p = 0; p < 7; ++p)
  {
    a_poly[p] = a0[p] + m1_over_m * a1[p] + m1_over_m * m2_over_m * a2[p];
    b_poly[p] = b0[p] + m1_over_m * b1[p] + m1_over_m * m2_over_m * b2[p];
  }
  auto I1_ad = make_ad_constant(0.0, ngrad);
  auto I2_ad = make_ad_constant(0.0, ngrad);
  auto DI1_ad = make_ad_constant(0.0, ngrad);
  auto DI2_ad = make_ad_constant(0.0, ngrad);
  auto eta_pow = make_ad_constant(1.0, ngrad);
  for (int p = 0; p < 7; ++p)
  {
    I1_ad = I1_ad + a_poly[p] * eta_pow;
    I2_ad = I2_ad + b_poly[p] * eta_pow;
    DI1_ad = DI1_ad + a_poly[p] * (p + 1.0) * eta_pow;
    DI2_ad = DI2_ad + b_poly[p] * (p + 1.0) * eta_pow;
    eta_pow = eta_pow * zeta[3];
  }

  // Evaluate C1 and C2 from eta and m_avg in the same closed-form equations.
  const auto eta = zeta[3];
  const auto eta2 = ad_pow_int(eta, 2);
  const auto eta3 = ad_pow_int(eta, 3);
  const auto eta4 = ad_pow_int(eta, 4);
  const auto inv1meta = 1.0 / (1.0 - eta);
  const auto inv2meta = 1.0 / (2.0 - eta);
  const auto c1_denom = 1.0 + m_avg_ad * (8.0 * eta - 2.0 * eta2) *
    ad_pow_int(inv1meta, 4) + (1.0 - m_avg_ad) *
    (20.0 * eta - 27.0 * eta2 + 12.0 * eta3 - 2.0 * eta4) *
    ad_pow_int(inv1meta * inv2meta, 2);
  const auto C1_ad = 1.0 / c1_denom;
  const auto C2_ad = -ad_pow_int(C1_ad, 2) *
    (m_avg_ad * (-4.0 * eta2 + 20.0 * eta + 8.0) * ad_pow_int(inv1meta, 5) +
     (1.0 - m_avg_ad) * (2.0 * eta3 + 12.0 * eta2 - 48.0 * eta + 40.0) *
     ad_pow_int(inv1meta * inv2meta, 3));

  // Assemble Zdisp and the final pressure from the same fixed-state pressure identity.
  const auto z_disp_ad = -2.0 * pi * num_den_local * DI1_ad * m2es3_ad -
    pi * num_den_local * m_avg_ad * (C1_ad * DI2_ad + C2_ad * eta * I2_ad) *
    m2e2s3_ad;
  const auto z_total_ad = 1.0 + z_hc_ad + z_disp_ad;
  const auto pressure_ad = z_total_ad * (kb * T * num_den_local * 1.e30);

  // Export analytical derivative blocks in the deterministic [m|sigma|epsilon|kij] layout.
  out_result.valid = true;
  out_result.status = "ok";
  out_result.pressure_pa = pressure_ad.value;
  out_result.dP_dm.assign(ncomp, 0.0);
  out_result.dP_dsigma.assign(ncomp, 0.0);
  out_result.dP_depsilon.assign(ncomp, 0.0);
  out_result.dP_dkij.assign(ncomp * ncomp, 0.0);
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    out_result.dP_dm[i] = pressure_ad.grad[i];
    out_result.dP_dsigma[i] = pressure_ad.grad[ncomp + i];
    out_result.dP_depsilon[i] = pressure_ad.grad[2U * ncomp + i];
  }
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    for (std::size_t j = 0; j < ncomp; ++j)
    {
      const auto flat = kij_flat_index(i, j, ncomp);
      out_result.dP_dkij[flat] = pressure_ad.grad[3U * ncomp + flat];
    }
  }
  return true;
}

// Compute stage-07 fixed-state ln(phi) derivatives for all components.
auto evaluate_fugacity_parameter_derivatives_analytic(
  FugacityParameterDerivativesResult &out_result, double T, double rho,
  const Vec<double> &x, const param &parameters) -> bool
{
  out_result = FugacityParameterDerivativesResult{};
  const auto ncomp = x.size();
  if ((ncomp == 0U) || (T <= 0.0) || (rho <= 0.0))
  {
    out_result.status = "invalid_state";
    return false;
  }
  if ((parameters.m.size() != ncomp) || (parameters.sigma.size() != ncomp) ||
      (parameters.epsilon.size() != ncomp) ||
      (parameters.kij.size() != (ncomp * ncomp)))
  {
    out_result.status = "parameter_size_mismatch";
    return false;
  }
  // Keep stage-07 scope aligned to the non-associating/non-ionic oil cases.
  if (!parameters.eassoc.empty() || !parameters.kappa.empty())
  {
    out_result.status = "association_not_supported_in_stage07";
    return false;
  }
  if (!parameters.charge.empty())
  {
    if (parameters.charge.size() != ncomp)
    {
      out_result.status = "charge_size_mismatch";
      return false;
    }
    for (std::size_t i = 0; i < ncomp; ++i)
    {
      if (parameters.charge[i] != 0.0)
      {
        out_result.status = "ionic_not_supported_in_stage07";
        return false;
      }
    }
  }

  // Preserve the production ln(phi) values and export analytical derivatives from AD core terms.
  auto base_params = parameters;
  auto x_work = x;
  pcsaftProp base_props;
  pcsaft_T_rho(base_props, T, rho, x_work, base_params);
  out_result.lnphi = base_props.ln_fugacity_coefficients;
  out_result.dlnphi_dm.assign(ncomp * ncomp, 0.0);
  out_result.dlnphi_dsigma.assign(ncomp * ncomp, 0.0);
  out_result.dlnphi_depsilon.assign(ncomp * ncomp, 0.0);
  out_result.dlnphi_dkij.assign(ncomp * (ncomp * ncomp), 0.0);

  // Compute dA/dx_j and its parameter gradients with nested AD directional sweeps.
  Vec<PressureADScalar> dA_dx_param(ncomp);
  PressureADScalar a_total_param;
  PressureADScalar z_total_param;
  for (std::size_t active_x = 0; active_x < ncomp; ++active_x)
  {
    const auto core_terms = evaluate_stage07_core_terms(T, rho, x, parameters, active_x);
    dA_dx_param[active_x] = core_terms.a_total.dx;
    if (active_x == 0U)
    {
      a_total_param = core_terms.a_total.value;
      z_total_param = core_terms.z_total.value;
    }
  }

  // Assemble mu_i = a + Z + dA/dx_i - sum_j x_j dA/dx_j, then lnphi_i = mu_i - ln(Z).
  auto sum_x_dA_dx = make_ad_constant(0.0, z_total_param.grad.size());
  for (std::size_t j = 0; j < ncomp; ++j)
    sum_x_dA_dx = sum_x_dA_dx + x[j] * dA_dx_param[j];
  const auto log_z_total = ad_log(z_total_param);
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    const auto mu_i = a_total_param + z_total_param + dA_dx_param[i] - sum_x_dA_dx;
    const auto lnphi_i = mu_i - log_z_total;
    for (std::size_t k = 0; k < ncomp; ++k)
    {
      out_result.dlnphi_dm[i * ncomp + k] = lnphi_i.grad[k];
      out_result.dlnphi_dsigma[i * ncomp + k] = lnphi_i.grad[ncomp + k];
      out_result.dlnphi_depsilon[i * ncomp + k] = lnphi_i.grad[2U * ncomp + k];
    }
    for (std::size_t flat = 0; flat < ncomp * ncomp; ++flat)
      out_result.dlnphi_dkij[i * (ncomp * ncomp) + flat] =
        lnphi_i.grad[3U * ncomp + flat];
  }

  out_result.valid = true;
  out_result.status = "ok";
  return true;
}

auto pcsaft_T_rho(pcsaftProp &Results, double T, double rho, 
  Vec<double> &x, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void 
{
  // Input 
  //     T: Temperature (K) 
  //     rho: density (mol/m³)  
  //     x: mole fractions of species (vector)
  //     parameters: struct containing parameters of PC-SAFT 
  //
  //
  // Output
  //     Results: Struct containing all thermodynamic properties
  //
  // --------------------------------------------------------------------------------  

  auto ncomp = x.size(); // number of components

  if (Results.ln_fugacity_coefficients.size() != ncomp) resizing_vectors(Results,ncomp);
  
  #ifdef SigmaAsFuncOfTemp
    ncompChangingSigma = SigmaComponents.size();
    if (ncompChangingSigma > 0)
    {
      if (ncompChangingSigma0 < ncompChangingSigma)
      {
        ncompChangingSigma0 = ncompChangingSigma;
        idxChangingSigma.resize(ncompChangingSigma);
        for (auto i = 0; i < ncomp; i++) sigma0[i] = sigma(i);
      }
      sigma_function_of_T(ncompChangingSigma,T,SigmaComponents,sigma0,
        sigmaNew,sigmaNewT,sigmaNewTT);
      for (auto i = 0; i < ncompChangingSigma; i++)
      {
        sigma(SigmaComponents[i].second) = sigmaNew[SigmaComponents[i].second];
        idxChangingSigma[i] = SigmaComponents[i].second;
      }
    }
  #endif
  hardChain(T,rho,x,parameters,ncomp,ncompChangingSigma); 
  dispersion(T,rho,x,parameters,ncomp,ncompChangingSigma,kij_function_of_T,components);
  association(T,rho,x,parameters,ncomp,ncompChangingSigma); 

  // The ePC-SAFT pressure needs the ionic term to be calculated
  static double P_for_dielec_const_calculation;
  //P_for_dielec_const_calculation = (1.0 + hc.Z + disp.Z + assoc.Z)*kb*T*num_den*1.e30; // pressure without the ionic term;
  P_for_dielec_const_calculation = 100000.; //Pa, as stated by Held, C., Cameretti, L. F., & Sadowski, G. (2008) and cited by pabsch et al (2020) 
  ionic(T,rho,x,parameters,ncomp,P_for_dielec_const_calculation);
  
  // Calculate Z and its derivatives
  static double Zid = 1., ZidD, ZidDD, ZidDDD, ZidT, ZidTT;
  ZidD = ZidDD = ZidDDD = ZidT = ZidTT = 0.;
  Results.Z = Zid + hc.Z + disp.Z + assoc.Z + ion.Z; // // EQ. A24
  //Results.Z = assoc.Z; return;
  for (auto j = 0; j < ncomp; j++) Results.Zxj[j] = hc.Zx[j] + disp.Zx[j] + assoc.Zx[j] + ion.Zx[j];
  //for (auto j = 0; j < ncomp; j++) Results.Zxj[j] = ion.Zx[j]; return;
  Results.ZD = ZidD + hc.ZD + disp.ZD + assoc.ZD + ion.ZD; // derivative of Z wrt rho
  Results.ZDD = ZidDD + hc.ZDD + disp.ZDD + assoc.ZDD + ion.ZDD; // second derivative of Z wrt rho
  Results.ZDDD = ZidDDD + hc.ZDDD + disp.ZDDD + assoc.ZDDD + ion.ZDDD; // third derivative of Z wrt rho
  Results.ZT = ZidT + hc.ZT + disp.ZT + assoc.ZT+ ion.ZT; // derivative of Z wrt T
  Results.ZTT = ZidTT + hc.ZTT + disp.ZTT + assoc.ZTT + ion.ZTT; // second derivative of Z wrt T

  //Results.testVecDeriv = Results.Zxj;
  //Results.testVec[0] = Results.Z;   

  // Calculate pressure and its derivatives
  auto aux = kb*T*num_den*1.e30;
  Results.P = Results.Z*aux; // Pa, EQ. A23 
  for (auto j = 0; j < ncomp; j++) Results.Pxj[j] = Results.Zxj[j]*aux; // derivative of P wrt molar fractions
  Results.PD = Results.P*(Results.ZD/Results.Z + num_denD/num_den); // derivative of P wrt rho (Pa * m³ / mol)
  Results.PDD = Results.P*(Results.ZDD/Results.Z+2.*Results.ZD/Results.Z*num_denD/num_den+num_denDD/num_den); // second derivative of P wrt rho (Pa * m⁶ / mol²)
  Results.PDDD = Results.P*(Results.ZDDD/Results.Z+3.*Results.ZDD/Results.Z*num_denD/num_den+3.*Results.ZD/Results.Z*num_denDD/num_den+num_denDDD/num_den); // third derivative of P wrt rho (Pa * m⁶ / mol²)
  Results.PT = Results.P*(Results.ZT/Results.Z + 1./T);  // derivative of P wrt T  (Pa / K)
  Results.PTT = Results.P*(Results.ZTT/Results.Z+2.*Results.ZT/Results.Z/T);  // second derivative of P wrt T (Pa / K / K)  

  //Results.testVecDeriv = Results.Pxj;
  //Results.testVec[0] = Results.P;   
  //Results.mu = assoc.mu;
  //return;

  // Density bracketing also evaluates spinodal states, where implicit pressure derivatives can be undefined.
  const bool valid_pd = std::isfinite(Results.PD) && Results.PD != 0.0;
  const double undefined_derivative = std::numeric_limits<double>::quiet_NaN();
  for (auto i = 0; i < ncomp; i++) 
  { 
    Results.mu[i] = hc.mu[i] + disp.mu[i] + assoc.mu[i] + ion.mu[i]; // Chemical Potential of component i in the phase (dimensionless)
    Dmu_Drho[i] = hc.muD[i] + disp.muD[i] + assoc.muD[i] + ion.muD[i];
    Dmu_DT[i] = hc.muT[i] + disp.muT[i] + assoc.muT[i] + ion.muT[i];
    Results.ln_fugacity_coefficients[i] = Results.mu[i] - log(Results.Z); // EQ. A32 , ln(phi) of component i in the phase (dimensionless)
    Results.D_ln_fugacity_coefficients_Drho[i] = Dmu_Drho[i] - 1./Results.Z*Results.ZD;
    Results.D_ln_fugacity_coefficients_DT[i] = Dmu_DT[i] - 1./Results.Z*Results.ZT;
    Results.D_ln_fugacity_coefficients_DP[i] = valid_pd ?
      Results.D_ln_fugacity_coefficients_Drho[i]/Results.PD : undefined_derivative;
    for (auto j = 0; j < ncomp; j++)  Results.D_ln_fugacity_coefficients_Dxj[j+ncomp*i] = mu_hcDxj(i,j)+mu_dispDxj(i,j)+mu_assocDxj(i,j)+mu_ionDxj(i,j)-Results.Zxj[j]/Results.Z;
    Results.ln_fugacity[i] = Results.ln_fugacity_coefficients[i]+std::log(Results.P)+std::log(x[i]);
    for (auto j = 0; j < ncomp; j++) Results.D_ln_fugacity_Dxj[j+ncomp*i] = Results.D_ln_fugacity_coefficients_Dxj[j+ncomp*i] + ((i==j)?1.:0.)/x[i] + 
      Results.Pxj[j]/Results.P; // this is the derivative of ln of fugacity wrt MOLAR FRACTION at constant TEMPERATURE, MOLAR DENSITY, AND MOLAR FRACTION OF THE OTHER COMPONENTS
  }

  //Results.testVecDeriv = Results.D_ln_fugacity_coefficients_Dxj;
  //Results.testVecDeriv = Results.D_ln_fugacity_coefficients_Drho;
  //Results.testVecDeriv = Results.D_ln_fugacity_coefficients_DT;
  //Results.testVecDeriv = Results.D_ln_fugacity_coefficients_DP;
  //Results.testVec =  Results.ln_fugacity_coefficients;   

  // End calculating ln of fugacity coefficients and Chemical Potential   

  // Calculating Residual Gibbs Free energy and Residual Helmholtz Free energy
  Results.Ares = hc.a + disp.a + assoc.a + ion.a; // EQ. A3 , Residual Helmholtz Free energy (dimensionless)
  Results.AresT = hc.aT + disp.aT + assoc.aT + ion.aT; // Derivative of Ares wrt Temperature (1/K)
  Results.AresD = hc.aD + disp.aD + assoc.aD + ion.aD; // Derivative of Ares wrt density (m³/mol)
  Results.AresTT = hc.aTT + disp.aTT + assoc.aTT + ion.aTT; // second derivative of Ares wrt Temperature (1/K/K)
  Results.Hres  = (-T*Results.AresT + Results.Z - 1)*kb*n_av*T; // EQ. A46 , Residual Enthalpy (J/mol)
  Results.Cvres = (-2*Results.AresT-T*Results.AresTT)*kb*n_av*T; // Isochoric heat capacity (J/mol/K)
  // Leave pressure-dependent properties undefined when the pressure derivative is singular.
  Results.kappaT = valid_pd ? 1./rho/Results.PD : undefined_derivative; // Isothermal compressibility (m²/N)
  Results.alpha = valid_pd ? 1./rho*(Results.PT/Results.PD) : undefined_derivative; // Isobaric expansivity (1/K)
  Results.Cpres = valid_pd ?
    Results.Cvres - kb*n_av + T*Results.alpha*Results.alpha/Results.kappaT/rho : undefined_derivative; // Isobaric heat capacity (J/mol/K)
  Results.Gres = (Results.Ares + (Results.Z - 1.) - log(Results.Z))*kb*n_av*T; // EQ. A50, Residual Gibbs Free energy (J/mol)  
  Results.GresD = (Results.AresD + Results.ZD - Results.ZD/Results.Z)*kb*n_av*T; // Derivative of Residual Gibbs Free energy wrt density (J*m³/mol²)  

  /*int nnn = ncomp;
  Vec<double> veccT(nnn);
  for (auto i = 0; i < nnn; i++) {veccT[i] = Dmu_DT[i];}
  printMatrixAs1DVector(veccT,nnn,1);*/


  //Results.testVec[0] = Results.Gres;
  //Results.testVecDeriv[0] = Results.GresD;
}


auto ionic(double T, double rho, 
  Vec<double> &x, param &parameters, int ncomp, double P) -> void
{
  ion.setElementsZero();
  std::fill(mu_ionDxj.begin(), mu_ionDxj.end(), 0.);

  static Vec<double> a_ionDx;
  static Vec<double> a_ionDx_dh;
  static Vec<double> a_ionDxD;
  static Vec<double> a_ionDxT;
  static Vec<double> a_ionWeightedD2x;
  static Vec<double> dielecConstDxjT_local;
  static Vec<double> born_direct;
  static Vec<double> born_directT;
  static Vec<double> chiD_over_kappaD;
  static Vec<double> chiD_over_kappaD_T;
  static Vec<double> eps_ratio;
  static Vec<double> eps_ratioT;
  static Vec<double> z2_formal;
  static Vec<double> alpha_x_local;
  static Vec<double> F_Dx_local;
  static Vec<double> F_x_local;
  static Vec<double> F_xD_local;

  // Reuse storage for the ionic diameters and their temperature derivatives in SI units.
  static Vec<double> d_aux, dDT_aux, dDTT_aux;
  if (a_ionDx.size() != static_cast<size_t>(ncomp))
  {
    a_ionDx.resize(ncomp);
    a_ionDx_dh.resize(ncomp);
    a_ionDxD.resize(ncomp);
    a_ionDxT.resize(ncomp);
    a_ionWeightedD2x.resize(ncomp);
    dielecConstDxjT_local.resize(ncomp);
    born_direct.resize(ncomp);
    born_directT.resize(ncomp);
    chiD_over_kappaD.resize(ncomp);
    chiD_over_kappaD_T.resize(ncomp);
    eps_ratio.resize(ncomp);
    eps_ratioT.resize(ncomp);
    z2_formal.resize(ncomp);
    alpha_x_local.resize(ncomp);
    F_Dx_local.resize(ncomp);
    F_x_local.resize(ncomp);
    F_xD_local.resize(ncomp);
    d_aux.resize(ncomp);
    dDT_aux.resize(ncomp);
    dDTT_aux.resize(ncomp);
  }

  const auto ionic_model = parameters.ionic_model;
  const auto use_born_term = (ionic_model == IonicModel::DebyeHuckelBorn);

  if ((!parameters.charge.empty()) && (!parameters.dielec_const.empty())) 
  {
    static double dielecConst, dielecConst_dT, dielecConst_dTT; // dielectric constant and its temperature derivatives
    static double pureWaterDielecConst, pureWaterDielecConst_dT, pureWaterDielecConst_dTT;

    // If water is the only solvent, there are some functions to calculate its dieletric constant
    //dielecConst = dieletric_constant_of_water_1(T,P);
    //dieletric_constant_of_water_2(T,P,dielecConst,dielecConst_dT,dielecConst_dTT);
    dieletric_constant_of_water_3(T,P,pureWaterDielecConst,pureWaterDielecConst_dT,pureWaterDielecConst_dTT);

    if (use_born_term)
    {
      // Only water and ions contribute to the dielectric constant of the medium
      // when the Born correction is active.
      calculateDieletricConstantBasedMolFraction(pureWaterDielecConst,
        pureWaterDielecConst_dT, pureWaterDielecConst_dTT, dielecConst,
        dielecConst_dT, dielecConst_dTT, dielecConstDxj, x, parameters, ncomp);
    }
    else
    {
      dielecConst = pureWaterDielecConst;
      dielecConst_dT = pureWaterDielecConst_dT;
      dielecConst_dTT = pureWaterDielecConst_dTT;
      std::fill(dielecConstDxj.begin(), dielecConstDxj.end(), 0.0);
    }

    /*// testing derivatives of dielecConst
    ion.Z = dielecConst_dT;
    std::cout << dielecConst_dTT << std::endl; // for scalar variable
    return;*/

    // as stated by Cameretti(2005) "we neglect the pressure and density dependencies
    // of the dielectric constant of water because the values of
    // er in the temperature range of 278-373 K and at P = 1 kPa
    // compared to the values at p = 1 MPa differ only at
    // the second decimal place."
    // Therefore, only temperature dependency on the dielectric constant of water is gonna be considered

    for (auto i = 0; i < ncomp; i++) q_ionic[i] = charge(i)*e_chrg; // (eletron/particle) * (Coulomb/electron) = Coulomb/particle

    auto sum = 0.;
    bool has_charged_species = false;
    bool charged_species_with_positive_fraction = false;
    for (auto i = 0; i < ncomp; i++)
    {
      sum += charge(i)*charge(i)*x[i]; // eletron²/particle²
      if (charge(i) != 0.)
      {
        has_charged_species = true;
        if (x[i] > 0.) charged_species_with_positive_fraction = true;
      }
    }

    constexpr double ionic_aux_tol = 1.e-30;    

    std::fill(auxChi.begin(), auxChi.end(), 0.0);
    std::fill(kai.begin(), kai.end(), 0.0);
    std::fill(kaiPlus1.begin(), kaiPlus1.end(), 0.0);
    std::fill(auxChiD.begin(), auxChiD.end(), 0.0);
    std::fill(auxChiDD.begin(), auxChiDD.end(), 0.0);
    std::fill(auxChiDDD.begin(), auxChiDDD.end(), 0.0);
    std::fill(auxChiT.begin(), auxChiT.end(), 0.0);
    std::fill(auxChiTT.begin(), auxChiTT.end(), 0.0);
    std::fill(auxChixj.begin(), auxChixj.end(), 0.0);
    std::fill(Chi.begin(), Chi.end(), 0.0);
    std::fill(ChiD.begin(), ChiD.end(), 0.0);
    std::fill(ChiDD.begin(), ChiDD.end(), 0.0);
    std::fill(ChiDDD.begin(), ChiDDD.end(), 0.0);
    std::fill(ChiT.begin(), ChiT.end(), 0.0);
    std::fill(ChiTT.begin(), ChiTT.end(), 0.0);
    std::fill(Chixj.begin(), Chixj.end(), 0.0);
    std::fill(Sigmai.begin(), Sigmai.end(), 0.0);
    std::fill(SigmaiD.begin(), SigmaiD.end(), 0.0);
    std::fill(SigmaiDD.begin(), SigmaiDD.end(), 0.0);
    std::fill(SigmaiDDD.begin(), SigmaiDDD.end(), 0.0);
    std::fill(SigmaiT.begin(), SigmaiT.end(), 0.0);
    std::fill(SigmaiTT.begin(), SigmaiTT.end(), 0.0);
    std::fill(Sigmaixj.begin(), Sigmaixj.end(), 0.0);
    std::fill(dielecConstDxjT_local.begin(), dielecConstDxjT_local.end(), 0.0);
    std::fill(born_direct.begin(), born_direct.end(), 0.0);
    std::fill(born_directT.begin(), born_directT.end(), 0.0);
    std::fill(chiD_over_kappaD.begin(), chiD_over_kappaD.end(), 0.0);
    std::fill(chiD_over_kappaD_T.begin(), chiD_over_kappaD_T.end(), 0.0);
    std::fill(eps_ratio.begin(), eps_ratio.end(), 0.0);
    std::fill(eps_ratioT.begin(), eps_ratioT.end(), 0.0);
    std::fill(z2_formal.begin(), z2_formal.end(), 0.0);
    std::fill(alpha_x_local.begin(), alpha_x_local.end(), 0.0);
    std::fill(F_Dx_local.begin(), F_Dx_local.end(), 0.0);
    std::fill(F_x_local.begin(), F_x_local.end(), 0.0);
    std::fill(F_xD_local.begin(), F_xD_local.end(), 0.0);

    // Em misturas puramente neutras (todas as cargas formais iguais a zero)
    // o somatório acima é exatamente zero. Nessa situação, as derivadas em
    // relação às frações molares envolvem divisões por ``sum`` e geravam
    // "nan" ao tentar normalizar 0/0. Isso propagava NaN para PD, PDD e,
    // consequentemente, o algoritmo de densidade nunca conseguia evoluir.
    // Quando não há espécies carregadas, simplesmente não há contribuição
    // iônica, então podemos retornar imediatamente mantendo o tensor ion
    // zerado (já que setElementsZero() foi chamado no início da rotina).    
    if (!has_charged_species) 
    {
      //std::cout << "Alert: sum of charge(i)*charge(i)*x[i] is below tolerance (" << sum
      //  << "). Applying smooth regularization to keep the ionic term active.\n";
      return;
    }

    if (!charged_species_with_positive_fraction)
    {
      // Existem espécies carregadas cadastradas, mas todas se encontram com
      // frações molares exatamente nulas no estado atual. Essa situação é
      // equivalente a não haver força iônica presente, pois o limite de
      // diluição infinita só produz contribuições eletrostáticas finitas
      // enquanto x_i > 0 numericamente. Se o usuário desejar avaliar o
      // comportamento em diluição infinita basta manter traços positivos de
      // íons (por menores que sejam); este retorno trata apenas o caso em
      // que a mistura é estritamente neutra.
      return;
    }

    // Derivatives of kappa
    static double aux,kappa_ion,kappa_ionD,kappa_ionDD,kappa_ionDDD,kappa_ionT,kappa_ionTT;
    aux = e_chrg*e_chrg/kb/T/(dielecConst*perm_vac); // meters, m
    kappa_ion = std::sqrt(num_den*aux*sum*1.e30); // the inverse Debye screening length (1/m). Equation 4 in Held et al. 2008.
    kappa_ionD = 0.5*kappa_ion/num_den*num_denD;
    kappa_ionDD = -kappa_ionD/2./num_den*num_denD;
    kappa_ionDDD = -kappa_ionDD*3./2./num_den*num_denD;
    kappa_ionT = -kappa_ion/2.*(1./T + dielecConst_dT/dielecConst);
    kappa_ionTT = kappa_ionT*kappa_ionT/kappa_ion-0.5*kappa_ion*(-1./T/T-
      dielecConst_dT*dielecConst_dT/dielecConst/dielecConst+dielecConst_dTT/dielecConst);
    for (auto j = 0; j < ncomp; j++)  kappa_ionDxj[j] = 0.5*kappa_ion*
      (charge(j)*charge(j)/sum - dielecConstDxj[j]/dielecConst);

      // testing derivatives of kappa
      //ion.Z = kappa_ion;
      //std::cout << kappa_ionT << std::endl; // for scalar variable
      //for (auto j = 0; j < ncomp; j++) std::cout << kappa_ionDxj[j] << std::endl; // for vector variable
      //return;

    // Derivatives of chi
    // Convert angstroms to meters before multiplying diameters by the inverse screening length.
    for (auto i = 0; i < ncomp; ++i)
    {
      d_aux[i] = d[i] / 1.e10;
      dDT_aux[i] = dDT[i] / 1.e10;
      dDTT_aux[i] = dDTT[i] / 1.e10;
    }
    //for (auto i = 0; i < ncomp; i++) {d_aux[i] = sigma(i)/1.e10; dDT_aux[i] = sigmaNewT[i]/1.e10; dDTT_aux[i] = sigmaNewTT[i]/1.e10;} //The 1e10 converts Ans into m, kappa_ion*d[i] should be dimensionless
    for (auto i = 0; i < ncomp; i++) 
    {
      if (charge(i) == 0) continue;
      kai[i] = kappa_ion*d_aux[i]; 
      kaiPlus1[i] = 1.+kai[i];
      auxChi[i] = 1.5 + std::log(kaiPlus1[i]) + (kaiPlus1[i])*(-2. + 0.5*(kaiPlus1[i]));
      auxChiD[i] = d_aux[i]*kappa_ionD*(1./(kaiPlus1[i])+kai[i]-1.);
      auxChiDD[i] = kappa_ionDD*auxChiD[i]/kappa_ionD +
        d_aux[i]*d_aux[i]*kappa_ionD*kappa_ionD*(1.-1./(kaiPlus1[i])/(kaiPlus1[i]));
      auxChiDDD[i] = kappa_ionDDD*auxChiD[i]/kappa_ionD+kappa_ionDD*(
        auxChiDD[i]/kappa_ionD-auxChiD[i]/kappa_ionD/kappa_ionD*kappa_ionDD)+
        d_aux[i]*d_aux[i]*(2.*kappa_ionD*kappa_ionDD*(1.-1./(kaiPlus1[i])/(kaiPlus1[i]))+
        kappa_ionD*kappa_ionD*2./(kaiPlus1[i])/(kaiPlus1[i])/(kaiPlus1[i])*d_aux[i]*kappa_ionD); 
      auxChiT[i] = kappa_ionT*auxChiD[i]/kappa_ionD;
      auxChiTT[i] = kappa_ionTT*auxChiT[i]/kappa_ionT +
        d_aux[i]*d_aux[i]*kappa_ionT*kappa_ionT*(1.-1./(kaiPlus1[i])/(kaiPlus1[i]));           
      for (auto j = 0; j < ncomp; j++) auxChixj[j+i*ncomp] = kappa_ionDxj[j]*auxChiD[i]/kappa_ionD;  
    }
    // Aditional terms when sigmai = sigmai(T)
    #ifdef SigmaAsFuncOfTemp
      for (auto j = 0; j < ncompChangingSigma; j++)
      {
        auto jj = idxChangingSigma[j];
        if (charge(jj) == 0) continue;
        auxChiT[jj] += kappa_ion*dDT_aux[jj]*(1./(kaiPlus1[jj])+kai[jj]-1.); 
        auxChiTT[jj] += (2.*dDT_aux[jj]*kappa_ionT+kappa_ion*dDTT_aux[jj])*
          (1./(kaiPlus1[jj])+kai[jj]-1.) + (2.*d_aux[jj]*kappa_ionT*kappa_ion*dDT_aux[jj]+
          kappa_ion*dDT_aux[jj]*kappa_ion*dDT_aux[jj])*(1.-1./(kaiPlus1[jj])/(kaiPlus1[jj]));
      }        
    #endif     
           
    for (auto i = 0; i < ncomp; i++) 
    {
      if (charge(i) == 0) continue;
      Chi[i] = 3.*auxChi[i]/kai[i]/kai[i]/kai[i];  // Equation 3 in Held et al. 2008.
      ChiD[i] = -3.*Chi[i]/kappa_ion*kappa_ionD+Chi[i]/auxChi[i]*auxChiD[i];
      ChiDD[i] = -3.*((ChiD[i]/kappa_ion-Chi[i]/kappa_ion/kappa_ion*kappa_ionD)*kappa_ionD+
        Chi[i]/kappa_ion*kappa_ionDD) + ((ChiD[i]/auxChi[i]-Chi[i]/auxChi[i]/auxChi[i]*auxChiD[i])*auxChiD[i]+
        Chi[i]/auxChi[i]*auxChiDD[i]);
      ChiDDD[i] =  -3.*(ChiDD[i]/kappa_ion*kappa_ionD + ChiD[i]*(-kappa_ionD*kappa_ionD/kappa_ion/kappa_ion+kappa_ionDD/kappa_ion))
        +3.*(-2./kappa_ion/kappa_ion/kappa_ion*kappa_ionD*kappa_ionD*kappa_ionD+2./kappa_ion/kappa_ion*kappa_ionD*kappa_ionDD)*Chi[i]+3./kappa_ion/kappa_ion*kappa_ionD*kappa_ionD*ChiD[i]
        -3.*(Chi[i]/kappa_ion*kappa_ionDDD+(ChiD[i]/kappa_ion-Chi[i]*kappa_ionD/kappa_ion/kappa_ion)*kappa_ionDD)
        +(-1./auxChi[i]/auxChi[i]*auxChiD[i]*ChiD[i]+ChiDD[i]/auxChi[i])*auxChiD[i]+ChiD[i]*auxChiDD[i]/auxChi[i]
        -(ChiD[i]/auxChi[i]/auxChi[i]-2./auxChi[i]/auxChi[i]/auxChi[i]*auxChiD[i]*Chi[i])*auxChiD[i]*auxChiD[i]-Chi[i]/auxChi[i]/auxChi[i]*2.*auxChiD[i]*auxChiDD[i]
        +(ChiD[i]/auxChi[i]-Chi[i]/auxChi[i]/auxChi[i]*auxChiD[i])*auxChiDD[i]+Chi[i]/auxChi[i]*auxChiDDD[i];
      ChiT[i] = -3.*Chi[i]/kappa_ion*kappa_ionT+Chi[i]/auxChi[i]*auxChiT[i]-3.*Chi[i]/d_aux[i]*dDT_aux[i];
      ChiTT[i] = -3.*((ChiT[i]/kappa_ion-Chi[i]/kappa_ion/kappa_ion*kappa_ionT)*kappa_ionT+Chi[i]/kappa_ion*kappa_ionTT)
       + ((ChiT[i]/auxChi[i]-Chi[i]/auxChi[i]/auxChi[i]*auxChiT[i])*auxChiT[i]+Chi[i]/auxChi[i]*auxChiTT[i])
       - 3.*((ChiT[i]/d_aux[i]-Chi[i]/d_aux[i]/d_aux[i]*dDT_aux[i])*dDT_aux[i]+Chi[i]/d_aux[i]*dDTT_aux[i]);
      for (auto j = 0; j < ncomp; j++) Chixj[j+i*ncomp] = -3.*Chi[i]/kappa_ion*kappa_ionDxj[j]+Chi[i]/auxChi[i]*auxChixj[j+i*ncomp];  
    }     

    /*// Aditional terms when sigmai = sigmai(T)
    #ifdef SigmaAsFuncOfTemp
      for (auto j = 0; j < ncompChangingSigma; j++)
      {
        auto jj = idxChangingSigma[j];
        ChiT[jj] -= 3.*Chi[jj]/d_aux[jj]*dDT_aux[jj];
        ChiTT[jj] -= 3.*((ChiT[jj]/d_aux[jj]-Chi[jj]/d_aux[jj]/d_aux[jj]*dDT_aux[jj])*
          dDT_aux[jj]+Chi[jj]/d_aux[jj]*dDTT_aux[jj]);
      }        
    #endif*/  //eu comentei isso, pois pro ChiTT de cima eu preciso dos valores 
    // atualizados de ChiT que seriam atualizados apenas abaixo, logo isso não funciona, 
    // eles precisam ser atualizados pela influência de ai=ai(T) acima ainda

      /*// testing derivatives of chi
      ion.Zx = Chi; // vectors
      //for (auto i = 0; i < ncomp; i++) std::cout << ChiTT[i] << std::endl; // for vector variable
      for (auto i = 0; i < ncomp; i++) 
        for (auto j = 0; j < ncomp; j++) std::cout << Chixj[j+i*ncomp] << std::endl; // for matrix variable
      return;*/

    // Derivatives of Sigmai (Sigmai is not the same as sigma, it is a ePCSAFT term equals to -2*chi+3/(1+kappa*ai)). ai is the original PCSAFT sigma
    for (auto i = 0; i < ncomp; i++) 
    {
      if (charge(i) == 0) continue;
      Sigmai[i] = -2.*Chi[i] + 3./(kaiPlus1[i]); // Equation 20 in Cameretti et al. 2005
      SigmaiD[i] = -2.*ChiD[i] - 3.*d_aux[i]*kappa_ionD/(kaiPlus1[i])/(kaiPlus1[i]);
      SigmaiDD[i] = -2.*ChiDD[i] - 3.*d_aux[i]*kappa_ionDD/(kaiPlus1[i])/(kaiPlus1[i]) +
        6.*d_aux[i]*d_aux[i]*kappa_ionD*kappa_ionD/(kaiPlus1[i])/(kaiPlus1[i])/(kaiPlus1[i]);
      SigmaiDDD[i] = -2.*ChiDDD[i] - 3.*d_aux[i]*(6.*d_aux[i]*d_aux[i]*kappa_ionD*kappa_ionD*kappa_ionD/kaiPlus1[i]/
        kaiPlus1[i]/kaiPlus1[i]/kaiPlus1[i] 
        - 6.*d_aux[i]*kappa_ionD*kappa_ionDD/kaiPlus1[i]/kaiPlus1[i]/kaiPlus1[i] 
        + kappa_ionDDD/kaiPlus1[i]/kaiPlus1[i]);
      SigmaiT[i] = -2.*ChiT[i] - 3.*d_aux[i]*kappa_ionT/kaiPlus1[i]/kaiPlus1[i];
      SigmaiTT[i] = -2.*ChiTT[i] - 3.*(-2.*d_aux[i]*d_aux[i]*kappa_ionT*kappa_ionT/kaiPlus1[i]/kaiPlus1[i]/kaiPlus1[i]
       + d_aux[i]*kappa_ionTT/kaiPlus1[i]/kaiPlus1[i]);
      for (auto j = 0; j < ncomp; j++) Sigmaixj[j+i*ncomp] = -2.*Chixj[j+i*ncomp]
        - 3.*d_aux[i]*kappa_ionDxj[j]/kaiPlus1[i]/kaiPlus1[i];   
    }    

    #ifdef SigmaAsFuncOfTemp
      for (auto j = 0; j < ncompChangingSigma; j++)
      {
        auto jj = idxChangingSigma[j];
        if (charge(jj) == 0) continue;
        SigmaiT[jj] -= 3.*kappa_ion*dDT_aux[jj]/kaiPlus1[jj]/kaiPlus1[jj];
        SigmaiTT[jj] -= 3.*(-2.*(2.*kappa_ionT*d_aux[jj]*kappa_ion*dDT_aux[jj] + dDT_aux[jj]*dDT_aux[jj]*kappa_ion*kappa_ion)/kaiPlus1[jj]/kaiPlus1[jj]/kaiPlus1[jj]
          + (2.*kappa_ionT*dDT_aux[jj] + dDTT_aux[jj]*kappa_ion)/kaiPlus1[jj]/kaiPlus1[jj]);
      }     
    #endif

      /*// testing derivatives of Sigmai
      ion.Zx = Sigmai; // vectors
      //for (auto i = 0; i < ncomp; i++) std::cout << SigmaiTT[i] << std::endl; // for vector variable
      for (auto i = 0; i < ncomp; i++) 
        for (auto j = 0; j < ncomp; j++) std::cout << Sigmaixj[j+i*ncomp] << std::endl; // for matrix variable
      return;   */

    // Derivatives of Z    
    auto f = 0., dfD = 0., dfDD = 0., dfDDD = 0., dfT = 0., dfTT = 0.;
    std::fill(dfxj.begin(),dfxj.end(),0.);
    for (auto i = 0; i < ncomp; i++) 
    {
      auto f_aux = q_ionic[i]*q_ionic[i]*x[i];
      f += f_aux*Sigmai[i]; 
      dfD += f_aux*SigmaiD[i];
      dfDD += f_aux*SigmaiDD[i];
      dfDDD += f_aux*SigmaiDDD[i];
      dfT += f_aux*SigmaiT[i];
      dfTT += f_aux*SigmaiTT[i];
      for (auto j = 0; j < ncomp; j++)  dfxj[j] += f_aux*Sigmaixj[j+i*ncomp];
    }
    aux = kappa_ion*f;
    ion.Z = -aux/(24.*pi*kb*T*(dielecConst*perm_vac)); // From Equation 18 in Cameretti et al. 2005, Z = P/(kb*T*num_den*1.e30) if num_den in part/angs³, and P and Pa
    bool valid_aux = std::isfinite(aux) && std::abs(aux) > ionic_aux_tol;
    if (valid_aux)
    {
      auto aux2 = ion.Z/aux;
      ion.ZD = aux2*(kappa_ionD*f+kappa_ion*dfD);
      ion.ZDD = aux2*(kappa_ionDD*f+2.*kappa_ionD*dfD+kappa_ion*dfDD);
      ion.ZDDD = aux2*(kappa_ionDDD*f+3.*kappa_ionDD*dfD+3.*kappa_ionD*dfDD+kappa_ion*dfDDD);
      auto aux3 = dielecConst*T;
      auto aux4 = ion.Z/aux3;
      ion.ZT = aux2*(kappa_ionT*f+kappa_ion*dfT)-aux4*(dielecConst_dT*T+dielecConst);
      ion.ZTT = -2.*ion.ZT*(dielecConst_dT*T+dielecConst)/aux3
       + aux2*(kappa_ionTT*f+2.*kappa_ionT*dfT+kappa_ion*dfTT)
       - aux4*(dielecConst_dTT*T+2.*dielecConst_dT);
      for (auto i = 0; i < ncomp; i++) ion.Zx[i] =
        aux2*(kappa_ionDxj[i]*f+kappa_ion*(dfxj[i]+q_ionic[i]*q_ionic[i]*Sigmai[i]))
        - ion.Z*dielecConstDxj[i]/dielecConst;
    }
    else
    {
      ion.ZD = ion.ZDD = ion.ZDDD = ion.ZT = ion.ZTT = 0.0;
      std::fill(ion.Zx.begin(), ion.Zx.end(), 0.0);
    }

    // There's no sigma in Z expression, therefore, there's no need to put #ifdef SigmaAsFuncOfTemp  
      
      // testing derivatives of Z
      /*ion.Z = ion.Z;
      //std::cout << ion.ZTT << std::endl; // for scalar variable
      for (auto j = 0; j < ncomp; j++) std::cout << ion.Zx[j] << std::endl; // for vector variable
      return;*/


    // Derivatives of a   
    f = 0., dfD = 0., dfT = 0., dfTT = 0.;
    for (auto i = 0; i < ncomp; i++) 
    {
      auto f_aux = q_ionic[i]*q_ionic[i]*x[i];
      f += f_aux*Chi[i]; 
      dfD += f_aux*ChiD[i];
      dfT += f_aux*ChiT[i];
      dfTT += f_aux*ChiTT[i];
    }
    aux = kappa_ion*f;
    ion.a = -aux/(12.*pi*kb*T*(dielecConst*perm_vac)); //From Equation 13 in Cameretti et al. 2005, Z = P/(kb*T*num_den*1.e30) if num_den in part/angs³, and P and Pa
    if (std::isfinite(aux) && std::abs(aux) > ionic_aux_tol)
    {
      const auto aux2 = ion.a/aux;
      const auto aux3 = dielecConst*T;
      const auto aux4 = ion.a/aux3;
      ion.aD = aux2*(kappa_ionD*f+kappa_ion*dfD);
      ion.aT = aux2*(kappa_ionT*f+kappa_ion*dfT)-aux4*(dielecConst_dT*T+dielecConst);
      ion.aTT = -2.*ion.aT*(dielecConst_dT*T+dielecConst)/aux3
      + aux2*(kappa_ionTT*f+2.*kappa_ionT*dfT+kappa_ion*dfTT)
      - aux4*(dielecConst_dTT*T+2.*dielecConst_dT);
    }
    else
    {
      ion.aD = ion.aT = ion.aTT = 0.0;
    }

    const auto ion_a_dh = ion.a;
    const auto ion_aD_dh = ion.aD;
    const auto ion_aT_dh = ion.aT;
    const auto inv_eps = 1.0/dielecConst;
    const auto beta_T_eps = 1.0/T + dielecConst_dT*inv_eps;
    const auto dh_prefactor = -1.0/(12.0*pi*kb*T*(dielecConst*perm_vac));
    const auto dh_prefactorT = -dh_prefactor*beta_T_eps;

    static const double born_prefactor =
      e_chrg*e_chrg/(4.0*pi*perm_vac*kb);
    auto born_scalar = 0.0;
    auto born_scalarT = 0.0;
    auto born_sum = 0.0;
    auto born_sumT = 0.0;
    if (use_born_term)
    {
      // Born contribution for ion-solvent electrostatic interactions.
      auto born_sumTT = 0.0;
      const auto born_factor = 1.0 - 1.0/dielecConst;
      const auto born_factorT = dielecConst_dT/(dielecConst*dielecConst);
      const auto born_factorTT = dielecConst_dTT/(dielecConst*dielecConst) -
        2.0*dielecConst_dT*dielecConst_dT/
        (dielecConst*dielecConst*dielecConst);

      for (auto i = 0; i < ncomp; ++i)
      {
        if (charge(i) == 0) continue;
        if (std::abs(d_aux[i]) <= ionic_aux_tol) continue;

        const auto zi2 = static_cast<double>(charge(i)*charge(i));
        const auto inv_ai = 1.0/d_aux[i];
        born_direct[i] = zi2*inv_ai;
        born_directT[i] = -zi2*dDT_aux[i]*inv_ai*inv_ai;
        born_sum += zi2*x[i]*inv_ai;
        born_sumT -= zi2*x[i]*dDT_aux[i]*inv_ai*inv_ai;
        born_sumTT += zi2*x[i]*
          (2.0*dDT_aux[i]*dDT_aux[i]*inv_ai*inv_ai*inv_ai -
          dDTT_aux[i]*inv_ai*inv_ai);
      }

      born_scalar = born_prefactor*born_factor/T;
      born_scalarT = born_prefactor*
        (born_factorT/T - born_factor/(T*T));
      const auto born_scalarTT = born_prefactor*
        (born_factorTT/T - 2.0*born_factorT/(T*T) +
        2.0*born_factor/(T*T*T));

      ion.a += -born_scalar*born_sum;
      ion.aT += -(born_scalarT*born_sum + born_scalar*born_sumT);
      ion.aTT += -(born_scalarTT*born_sum + 2.0*born_scalarT*born_sumT +
        born_scalar*born_sumTT);
    }


    // There's no sigma in a expression, therefore, there's no need to put #ifdef SigmaAsFuncOfTemp  
      
      // testing derivatives of a
      /*ion.Z = ion.aT;
      std::cout << ion.aTT << std::endl; // for scalar variable
      //for (auto j = 0; j < ncomp; j++) std::cout << ion.Zx[j] << std::endl; // for vector variable
      return;*/

    // Derivatives of mu, rebuilt analytically from a_ion.
    constexpr double small_k_tol = 1.0e-6;
    auto chi_prime_wrt_k = [&](double k_value) -> double
    {
      if (std::abs(k_value) < small_k_tol)
      {
        const auto k2 = k_value*k_value;
        const auto k3 = k2*k_value;
        const auto k4 = k3*k_value;
        return -3.0/4.0 + 6.0*k_value/5.0 - 3.0*k2/2.0 +
          12.0*k3/7.0 - 15.0*k4/8.0;
      }
      const auto l_value = std::log1p(k_value) - k_value + 0.5*k_value*k_value;
      const auto k2 = k_value*k_value;
      const auto k3 = k2*k_value;
      const auto k4 = k3*k_value;
      return 3.0*(k3/(1.0 + k_value) - 3.0*l_value)/k4;
    };
    auto chi_second_wrt_k = [&](double k_value) -> double
    {
      if (std::abs(k_value) < small_k_tol)
      {
        const auto k2 = k_value*k_value;
        const auto k3 = k2*k_value;
        return 6.0/5.0 - 3.0*k_value + 36.0*k2/7.0 - 15.0*k3/2.0;
      }
      const auto l_value = std::log1p(k_value) - k_value + 0.5*k_value*k_value;
      const auto k2 = k_value*k_value;
      const auto k3 = k2*k_value;
      const auto k4 = k3*k_value;
      const auto k5 = k4*k_value;
      return 3.0*(12.0*l_value - 4.0*k3/(1.0 + k_value) -
        k4/((1.0 + k_value)*(1.0 + k_value)))/k5;
    };

    auto f_chi = 0.0;
    auto f_chiT = 0.0;
    auto sum_A = 0.0;
    auto sum_B = 0.0;
    auto sum_A_T = 0.0;
    for (auto i = 0; i < ncomp; ++i)
    {
      z2_formal[i] = static_cast<double>(charge(i)*charge(i));
      eps_ratio[i] = dielecConstDxj[i]*inv_eps;
      if (use_born_term)
      {
        if ((parameters.charge[i] == 0) && (parameters.eassoc[i] > 0.) &&
            (parameters.n_donor_sites[i] > 0) &&
            (parameters.n_accep_sites[i] > 0))
        {
          dielecConstDxjT_local[i] = pureWaterDielecConst_dT;
        }
        eps_ratioT[i] = dielecConstDxjT_local[i]*inv_eps -
          dielecConstDxj[i]*dielecConst_dT*inv_eps*inv_eps;
      }

      if (charge(i) == 0) continue;

      const auto q2x = q_ionic[i]*q_ionic[i]*x[i];
      const auto chi_prime_i = chi_prime_wrt_k(kai[i]);
      const auto chi_second_i = chi_second_wrt_k(kai[i]);
      const auto d_i = d_aux[i];
      const auto dT_i = dDT_aux[i];
      const auto dk_dT_i = d_i*kappa_ionT + kappa_ion*dT_i;
      const auto A_i = d_i*chi_prime_i;
      const auto B_i = d_i*d_i*chi_second_i;
      const auto ChiT_i = chi_prime_i*dk_dT_i;
      const auto A_T_i = dT_i*chi_prime_i + (B_i/d_i)*dk_dT_i;

      f_chi += q2x*Chi[i];
      f_chiT += q2x*ChiT_i;
      chiD_over_kappaD[i] = A_i;
      chiD_over_kappaD_T[i] = A_T_i;
      sum_A += q2x*A_i;
      sum_B += q2x*B_i;
      sum_A_T += q2x*A_T_i;
    }

    const auto born_comp_prefactor = born_prefactor/
      (T*dielecConst*dielecConst);
    const auto born_comp_prefactorT = -born_prefactor/
      (T*T*dielecConst*dielecConst) - 2.0*born_prefactor*dielecConst_dT/
      (T*dielecConst*dielecConst*dielecConst);
    const auto f_chiD = kappa_ionD*sum_A;

    auto weighted_a_ionDx = 0.0;
    auto weighted_a_ionDxD = 0.0;
    auto weighted_a_ionDxT = 0.0;
    std::fill(a_ionWeightedD2x.begin(), a_ionWeightedD2x.end(), 0.0);

    for (auto i = 0; i < ncomp; ++i)
    {
      const auto alpha_i = z2_formal[i]/sum - eps_ratio[i];
      const auto F_D = kappa_ionD*sum_A;
      const auto kappa_ionDxjD_i = 0.5*alpha_i*kappa_ionD;
      const auto F_x_i = q_ionic[i]*q_ionic[i]*Chi[i] +
        kappa_ionDxj[i]*sum_A;
      const auto F_xD_i = q_ionic[i]*q_ionic[i]*chiD_over_kappaD[i]*
        kappa_ionD + kappa_ionDxjD_i*sum_A +
        kappa_ionDxj[i]*kappa_ionD*sum_B;
      const auto alpha_iT = -eps_ratioT[i];
      const auto kappa_ionDxjT_i = 0.5*
        (kappa_ionT*alpha_i + kappa_ion*alpha_iT);
      const auto F_xT_i = q_ionic[i]*q_ionic[i]*
        (chiD_over_kappaD[i]/d_aux[i])*(d_aux[i]*kappa_ionT +
        kappa_ion*dDT_aux[i]) + kappa_ionDxjT_i*sum_A +
        kappa_ionDxj[i]*sum_A_T;

      F_x_local[i] = F_x_i;
      F_xD_local[i] = F_xD_i;
      F_Dx_local[i] = q_ionic[i]*q_ionic[i]*chiD_over_kappaD[i]*
        kappa_ionD + 0.5*alpha_i*F_D +
        kappa_ionD*kappa_ionDxj[i]*sum_B;

      const auto aux_x_i = kappa_ionDxj[i]*f_chi + kappa_ion*F_x_i;
      const auto aux_xD_i = kappa_ionDxjD_i*f_chi +
        kappa_ionDxj[i]*f_chiD + kappa_ionD*F_x_i + kappa_ion*F_xD_i;
      const auto aux_xT_i = kappa_ionDxjT_i*f_chi + kappa_ionDxj[i]*f_chiT +
        kappa_ionT*F_x_i + kappa_ion*F_xT_i;

      a_ionDx[i] = dh_prefactor*aux_x_i - ion_a_dh*eps_ratio[i];
      a_ionDx_dh[i] = a_ionDx[i];
      a_ionDxD[i] = dh_prefactor*aux_xD_i - ion_aD_dh*eps_ratio[i];
      a_ionDxT[i] = dh_prefactorT*aux_x_i + dh_prefactor*aux_xT_i -
        ion_aT_dh*eps_ratio[i] - ion_a_dh*eps_ratioT[i];

      if (use_born_term)
      {
        a_ionDx[i] += -born_scalar*born_direct[i] -
          born_comp_prefactor*born_sum*dielecConstDxj[i];
        a_ionDxT[i] += -born_scalarT*born_direct[i] -
          born_scalar*born_directT[i] -
          born_comp_prefactorT*born_sum*dielecConstDxj[i] -
          born_comp_prefactor*born_sumT*dielecConstDxj[i] -
          born_comp_prefactor*born_sum*dielecConstDxjT_local[i];
      }

      weighted_a_ionDx += x[i]*a_ionDx[i];
      weighted_a_ionDxD += x[i]*a_ionDxD[i];
      weighted_a_ionDxT += x[i]*a_ionDxT[i];
    }

    for (auto i = 0; i < ncomp; ++i)
    {
      const auto alpha_i = z2_formal[i]/sum - eps_ratio[i];
      const auto F_D = kappa_ionD*sum_A;
      for (auto m = 0; m < ncomp; ++m)
      {
        alpha_x_local[m] = -z2_formal[i]*z2_formal[m]/(sum*sum) +
          eps_ratio[i]*eps_ratio[m];
        const auto kappa_ionD2x_im = 0.5*
          (kappa_ionDxj[m]*alpha_i + kappa_ion*alpha_x_local[m]);
        const auto F_xx_im = q_ionic[i]*q_ionic[i]*chiD_over_kappaD[i]*
          kappa_ionDxj[m] + kappa_ionD2x_im*sum_A +
          kappa_ionDxj[i]*(q_ionic[m]*q_ionic[m]*chiD_over_kappaD[m] +
          kappa_ionDxj[m]*sum_B);
        const auto aux_xx_im = kappa_ionD2x_im*f_chi +
          kappa_ionDxj[i]*F_x_local[m] + kappa_ionDxj[m]*F_x_local[i] +
          kappa_ion*F_xx_im;

        auto a_ionD2x_im = dh_prefactor*aux_xx_im -
          a_ionDx_dh[i]*eps_ratio[m] - a_ionDx_dh[m]*eps_ratio[i];

        if (use_born_term)
        {
          a_ionD2x_im += -born_comp_prefactor*
            (dielecConstDxj[m]*born_direct[i] +
            dielecConstDxj[i]*born_direct[m]) +
            2.0*born_comp_prefactor*born_sum*dielecConstDxj[i]*
            dielecConstDxj[m]*inv_eps;
        }

        mu_ionDxj(i,m) = a_ionD2x_im;
        a_ionWeightedD2x[m] += x[i]*a_ionD2x_im;
      }
    }

    for (auto i = 0; i < ncomp; ++i)
    {
      ion.mu[i] = ion.a + ion.Z + a_ionDx[i] - weighted_a_ionDx;
      ion.muD[i] = ion.aD + ion.ZD + a_ionDxD[i] - weighted_a_ionDxD;
      ion.muT[i] = ion.aT + ion.ZT + a_ionDxT[i] - weighted_a_ionDxT;
      for (auto m = 0; m < ncomp; ++m)
      {
        mu_ionDxj(i,m) = ion.Zx[m] + mu_ionDxj(i,m) -
          a_ionWeightedD2x[m];
      }
    }

    // There's no sigma in mu expression, therefore, there's no need to put #ifdef SigmaAsFuncOfTemp  
      
      /*// testing derivatives of mu
      ion.Zx = ion.mu; // vectors
      //for (auto i = 0; i < ncomp; i++) std::cout << ion.muT[i] << std::endl; // for vector variable
      for (auto i = 0; i < ncomp; i++) 
        for (auto j = 0; j < ncomp; j++) std::cout << mu_ionDxj(i,j) << std::endl; // for matrix variable
      return;    */

  }

}
auto association(double T, double rho, 
  Vec<double> &x, param &parameters, int ncomp, const int &ncompChangeSigma) -> void
{
  assoc.setElementsZero();
  std::fill(mu_assocDxj.begin(), mu_assocDxj.end(), 0.);

  // Association term
  // Derivatives will be calculated wrt numerical density, they will be transformed into 
  // derivatives wrt rho (mol/m³) at the final step of the derivative calculation

  if (!parameters.eassoc.empty() && !parameters.kappa.empty()) 
  {
    auto order = ncomp*s;

    // Creating S matrix according to Tan, Adidharma, Radosz (2004)
    // row = site type, column = component
    for (auto i = 0; i < s; i++) for (auto j = 0; j < ncomp; j++) S(i,j) = 0.0;

    for (auto comp = 0; comp < ncomp; ++comp)
    {
      if (s > 0) S(0, comp) = n_elec_donor_sites(comp);  // site type 1
      if (s > 1) S(1, comp) = n_elec_accep_sites(comp);  // site type 2
    }

    // Creating delta, deltaD, deltaDD, deltaDDD, deltaDT and deltaTT matrices
    static double aux0, aux, eassoc_ki, kappa_ki, kappa_kiT,
      kappa_kiTT, sigma_ki, sigma_kiT, sigma_kiTT;
    for (auto l = 0; l < s; l++) 
    {
      for (auto k = 0; k < ncomp; k++) 
      {
        for (auto j = 0; j < s; j++)
        {
          for (auto i = 0; i < ncomp; i++)
          {
            // Same-site pairs do not associate and must not reuse stale matrix entries.
            if (l==j)
            {
              delta(l,k,j,i) = 0.;
              deltaD(l,k,j,i) = 0.;
              deltaDD(l,k,j,i) = 0.;
              deltaDDD(l,k,j,i) = 0.;
              deltaT(l,k,j,i) = 0.;
              deltaTT(l,k,j,i) = 0.;
              continue;
            }
            eassoc_ki = (eassoc(k)+eassoc(i))/2.; // EQ. 2 Association term paper Gross, Sadowski 
            auto sqrootKappaki = sqrt(kappa(k)*kappa(i));
            auto sqrootSigmaki = sqrt(sigma(k)*sigma(i));
            auto sumSigmaki = sigma(k)+sigma(i); 
            aux0 = sqrootSigmaki/(0.5*sumSigmaki);
            kappa_ki = sqrootKappaki*aux0*aux0*aux0; // EQ. 3 Association term paper Gross, Sadowski 
            sigma_ki = sumSigmaki/2.;

            // Calculation of auxiliary variables to obtain delta and its derivatives 
            aux = 1./(1.-zeta[3]);
            auto aux21 = (d[k]*d[i]/(d[k]+d[i]));
            auto aux22 = 3.*zeta[2]/(1.-zeta[3])/(1.-zeta[3]);
            auto aux2 = aux21*aux22;
            auto aux31 = (d[k]*d[i]/(d[k]+d[i]))*(d[k]*d[i]/(d[k]+d[i]));
            auto aux32 = 2.*zeta[2]*zeta[2]/(1.-zeta[3])/(1.-zeta[3])/(1.-zeta[3]);
            auto aux3 = aux31*aux32;
            auto auxD = zetaD[3]/((-1 + zeta[3])*(-1 + zeta[3]));
            auto auxDD = (-2*(zetaD[3]*zetaD[3]) + (-1 + zeta[3])*zetaDD[3])/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
            auto auxDDD = (6*((zetaD[3])*(zetaD[3])*(zetaD[3])) - 6*(-1 + zeta[3])*zetaD[3]*
              zetaDD[3] + ((-1 + zeta[3])*(-1 + zeta[3]))*zetaDDD[3])/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
            auto aux21D = 0.;
            auto aux21DD = 0.;
            auto aux21DDD = 0;
            auto aux22D = (3*(-1 + zeta[3])*zetaD[2] - 6*zeta[2]*zetaD[3])/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
            auto aux22DD = (3*(-4*(-1 + zeta[3])*zetaD[2]*zetaD[3] + 6*zeta[2]*(zetaD[3]*zetaD[3]) + ((-1 + zeta[3])*(-1 + zeta[3]))*zetaDD[2] - 
              2*zeta[2]*(-1 + zeta[3])*zetaDD[3]))/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
            auto aux22DDD = (-3*(-6*(-1 + zeta[3])*zetaD[2]*(3*((zetaD[3])*(zetaD[3])) - (-1 + zeta[3])*zetaDD[3]) + 
              ((-1 + zeta[3])*(-1 + zeta[3]))*(6*zetaD[3]*zetaDD[2] - (-1 + zeta[3])*zetaDDD[2]) + 
              2*zeta[2]*(12*((zetaD[3])*(zetaD[3])*(zetaD[3])) - 9*(-1 + zeta[3])*zetaD[3]*zetaDD[3] + 
              ((-1 + zeta[3])*(-1 + zeta[3]))*zetaDDD[3])))/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
            auto aux31D = 0.;
            auto aux31DD = 0.;
            auto aux31DDD = 0;
            auto aux32D = (zeta[2]*((4. - 4.*zeta[3])*zetaD[2] + 6.*zeta[2]*zetaD[3]))/((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]));
            auto aux32DD = (-4.*((1. - zeta[3])*(1. - zeta[3]))*(zetaD[2]*zetaD[2]) + zeta[2]*(-24. + 24.*zeta[3])*zetaD[2]*zetaD[3] + 
              zeta[2]*(-4.*((1. - zeta[3])*(1. - zeta[3]))*zetaDD[2] + zeta[2]*(-24.*(zetaD[3]*zetaD[3]) + (-6. + 6.*zeta[3])*zetaDD[3])))
              /((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));        
            auto aux32DDD = (2*(18.*((-1. + zeta[3])*(-1. + zeta[3]))*zetaD[3]*((zetaD[2]*zetaD[2]) + zeta[2]*zetaDD[2]) + 
              18.*zeta[2]*(-1. + zeta[3])*zetaD[2]*(-4.*(zetaD[3]*zetaD[3]) + (-1. + zeta[3])*zetaDD[3]) - 
              2.*((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]))*(3.*zetaD[2]*zetaDD[2] + 
              zeta[2]*zetaDDD[2]) + 3*(zeta[2]*zeta[2])*(20*(zetaD[3]*zetaD[3]*zetaD[3]) - 
              12.*(-1. + zeta[3])*zetaD[3]*zetaDD[3] + ((-1. + zeta[3])*(-1. + zeta[3]))*zetaDDD[3])))/((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]));;
            auto aux2D = aux21D*aux22+aux21*aux22D;
            auto aux2DD = aux21DD*aux22+aux21D*aux22D+aux21D*aux22D+aux21*aux22DD; 
            auto aux2DDD = aux21DDD*aux22+aux21DD*aux22D+aux21DD*aux22D+aux21D*aux22DD+aux21DD*aux22D+aux21D*aux22DD+aux21D*aux22DD+aux21*aux22DDD;
            auto aux3D = aux31D*aux32+aux31*aux32D;
            auto aux3DD = aux31DD*aux32+aux31D*aux32D+aux31D*aux32D+aux31*aux32DD;
            auto aux3DDD = aux31DDD*aux32+aux31DD*aux32D+aux31DD*aux32D+aux31D*aux32DD+aux31DD*aux32D+aux31D*aux32DD+aux31D*aux32DD+aux31*aux32DDD;
      
            auto auxT = zetaT[3]/((-1 + zeta[3])*(-1 + zeta[3]));
            auto auxTT = (-2*(zetaT[3]*zetaT[3]) + (-1 + zeta[3])*zetaTT[3])/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
            auto aux21T = ((d[k]*d[k])*dDT[i] + (d[i]*d[i])*dDT[k])/((d[i] + d[k])*(d[i] + d[k]));
            auto aux21TT = ((d[k]*d[k]*d[k])*dDTT[i] + (d[k]*d[k])*(-2*(dDT[i]*dDT[i]) + d[i]*dDTT[i]) + 
              d[i]*d[k]*(4*dDT[i]*dDT[k] + d[i]*dDTT[k]) + (d[i]*d[i])*(-2*(dDT[k]*dDT[k]) + d[i]*dDTT[k]))/
              ((d[i] + d[k])*(d[i] + d[k])*(d[i] + d[k]));
            auto aux22T = (3*(-1 + zeta[3])*zetaT[2] - 6*zeta[2]*zetaT[3])/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])); 
            auto aux22TT = (3*(-4*(-1 + zeta[3])*zetaT[2]*zetaT[3] + 6*zeta[2]*(zetaT[3]*zetaT[3]) + ((-1 + zeta[3])*(-1 + zeta[3]))*zetaTT[2] - 
              2*zeta[2]*(-1 + zeta[3])*zetaTT[3]))/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
            auto aux31T = (2*(d[i]*(d[k]*d[k]*d[k])*dDT[i] + (d[i]*d[i]*d[i])*d[k]*dDT[k]))/((d[i] + d[k])*(d[i] + d[k])*(d[i] + d[k])); 
            auto aux31TT = (2*((d[k]*d[k]*d[k]*d[k])*(dDT[i]*dDT[i]) + d[i]*(d[k]*d[k]*d[k])*(-2*(dDT[i]*dDT[i]) + d[k]*dDTT[i]) + 
              (d[i]*d[i])*(d[k]*d[k])*(6*dDT[i]*dDT[k] + d[k]*dDTT[i]) + (d[i]*d[i]*d[i])*d[k]*
              (-2*(dDT[k]*dDT[k]) + d[k]*dDTT[k]) + (d[i]*d[i]*d[i]*d[i])*((dDT[k]*dDT[k]) + d[k]*dDTT[k])))/
              ((d[i] + d[k])*(d[i] + d[k])*(d[i] + d[k])*(d[i] + d[k]));
            auto aux32T = (zeta[2]*((4. - 4.*zeta[3])*zetaT[2] + 6.*zeta[2]*zetaT[3]))/((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])); 
            auto aux32TT = (-4.*((1. - zeta[3])*(1. - zeta[3]))*(zetaT[2]*zetaT[2]) + zeta[2]*(-24. + 24.*zeta[3])*zetaT[2]*zetaT[3] + 
              zeta[2]*(-4.*((1. - zeta[3])*(1. - zeta[3]))*zetaTT[2] + zeta[2]*(-24.*(zetaT[3]*zetaT[3]) + (-6. + 6.*zeta[3])*zetaTT[3])))
              /((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));        
            auto aux2T = aux21T*aux22+aux21*aux22T;
            auto aux2TT = aux21TT*aux22+aux21T*aux22T+aux21T*aux22T+aux21*aux22TT;
            auto aux3T = aux31T*aux32+aux31*aux32T;
            auto aux3TT = aux31TT*aux32+aux31T*aux32T+aux31T*aux32T+aux31*aux32TT;

            auto ghs_ki = aux+aux2+aux3;
            auto dghs_ki = (auxD+aux2D+aux3D)/num_denD;
            auto d2ghs_ki = (auxDD+aux2DD+aux3DD)/num_denD/num_denD;
            auto d3ghs_ki = (auxDDD+aux2DDD+aux3DDD)/num_denD/num_denD/num_denD;
            auto Tghs_ki = auxT+aux2T+aux3T;
            auto T2ghs_ki = auxTT+aux2TT+aux3TT;
            
            auto exponential = exp(eassoc_ki/T);
            delta(l,k,j,i) = kappa_ki*(exponential - 1.)*ghs_ki*sigma_ki*sigma_ki*sigma_ki; // EQ. A13, Huang and Radosz (1991)  
            deltaD(l,k,j,i) = delta(l,k,j,i)/ghs_ki*dghs_ki; 
            deltaDD(l,k,j,i) = delta(l,k,j,i)/ghs_ki*d2ghs_ki;
            deltaDDD(l,k,j,i) = delta(l,k,j,i)/ghs_ki*d3ghs_ki;
            deltaT(l,k,j,i) = kappa_ki*sigma_ki*sigma_ki*sigma_ki*
              ((exponential - 1.)*Tghs_ki-exponential*eassoc_ki/T/T*ghs_ki);
            deltaTT(l,k,j,i) = kappa_ki*sigma_ki*sigma_ki*sigma_ki*((exponential*eassoc_ki*(eassoc_ki + 2.*T)*ghs_ki)/T/T/T/T - (2.*exponential*eassoc_ki*Tghs_ki)/T/T + 
              (-1. + exponential)*T2ghs_ki);  

            #ifdef SigmaAsFuncOfTemp
              if ((sigmaNewT[k]*sigmaNewT[k] < 1.e-60) &&  (sigmaNewT[i]*sigmaNewT[i] < 1.e-60)) continue;
              //d²((a[T]+*b[T])^(0.5)/0.5/(a[T]+b[T]))/dT²
              auto aux0T = ((sigma(i)-sigma(k))*(-sigma(k)*sigmaNewT[i]+sigma(i)*sigmaNewT[k]))/(sqrt(sigma(i)*sigma(k))*(sigma(i)+sigma(k))*(sigma(i)+sigma(k))); 
              auto aux0TT = (-((sigma(k)*sigma(k)*sigma(k)*sigma(k))*(sigmaNewT[i]*sigmaNewT[i]))+2*sigma(i)*(sigma(k)*sigma(k)*sigma(k))*(-3*(sigmaNewT[i]*sigmaNewT[i])-sigmaNewT[i]*sigmaNewT[k]+sigma(k)*sigmaNewTT[i])-2*(sigma(i)*sigma(i)*sigma(i))*sigma(k)*(sigmaNewT[i]*sigmaNewT[k]+3*(sigmaNewT[k]*sigmaNewT[k])+sigma(k)*sigmaNewTT[i])-(sigma(i)*sigma(i)*sigma(i)*sigma(i))*((sigmaNewT[k]*sigmaNewT[k])-2*sigma(k)*sigmaNewTT[k])+(sigma(i)*sigma(i))*(sigma(k)*sigma(k))*(3*(sigmaNewT[i]*sigmaNewT[i]) + 12*sigmaNewT[i]*sigmaNewT[k]+3*(sigmaNewT[k]*sigmaNewT[k])-2*sigma(k)*sigmaNewTT[k]))/(2.*((sigma(i)*sigma(k))*sqrootSigmaki)*(sigma(i)+sigma(k))*(sigma(i)+sigma(k))*(sigma(i)+sigma(k)));
              kappa_kiT = sqrootKappaki*3.*aux0*aux0*aux0T;
              kappa_kiTT = 3.*sqrootKappaki*(2.*aux0*aux0T*aux0T+aux0*aux0*aux0TT);
              sigma_kiT = (sigmaNewT[k] + sigmaNewT[i])/2.;
              sigma_kiTT = (sigmaNewTT[k] + sigmaNewTT[i])/2.;
              deltaT(l,k,j,i) += (exponential - 1.)*ghs_ki*(kappa_ki*3.*sigma_ki*sigma_ki*sigma_kiT+
                kappa_kiT*sigma_ki*sigma_ki*sigma_ki);
              deltaTT(l,k,j,i) += 2.*(kappa_ki*3.*sigma_ki*sigma_ki*sigma_kiT+
                kappa_kiT*sigma_ki*sigma_ki*sigma_ki)*((exponential - 1.)*Tghs_ki-exponential*eassoc_ki/T/T*ghs_ki) + 
                (exponential - 1.)*ghs_ki*(sigma_ki*((sigma_ki*sigma_ki)*kappa_kiTT + 
                6.*kappa_ki*sigma_kiT*sigma_kiT + sigma_ki*(3.*sigma_kiT*kappa_kiT + 
                3.*kappa_kiT*sigma_kiT + 3.*kappa_ki*sigma_kiTT)));
            #endif
          }
        }
      }
    } 

    //Vec<double> vec(s*ncomp*s*ncomp*ncomp), Dvec(s*ncomp*s*ncomp*ncomp*ncomp);
    //int ivec=-1,iDvec=-1;

    auto C = 6.*zeta[2]/pi/num_den;
    auto D = 6.*zeta[3]/pi/num_den;  
    for (auto l = 0; l < s; l++) 
    {
      for (auto k = 0; k < ncomp; k++) 
      {
        for (auto j = 0; j < s; j++)
        {
          for (auto i = 0; i < ncomp; i++)
          {
            for (auto mm = 0; mm < ncomp; mm++)
            {
              if (l==j) continue;
              eassoc_ki = (eassoc(k)+eassoc(i))/2.; // EQ. 2 Association term paper Gross, Sadowski 
              auto sqrootKappaki = sqrt(kappa(k)*kappa(i));
              auto sqrootSigmaki = sqrt(sigma(k)*sigma(i));
              auto sumSigmaki = sigma(k)+sigma(i); 
              aux0 = sqrootSigmaki/(0.5*sumSigmaki);              
              kappa_ki = sqrootKappaki*aux0*aux0*aux0; // EQ. 3 Association term paper Gross, Sadowski 
              sigma_ki = sumSigmaki/2.;
  
              // Calculation of auxiliary variables to obtain delta_xm and its derivatives
              auto dghs_xm = num_den*pi/6.*m(mm)*((d[mm]*d[mm]*d[mm])/(1-zeta[3])/(1-zeta[3]) + 3*d[k]*d[i]/
                    (d[k]+d[i])*(d[mm]*d[mm]/(1-zeta[3])/(1-zeta[3])+2*(d[mm]*d[mm]*d[mm])*
                    zeta[2]/((1-zeta[3])*(1-zeta[3])*(1-zeta[3]))) + 2*((d[k]*d[i]/(d[k]+d[i]))*(d[k]*d[i]/(d[k]+d[i])))*
                    (2*d[mm]*d[mm]*zeta[2]/((1-zeta[3])*(1-zeta[3])*(1-zeta[3]))+3*(d[mm]*d[mm]*d[mm])*zeta[2]*zeta[2]
                    /((1-zeta[3])*(1-zeta[3])*(1-zeta[3])*(1-zeta[3])))); // EQ. A88, Huang and Radosz (1991)

              //vec[++ivec] = dghs_xm;

              for (auto aa = 0; aa < ncomp; aa++) 
              {
               dghs_xm_xa[aa] = (num_den*pi*(d[mm]*d[mm])*m(mm)*(d[mm]*((-1 + zeta[3])*(-1 + zeta[3]))*DzetaiDxj(3,aa) + 
                (2*(d[i]*d[i])*(d[k]*d[k])*(-((1 + 3*d[mm]*zeta[2] - zeta[3])*(-1 + zeta[3])*DzetaiDxj(2,aa)) + 
                3*zeta[2]*(1 + 2*d[mm]*zeta[2] - zeta[3])*DzetaiDxj(3,aa)))/((d[i] + d[k])*(d[i] + d[k])) + 
                (3*d[i]*d[k]*(-1 + zeta[3])*((-1 + zeta[3])*DzetaiDxj(3,aa) + d[mm]*((-1 + zeta[3])*
                DzetaiDxj(2,aa) - 3*zeta[2]*DzetaiDxj(3,aa))))/(d[i] + d[k])))/
                (3.*((1 - zeta[3])*(1 - zeta[3])*(1 - zeta[3])*(1 - zeta[3])*(1 - zeta[3])));

                //Dvec[++iDvec] = dghs_xm_xa[aa];
              }

              auto d2ghs_xm_rho = (-6*pi*(d[mm]*d[mm])*(((-6 + D*pi*num_den)*(-6 + D*pi*num_den))*(6 + D*pi*num_den)*
                  (d[k]*d[k])*d[mm] + (-6 + D*pi*num_den)*d[i]*d[k]*(2*(-36 + (D*D)*(pi*pi)*(num_den*num_den))*d[mm] + 
                  3*d[k]*(-36 + (D*D)*(pi*pi)*(num_den*num_den) - 2*C*pi*num_den*(12 + D*pi*num_den)*d[mm])) + 
                  (d[i]*d[i])*(((-6 + D*pi*num_den)*(-6 + D*pi*num_den))*(6 + D*pi*num_den)*d[mm] + 3*(-6 + D*pi*num_den)*d[k]*(-36 + (D*D)*(pi*pi)*(num_den*num_den) - 
                  2*C*pi*num_den*(12 + D*pi*num_den)*d[mm]) + 2*C*pi*num_den*(d[k]*d[k])*(-2*(-72 + 6*D*pi*num_den + (D*D)*(pi*pi)*(num_den*num_den)) + 
                  3*C*pi*num_den*(18 + D*pi*num_den)*d[mm])))*m(mm))/(((-6 + D*pi*num_den)*(-6 + D*pi*num_den)*(-6 + D*pi*num_den)*(-6 + D*pi*num_den)*(-6 + D*pi*num_den))*((d[i] + d[k])*(d[i] + d[k]))); // derivative of dghs_xm wrt numerical density  
                  
                  
              auto d3ghs_xm_rho_rho = (12*(pi*pi)*(d[mm]*d[mm])*(D*((-6 + D*pi*num_den)*(-6 + D*pi*num_den))*(12 + D*pi*num_den)*(d[k]*d[k])*d[mm] + 
                  (-6 + D*pi*num_den)*d[i]*d[k]*(2*D*(-72 + 6*D*pi*num_den + (D*D)*(pi*pi)*(num_den*num_den))*d[mm] + 
                  3*d[k]*(D*(-72 + 6*D*pi*num_den + (D*D)*(pi*pi)*(num_den*num_den)) - 
                  2*C*(36 + 24*D*pi*num_den + (D*D)*(pi*pi)*(num_den*num_den))*d[mm])) + 
                  (d[i]*d[i])*(D*((-6 + D*pi*num_den)*(-6 + D*pi*num_den))*(12 + D*pi*num_den)*d[mm] + 
                  3*(-6 + D*pi*num_den)*d[k]*(D*(-72 + 6*D*pi*num_den + (D*D)*(pi*pi)*(num_den*num_den)) - 
                  2*C*(36 + 24*D*pi*num_den + (D*D)*(pi*pi)*(num_den*num_den))*d[mm]) + 
                  2*C*(d[k]*d[k])*(432 + 216*D*pi*num_den - 36*(D*D)*(pi*pi)*(num_den*num_den) - 
                  2*(D*D*D)*(pi*pi*pi)*(num_den*num_den*num_den) + 3*C*pi*num_den*(108 + 36*D*pi*num_den + (D*D)*(pi*pi)*(num_den*num_den))*d[mm])))*m(mm))/
                  (((-6 + D*pi*num_den)*(-6 + D*pi*num_den)*(-6 + D*pi*num_den)*(-6 + D*pi*num_den)*(-6 + D*pi*num_den)*(-6 + D*pi*num_den))*((d[i] + d[k])*(d[i] + d[k]))); // derivative of dghs_xm_rho wrt numerical density 

              auto d4ghs_xm_rho_rho_rho = 1./num_denD/num_denD/num_denD*((d[mm]*d[mm])*m(mm)*pi*(6*((-1 + zeta[3])*(-1 + zeta[3]))*
                  (((d[i] + d[k])*(d[i] + d[k]))*d[mm]*((-1 + zeta[3])*(-1 + zeta[3]))*zetaD[3] + 2*(d[i]*d[i])*(d[k]*d[k])*(-((1 + 3*d[mm]*zeta[2] - zeta[3])*(-1 + zeta[3])*
                  zetaD[2]) + 3*zeta[2]*(1 + 2*d[mm]*zeta[2] - zeta[3])*zetaD[3]) + 3*d[i]*d[k]*(d[i] + d[k])*(1 - zeta[3])*
                  ((d[mm] - d[mm]*zeta[3])*zetaD[2] + (1 + 3*d[mm]*zeta[2] - zeta[3])*zetaD[3]))*num_denDD + 
                  6*(1 - zeta[3])*num_denD*(((d[i] + d[k])*(d[i] + d[k]))*d[mm]*((-1 + zeta[3])*(-1 + zeta[3]))*
                  (3*(zetaD[3]*zetaD[3]) - (-1 + zeta[3])*zetaDD[3]) + 3*d[i]*d[k]*(d[i] + d[k])*(1 - zeta[3])*
                  (-6*d[mm]*(-1 + zeta[3])*zetaD[2]*zetaD[3] + 3*(1 + 4*d[mm]*zeta[2] - zeta[3])*(zetaD[3]*zetaD[3]) + 
                  (-1 + zeta[3])*(d[mm]*(-1 + zeta[3])*zetaDD[2] + (-1 - 3*d[mm]*zeta[2] + zeta[3])*zetaDD[3])) + 
                  (d[i]*d[i])*(d[k]*d[k])*(2*(1 - zeta[3])*(-6*(-1 + zeta[3])*zetaD[2]*zetaD[3] + 
                  ((-1 + zeta[3])*(-1 + zeta[3]))*zetaDD[2] + 3*zeta[2]*(4*(zetaD[3]*zetaD[3]) - 
                  (-1 + zeta[3])*zetaDD[3])) + 3*d[mm]*(-16*zeta[2]*(-1 + zeta[3])*zetaD[2]*zetaD[3] + 
                  2*((-1 + zeta[3])*(-1 + zeta[3]))*((zetaD[2]*zetaD[2]) + zeta[2]*zetaDD[2]) + 
                  4*(zeta[2]*zeta[2])*(5*(zetaD[3]*zetaD[3]) - (-1 + zeta[3])*zetaDD[3])))) + 
                  (2*(d[i]*d[i])*(d[k]*d[k])*zeta[2]*(2 + 3*d[mm]*zeta[2] - 2*zeta[3]) - 3*d[i]*d[k]*(d[i] + d[k])*(1 + 2*d[mm]*zeta[2] - zeta[3])*(-1 + zeta[3]) + 
                  ((d[i] + d[k])*(d[i] + d[k]))*d[mm]*((-1 + zeta[3])*(-1 + zeta[3])))*((1 - zeta[3])*(1 - zeta[3])*(1 - zeta[3]))*num_denDDD + 
                  2*num_den*(((d[i] + d[k])*(d[i] + d[k]))*d[mm]*((-1 + zeta[3])*(-1 + zeta[3]))*
                  (12*(zetaD[3]*zetaD[3]*zetaD[3]) - 9*(-1 + zeta[3])*zetaD[3]*zetaDD[3] + ((-1 + zeta[3])*(-1 + zeta[3]))*zetaDDD[3]) + 
                  3*d[i]*d[k]*(d[i] + d[k])*(1 - zeta[3])*((1 - zeta[3])*(12*(zetaD[3]*zetaD[3]*zetaD[3]) - 
                  9*(-1 + zeta[3])*zetaD[3]*zetaDD[3] + ((-1 + zeta[3])*(-1 + zeta[3]))*zetaDDD[3]) + 
                  d[mm]*(-9*(-1 + zeta[3])*zetaD[2]*(4*(zetaD[3]*zetaD[3]) - (-1 + zeta[3])*zetaDD[3]) + 
                  ((-1 + zeta[3])*(-1 + zeta[3]))*(9*zetaD[3]*zetaDD[2] - (-1 + zeta[3])*zetaDDD[2]) + 
                  3*zeta[2]*(20*(zetaD[3]*zetaD[3]*zetaD[3]) - 12*(-1 + zeta[3])*zetaD[3]*zetaDD[3] + 
                  ((-1 + zeta[3])*(-1 + zeta[3]))*zetaDDD[3]))) + (d[i]*d[i])*(d[k]*d[k])*(3*d[mm]*(24*((-1 + zeta[3])*(-1 + zeta[3]))*zetaD[3]*
                  ((zetaD[2]*zetaD[2]) + zeta[2]*zetaDD[2]) + 24*zeta[2]*(1 - zeta[3])*zetaD[2]*
                  (5*(zetaD[3]*zetaD[3]) - (-1 + zeta[3])*zetaDD[3]) - 2*((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]))*(3*zetaD[2]*zetaDD[2] + 
                  zeta[2]*zetaDDD[2]) + 4*(zeta[2]*zeta[2])*(30*(zetaD[3]*zetaD[3]*zetaD[3]) - 15*(-1 + zeta[3])*zetaD[3]*zetaDD[3] + 
                  ((-1 + zeta[3])*(-1 + zeta[3]))*zetaDDD[3])) + 2*(1 - zeta[3])*(-9*(-1 + zeta[3])*zetaD[2]*
                  (4*(zetaD[3]*zetaD[3]) - (-1 + zeta[3])*zetaDD[3]) + ((-1 + zeta[3])*(-1 + zeta[3]))*(9*zetaD[3]*zetaDD[2] - 
                  (-1 + zeta[3])*zetaDDD[2]) + 3*zeta[2]*(20*(zetaD[3]*zetaD[3]*zetaD[3]) - 12*(-1 + zeta[3])*zetaD[3]*zetaDD[3] + 
                  ((-1 + zeta[3])*(-1 + zeta[3]))*zetaDDD[3]))))))/(6.*((d[i] + d[k])*(d[i] + d[k]))*((1 - zeta[3])*(1 - zeta[3])*(1 - zeta[3])*(1 - zeta[3])*(1 - zeta[3])*(1 - zeta[3])*(1 - zeta[3])));

              auto d2ghs_xm_T = (m(mm)*pi*num_den*d[mm]*(-4*d[i]*(d[k]*d[k])*(d[i] + d[k])*d[mm]*zeta[2]*
                  (2 + 3*d[mm]*zeta[2] - 2*zeta[3])*(-1 + zeta[3])*dDT[i] + 3*d[k]*((d[i] + d[k])*(d[i] + d[k]))*d[mm]*(1 + 2*d[mm]*zeta[2] - zeta[3])*((-1 + zeta[3])*(-1 + zeta[3]))*
                  dDT[i] - 4*(d[i]*d[i])*d[k]*(d[i] + d[k])*d[mm]*zeta[2]*(2 + 3*d[mm]*zeta[2] - 2*zeta[3])*(-1 + zeta[3])*dDT[k] + 
                  3*d[i]*((d[i] + d[k])*(d[i] + d[k]))*d[mm]*(1 + 2*d[mm]*zeta[2] - zeta[3])*((-1 + zeta[3])*(-1 + zeta[3]))*
                  dDT[k] + 4*(d[i]*d[i])*(d[k]*d[k])*d[mm]*zeta[2]*(2 + 3*d[mm]*zeta[2] - 2*zeta[3])*(-1 + zeta[3])*(dDT[i] + dDT[k]) - 
                  3*d[i]*d[k]*(d[i] + d[k])*d[mm]*(1 + 2*d[mm]*zeta[2] - zeta[3])*((-1 + zeta[3])*(-1 + zeta[3]))*
                  (dDT[i] + dDT[k]) - 3*((d[i] + d[k])*(d[i] + d[k])*(d[i] + d[k]))*d[mm]*((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]))*dDT[mm] + 
                  2*((d[i] + d[k])*(d[i] + d[k])*(d[i] + d[k]))*(d[mm]*d[mm])*((-1 + zeta[3])*(-1 + zeta[3]))*zetaT[3] + 2*(d[i]*d[i])*(d[k]*d[k])*(d[i] + d[k])*
                  (2*d[mm]*((-1 + zeta[3])*(-1 + zeta[3]))*zetaT[2] + 3*d[mm]*(zeta[2]*zeta[2])*(-3*(-1 + zeta[3])*dDT[mm] + 4*d[mm]*zetaT[3]) + 
                  2*zeta[2]*(-1 + zeta[3])*(2*(-1 + zeta[3])*dDT[mm] - 3*d[mm]*(d[mm]*zetaT[2] + zetaT[3]))) + 
                  6*d[i]*d[k]*((d[i] + d[k])*(d[i] + d[k]))*(1 - zeta[3])*(-((1 + 3*d[mm]*zeta[2] - zeta[3])*(-1 + zeta[3])*dDT[mm]) + 
                  d[mm]*(-((-1 + zeta[3])*zetaT[3]) + d[mm]*(-((-1 + zeta[3])*zetaT[2]) + 3*zeta[2]*zetaT[3])))))/
                  (6.*((d[i] + d[k])*(d[i] + d[k])*(d[i] + d[k]))*((1 - zeta[3])*(1 - zeta[3])*(1 - zeta[3])*(1 - zeta[3])*(1 - zeta[3]))); // derivative of dghs_xm wrt Temperature 
                  
              auto d3ghs_xm_T_T = (m(mm)*pi*num_den*(-12*(d[mm]*d[mm])*((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]))*dDT[mm]*zetaT[3] - 
                  (8*d[i]*d[k]*d[mm]*(1 - zeta[3])*(d[k]*dDT[i] + d[i]*dDT[k])*(-2*d[mm]*zeta[2]*(2 + 3*d[mm]*zeta[2] - 2*zeta[3])*(-1 + zeta[3])*
                  (dDT[i] + dDT[k]) - (d[i] + d[k])*(2*d[mm]*((-1 + zeta[3])*(-1 + zeta[3]))*zetaT[2] + 3*d[mm]*(zeta[2]*zeta[2])*(-3*(-1 + zeta[3])*dDT[mm] + 
                  4*d[mm]*zetaT[3]) + 2*zeta[2]*(-1 + zeta[3])*(2*(-1 + zeta[3])*dDT[mm] - 3*d[mm]*(d[mm]*zetaT[2] + zetaT[3])))))/((d[i] + d[k])*(d[i] + d[k])*(d[i] + d[k]))
                  - (6*d[mm]*((-1 + zeta[3])*(-1 + zeta[3]))*(d[k]*dDT[i] + d[i]*dDT[k])*(-(d[mm]*(1 + 2*d[mm]*zeta[2] - zeta[3])*(-1 + zeta[3])*
                  (dDT[i] + dDT[k])) - 2*(d[i] + d[k])*(-((1 + 3*d[mm]*zeta[2] - zeta[3])*(-1 + zeta[3])*dDT[mm]) + 
                  d[mm]*(-((-1 + zeta[3])*zetaT[3]) + d[mm]*(-((-1 + zeta[3])*zetaT[2]) + 3*zeta[2]*zetaT[3])))))/
                  ((d[i] + d[k])*(d[i] + d[k])) + (3*(d[mm]*d[mm])*((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]))*(-1 - 2*d[mm]*zeta[2] + zeta[3])*(2*dDT[i]*dDT[k] + d[k]*dDTT[i] + 
                  d[i]*dDTT[k]))/(d[i] + d[k]) + (4*(d[mm]*d[mm])*zeta[2]*(2 + 3*d[mm]*zeta[2] - 2*zeta[3])*((-1 + zeta[3])*(-1 + zeta[3]))*
                  ((d[i]*d[i])*(dDT[k]*dDT[k]) + (d[k]*d[k])*((dDT[i]*dDT[i]) + d[i]*dDTT[i]) + d[i]*d[k]*(4*dDT[i]*dDT[k] + d[i]*dDTT[k])))/
                  ((d[i] + d[k])*(d[i] + d[k])) + 3*d[mm]*((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]))*(2*
                  (dDT[mm]*dDT[mm]) + d[mm]*dDTT[mm]) + 2*(d[mm]*d[mm]*d[mm])*((-1 + zeta[3])*(-1 + zeta[3]))*
                  (3*(zetaT[3]*zetaT[3]) - (-1 + zeta[3])*zetaTT[3]) - (3*d[i]*d[k]*(1 - zeta[3])*(4*(d[i] + d[k])*d[mm]*(1 - zeta[3])*
                  (dDT[i] + dDT[k])*(-((1 + 3*d[mm]*zeta[2] - zeta[3])*(-1 + zeta[3])*dDT[mm]) + d[mm]*(-((-1 + zeta[3])*zetaT[3]) + 
                  d[mm]*(-((-1 + zeta[3])*zetaT[2]) + 3*zeta[2]*zetaT[3]))) - (d[mm]*d[mm])*(1 + 2*d[mm]*zeta[2] - zeta[3])*((-1 + zeta[3])*(-1 + zeta[3]))*
                  (2*((dDT[i] + dDT[k])*(dDT[i] + dDT[k])) - (d[i] + d[k])*(dDTT[i] + dDTT[k])) - 2*((d[i] + d[k])*(d[i] + d[k]))*(4*d[mm]*((-1 + zeta[3])*(-1 + zeta[3]))*dDT[mm]*
                  zetaT[3] + 6*(d[mm]*d[mm])*(1 - zeta[3])*dDT[mm]*(-((-1 + zeta[3])*zetaT[2]) + 3*zeta[2]*zetaT[3]) - ((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]))*((dDT[mm]*dDT[mm]) + d[mm]*dDTT[mm]) + 
                  3*d[mm]*zeta[2]*((-1 + zeta[3])*(-1 + zeta[3]))*(2*(dDT[mm]*dDT[mm]) + d[mm]*dDTT[mm]) + (d[mm]*d[mm])*(1 - zeta[3])*
                  (3*(zetaT[3]*zetaT[3]) - (-1 + zeta[3])*zetaTT[3]) + (d[mm]*d[mm]*d[mm])*(-6*(-1 + zeta[3])*zetaT[2]*zetaT[3] + 
                  ((-1 + zeta[3])*(-1 + zeta[3]))*zetaTT[2] + 3*zeta[2]*(4*(zetaT[3]*zetaT[3]) - (-1 + zeta[3])*zetaTT[3])))))/
                  ((d[i] + d[k])*(d[i] + d[k])*(d[i] + d[k])) - (2*(d[i]*d[i])*(d[k]*d[k])*(4*(d[i] + d[k])*d[mm]*(1 - zeta[3])*(dDT[i] + dDT[k])*
                  (2*d[mm]*((-1 + zeta[3])*(-1 + zeta[3]))*zetaT[2] + 3*d[mm]*(zeta[2]*zeta[2])*(-3*(-1 + zeta[3])*dDT[mm] + 
                  4*d[mm]*zetaT[3]) + 2*zeta[2]*(-1 + zeta[3])*(2*(-1 + zeta[3])*dDT[mm] - 3*d[mm]*(d[mm]*zetaT[2] + zetaT[3]))) - 
                  2*(d[mm]*d[mm])*zeta[2]*(2 + 3*d[mm]*zeta[2] - 2*zeta[3])*((-1 + zeta[3])*(-1 + zeta[3]))*(3*((dDT[i] + dDT[k])*(dDT[i] + dDT[k])) - 
                  (d[i] + d[k])*(dDTT[i] + dDTT[k])) - ((d[i] + d[k])*(d[i] + d[k]))*(-36*(d[mm]*d[mm])*zeta[2]*(-1 + zeta[3])*dDT[mm]*
                  (-((-1 + zeta[3])*zetaT[2]) + 2*zeta[2]*zetaT[3]) + 8*d[mm]*((-1 + zeta[3])*(-1 + zeta[3]))*dDT[mm]*(-((-1 + zeta[3])*zetaT[2]) + 3*zeta[2]*zetaT[3]) - 
                  4*zeta[2]*((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]))*((dDT[mm]*dDT[mm]) + d[mm]*dDTT[mm]) + 9*d[mm]*(zeta[2]*zeta[2])*((-1 + zeta[3])*(-1 + zeta[3]))*
                  (2*(dDT[mm]*dDT[mm]) + d[mm]*dDTT[mm]) + 2*(d[mm]*d[mm])*(1 - zeta[3])*(-6*(-1 + zeta[3])*zetaT[2]*zetaT[3] + 
                  ((-1 + zeta[3])*(-1 + zeta[3]))*zetaTT[2] + 3*zeta[2]*(4*(zetaT[3]*zetaT[3]) - (-1 + zeta[3])*zetaTT[3])) + 
                  3*(d[mm]*d[mm]*d[mm])*(-16*zeta[2]*(-1 + zeta[3])*zetaT[2]*zetaT[3] + 2*((-1 + zeta[3])*(-1 + zeta[3]))*((zetaT[2]*zetaT[2]) + 
                  zeta[2]*zetaTT[2]) + 4*(zeta[2]*zeta[2])*(5*(zetaT[3]*zetaT[3]) - (-1 + zeta[3])*zetaTT[3])))))/((d[i] + d[k])*(d[i] + d[k])*(d[i] + d[k])*(d[i] + d[k]))))/
                  (6.*((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]))); // derivative of dghs_xm_T wrt Temperature 

              auto exponential = exp(eassoc_ki/T); 
              delta_xm(l,k,j,i,mm) = kappa_ki*(exponential - 1.)*dghs_xm*sigma_ki*sigma_ki*sigma_ki; // EQ. A87, Huang and Radosz (1991)
              for (auto aa = 0; aa < ncomp; aa++) delta_xm_xa(l,k,j,i,mm,aa) = delta_xm(l,k,j,i,mm)/
                dghs_xm*dghs_xm_xa[aa];
              delta_xm_rho(l,k,j,i,mm) = delta_xm(l,k,j,i,mm)/dghs_xm*d2ghs_xm_rho;
              delta_xm_rho_rho(l,k,j,i,mm) = delta_xm(l,k,j,i,mm)/dghs_xm*d3ghs_xm_rho_rho;
              delta_xm_rho_rho_rho(l,k,j,i,mm) = delta_xm(l,k,j,i,mm)/dghs_xm*d4ghs_xm_rho_rho_rho;
              delta_xm_T(l,k,j,i,mm) = kappa_ki*sigma_ki*sigma_ki*sigma_ki*
                ((exponential - 1.)*d2ghs_xm_T-exponential*eassoc_ki/T/T*dghs_xm);
              delta_xm_T_T(l,k,j,i,mm) = kappa_ki*sigma_ki*sigma_ki*sigma_ki*
                ((exponential*eassoc_ki*(eassoc_ki + 2*T)*dghs_xm)/T/T/T/T - 
                (2*exponential*eassoc_ki*d2ghs_xm_T)/T/T + (-1 + exponential)*d3ghs_xm_T_T);   

            #ifdef SigmaAsFuncOfTemp
              if ((sigmaNewT[k]*sigmaNewT[k] < 1.e-60) &&  (sigmaNewT[i]*sigmaNewT[i] < 1.e-60)) continue;
              //d²((a[T]+*b[T])^(0.5)/0.5/(a[T]+b[T]))/dT²
              auto aux0T = ((sigma(i)-sigma(k))*(-sigma(k)*sigmaNewT[i]+sigma(i)*sigmaNewT[k]))/(sqrt(sigma(i)*sigma(k))*(sigma(i)+sigma(k))*(sigma(i)+sigma(k))); 
              auto aux0TT = (-((sigma(k)*sigma(k)*sigma(k)*sigma(k))*(sigmaNewT[i]*sigmaNewT[i]))+2*sigma(i)*(sigma(k)*sigma(k)*sigma(k))*(-3*(sigmaNewT[i]*sigmaNewT[i])-sigmaNewT[i]*sigmaNewT[k]+sigma(k)*sigmaNewTT[i])-2*(sigma(i)*sigma(i)*sigma(i))*sigma(k)*(sigmaNewT[i]*sigmaNewT[k]+3*(sigmaNewT[k]*sigmaNewT[k])+sigma(k)*sigmaNewTT[i])-(sigma(i)*sigma(i)*sigma(i)*sigma(i))*((sigmaNewT[k]*sigmaNewT[k])-2*sigma(k)*sigmaNewTT[k])+(sigma(i)*sigma(i))*(sigma(k)*sigma(k))*(3*(sigmaNewT[i]*sigmaNewT[i]) + 12*sigmaNewT[i]*sigmaNewT[k]+3*(sigmaNewT[k]*sigmaNewT[k])-2*sigma(k)*sigmaNewTT[k]))/(2.*((sigma(i)*sigma(k))*sqrootSigmaki)*(sigma(i)+sigma(k))*(sigma(i)+sigma(k))*(sigma(i)+sigma(k)));
              kappa_kiT = sqrootKappaki*3.*aux0*aux0*aux0T;
              kappa_kiTT = 3.*sqrootKappaki*(2.*aux0*aux0T*aux0T+aux0*aux0*aux0TT);
              sigma_kiT = (sigmaNewT[k] + sigmaNewT[i])/2.;
              sigma_kiTT = (sigmaNewTT[k] + sigmaNewTT[i])/2.;
              delta_xm_T(l,k,j,i,mm) += (exponential - 1.)*dghs_xm*(kappa_ki*3.*sigma_ki*sigma_ki*sigma_kiT+
                kappa_kiT*sigma_ki*sigma_ki*sigma_ki);
              delta_xm_T_T(l,k,j,i,mm) += 2.*(kappa_ki*3.*sigma_ki*sigma_ki*sigma_kiT+
                kappa_kiT*sigma_ki*sigma_ki*sigma_ki)*((exponential - 1.)*d2ghs_xm_T-exponential*eassoc_ki/T/T*dghs_xm) + 
                (exponential - 1.)*dghs_xm*(sigma_ki*((sigma_ki*sigma_ki)*kappa_kiTT + 
                6.*kappa_ki*sigma_kiT*sigma_kiT + sigma_ki*(3.*sigma_kiT*kappa_kiT + 
                3.*kappa_kiT*sigma_kiT + 3.*kappa_ki*sigma_kiTT)));
            #endif

            } 
          }
        }
      }
    } 


    /*int nnn = order*order;
    Vec<double> vecT(nnn);
    for (auto i = 0; i < nnn; i++) {vecT[i] = delta_xm_T_T[i];}
    printMatrixAs1DVector(vecT,nnn,1);
    assoc.mu = delta_xm_T;
    return;*/



    //Results.testVecDeriv = Dvec; 
    //Results.testVec = vec;      

    calculate_XA_newton(ncomp,x,num_den,indx);
    //calculate_XA_suc_subs(ncomp,x,num_den);

    //Calculating the elements of the matrix lambda(p,q) (Tan et al. (2004))
    auto p = -1;
    auto q = -1;
    for (auto j = 0; j < s; j++) 
    {
      for (auto i = 0; i < ncomp; i++) 
      {
        ++p;
        for (auto l = 0; l < s; l++){
          for (auto k = 0; k < ncomp; k++)
          {
            ++q;
            if(l==j) {
              if (k==i) {lambda(p,q) = 1.;} else {lambda(p,q) = 0.;} continue; 
            } 
            lambda(p,q) = x[k]*num_den*S(l,k)*delta(l,k,j,i)*XA(j,i)*XA(j,i);
          } 
        }
        q = -1;
      }
    }

    //Inverting lambda(p,q) using LU decomposition (Tan et al. (2004))   
    ludcmp(lambda,order,indx,aux);
    for(auto j=0;j<order;j++) {
      for(auto i=0;i<order;i++) col[i]=0.;
      col[j]=1.;
      lubksb(lambda,order,indx,col);
      for(auto i=0;i<order;i++) inv_lambda(i,j)=col[i];
    }   

    // Calculating psi_T (lambda * XAT = psi_T) (Tan et al. (2004))
    p = -1;
    for (auto j = 0; j < s; j++) {
      for (auto i = 0; i < ncomp; i++) {
        double sum1 = 0.;
        for (auto k = 0; k < ncomp; k++){
          double sum2 = 0.;
          for (auto l = 0; l < s; l++){
            if(l==j) continue;
            sum2 += S(l,k)*XA(l,k)*deltaT(l,k,j,i);
          } 
          sum1 += x[k]*sum2;
        }
        psi[++p] = -XA(j,i)*XA(j,i)*num_den*sum1;
      }
    } 

    // Creating and Calculating XAT matrix (derivative of XA wrt Temperature) (Tan et al. (2004))     
    std::fill(dXA.begin(),dXA.end(),0.);
    for (p = 0; p < order; p++) {
      for (q = 0; q < order; q++) {
        dXA[p] += inv_lambda(p,q)*psi[q];
      }
    }
    p = -1;
    for (auto j = 0; j < s; j++) {
      for (auto i = 0; i < ncomp; i++) {
        XAT(j,i) = dXA[++p];
      }
    }

    // Calculating psi_T_T (lambda * XATT = psi_T_T)  (Tan et al. (2004)
    p = -1;
    for (auto j = 0; j < s; j++) {
      for (auto i = 0; i < ncomp; i++) {
        double sum1 = 0.;
        for (auto k = 0; k < ncomp; k++){
          double sum2 = 0.;
          for (auto l = 0; l < s; l++){
            if(l==j) continue;
            sum2 += S(l,k)*(XA(l,k)*deltaTT(l,k,j,i)+2.*XAT(l,k)*deltaT(l,k,j,i)); 
          } 
          sum1 += x[k]*sum2;
        }
        psi[++p] = 2./XA(j,i)*XAT(j,i)*XAT(j,i)-XA(j,i)*XA(j,i)*num_den*sum1; 
      }
    } 

    // Creating and Calculating XATT matrix (second derivative of XA wrt Temperature) (Tan et al. (2004))
    std::fill(dXA.begin(),dXA.end(),0.);
    for (p = 0; p < order; p++) {
      for (q = 0; q < order; q++) {
        dXA[p] += inv_lambda(p,q)*psi[q];
      }
    }
    p = -1;
    for (auto j = 0; j < s; j++) {
      for (auto i = 0; i < ncomp; i++) {
        XATT(j,i) = dXA[++p];
      }
    }    

    // Calculating psi_rho (lambda * XAD = psi_rho) (Tan et al. (2004))
    p = -1;
    for (auto j = 0; j < s; j++) {
      for (auto i = 0; i < ncomp; i++) {
        double sum1 = 0.;
        for (auto k = 0; k < ncomp; k++){
          double sum2 = 0.;
          for (auto l = 0; l < s; l++){
            if(l==j) continue;
            sum2 += S(l,k)*XA(l,k)*deltaD(l,k,j,i);
          } 
          sum1 += x[k]*sum2;
        }
        psi[++p] = -XA(j,i)*XA(j,i)*(num_den*sum1+(1./XA(j,i)-1.)/num_den);
      }
    }           

    // Creating and Calculating XAD matrix (derivative of XA wrt rho (not rhoi)) (Tan et al. (2004)) 
    std::fill(dXA.begin(),dXA.end(),0.);
    for (p = 0; p < order; p++) {
      for (q = 0; q < order; q++) {
        dXA[p] += inv_lambda(p,q)*psi[q];
      }
    }
    p = -1;
    for (auto j = 0; j < s; j++) {
      for (auto i = 0; i < ncomp; i++) {
        XAD(j,i) = dXA[++p];
      }
    }  

    // Calculating psi_rho_rho (lambda * XADD = psi_rho_rho) (Tan et al. (2004))
    p = -1;
    for (auto j = 0; j < s; j++) {
      for (auto i = 0; i < ncomp; i++) {
        double sum1 = 0.;
        for (auto k = 0; k < ncomp; k++){
          double sum2 = 0.;
          for (auto l = 0; l < s; l++){
            if(l==j) continue;
            sum2 += S(l,k)*(XA(l,k)*deltaDD(l,k,j,i)+2.*XAD(l,k)*deltaD(l,k,j,i));
          } 
          sum1 += x[k]*sum2;
        }
        psi[++p] = 2./XA(j,i)*XAD(j,i)*XAD(j,i)+2./num_den*XAD(j,i)+
          XA(j,i)*XA(j,i)*(2.*(1./XA(j,i)-1.)/num_den/num_den-num_den*sum1);
      }
    }  

    // Creating and Calculating XADD matrix (derivative of XA wrt rho wrt rho ) (Tan et al. (2004)) 
    std::fill(dXA.begin(),dXA.end(),0.);
    for (p = 0; p < order; p++) {
      for (q = 0; q < order; q++) {
        dXA[p] += inv_lambda(p,q)*psi[q];
      }
    }
    p = -1;
    for (auto j = 0; j < s; j++) {
      for (auto i = 0; i < ncomp; i++) {
        XADD(j,i) = dXA[++p];
      }
    } 


    // Calculating psi_rho_rho_rho (lambda * XADDD = psi_rho_rho_rho)
    p = -1;
    for (auto j = 0; j < s; j++) {
      for (auto i = 0; i < ncomp; i++) {
        double sum1 = 0.;
        for (auto k = 0; k < ncomp; k++){
          double sum2 = 0.;
          for (auto l = 0; l < s; l++){
            if(l==j) continue;
            sum2 += S(l,k)*(XA(l,k)*deltaDDD(l,k,j,i)+3.*XAD(l,k)*deltaDD(l,k,j,i)+
              3.*XADD(l,k)*deltaD(l,k,j,i));
          } 
          sum1 += x[k]*sum2;
        }
        psi[++p] = 3./num_den*XADD(j,i)-6./num_den/num_den/num_den*XA(j,i)*(1.-XA(j,i))
          +6./XA(j,i)*(XAD(j,i)*XADD(j,i)-1./XA(j,i)*XAD(j,i)*XAD(j,i)*XAD(j,i))
          -6./num_den*XAD(j,i)*(1./num_den+1./XA(j,i)*XAD(j,i))-num_den*XA(j,i)*XA(j,i)*sum1;
      }
    }  

    // Creating and Calculating XADDD matrix (derivative of XA wrt rho wrt rho wrt rho ) - Kiselev et al. (2006)
    std::fill(dXA.begin(),dXA.end(),0.);
    for (p = 0; p < order; p++) {
      for (q = 0; q < order; q++) {
        dXA[p] += inv_lambda(p,q)*psi[q];
      }
    }
    p = -1;
    for (auto j = 0; j < s; j++) {
      for (auto i = 0; i < ncomp; i++) {
        XADDD(j,i) = dXA[++p];
      }
    } 
  
    // Calculating psi_xm (lambda * XA_xm = psi__xm) (Tan et al. (2004))
    for (auto mm = 0; mm < ncomp; mm++) {
      p = -1;
      for (auto j = 0; j < s; j++) {
        for (auto i = 0; i < ncomp; i++){
          auto sum1 = 0.;
          for (auto l = 0; l < s; l++){
            if (l==j) continue;
            auto sum2 = 0.;
            for (auto k = 0; k < ncomp; k++){              
              sum2 += x[k]*S(l,k)*XA(l,k)*delta_xm(l,k,j,i,mm);
            } 
            sum1 += S(l,mm)*XA(l,mm)*delta(l,mm,j,i) + sum2;
          }
          psi2D(++p,mm) = -XA(j,i)*XA(j,i)*num_den*sum1;
        }
      }
    }         


    // Creating and Calculating XA_xm matrix (derivative of XA wrt xm) (Tan et al. (2004))
    for (auto mm = 0; mm < ncomp; mm++) {
      std::fill(dXA.begin(),dXA.end(),0.);
      for (p = 0; p < order; p++) {
        for (q = 0; q < order; q++) {
          dXA[p] += inv_lambda(p,q)*psi2D(q,mm);
        }
      }      
      p = -1;
      for (auto j = 0; j < s; j++) {
        for (auto i = 0; i < ncomp; i++) {
          XA_xm(j,i,mm) = dXA[++p];
        }
      }         
    }    

    // Calculating psi_xm_T (lambda * XA_xm_T = psi_xm_T)
    for (auto mm = 0; mm < ncomp; mm++) {
      p = -1;
      for (auto j = 0; j < s; j++) {
        for (auto i = 0; i < ncomp; i++){
          double sum1 = 0;
          for (auto l = 0; l < s; l++){
            if (l==j) continue;
            double sum2 = 0;
            for (auto k = 0; k < ncomp; k++){              
              sum2 += x[k]*S(l,k)*(XAT(l,k)*delta_xm(l,k,j,i,mm)+XA(l,k)*delta_xm_T(l,k,j,i,mm)+
                XA_xm(l,k,mm)*deltaT(l,k,j,i));
            } 
            sum1 += S(l,mm)*(XAT(l,mm)*delta(l,mm,j,i)+XA(l,mm)*deltaT(l,mm,j,i)) + sum2;
          }
          psi2D(++p,mm) = 2.*XAT(j,i)*XA_xm(j,i,mm)/XA(j,i)-XA(j,i)*XA(j,i)*num_den*sum1;
        }
      }
    }     

    // Creating and Calculating XA_xm_T matrix (derivative of XA wrt xm wrt T)
    for (auto mm = 0; mm < ncomp; mm++) {
      std::fill(dXA.begin(),dXA.end(),0.);
      for (p = 0; p < order; p++) {
        for (q = 0; q < order; q++) {
          dXA[p] += inv_lambda(p,q)*psi2D(q,mm);
        }
      }      
      p = -1;
      for (auto j = 0; j < s; j++) {
        for (auto i = 0; i < ncomp; i++) {
          XA_xm_T(j,i,mm) = dXA[++p];
        }
      }         
    } 

    // Calculating psi_xm_T_T (lambda * XA_xm_T_T = psi_xm_T_T)
    for (auto mm = 0; mm < ncomp; mm++) {
      p = -1;
      for (auto j = 0; j < s; j++) {
        for (auto i = 0; i < ncomp; i++){
          double sum1 = 0;
          for (auto l = 0; l < s; l++){
            if (l==j) continue;
            double sum2 = 0;
            for (auto k = 0; k < ncomp; k++){              
              sum2 += x[k]*S(l,k)*(XATT(l,k)*delta_xm(l,k,j,i,mm)+2.*XAT(l,k)*delta_xm_T(l,k,j,i,mm)
                + XA(l,k)*delta_xm_T_T(l,k,j,i,mm)+2.*XA_xm_T(l,k,mm)*deltaT(l,k,j,i)
                + XA_xm(l,k,mm)*deltaTT(l,k,j,i)); 
            } 
            sum1 += S(l,mm)*(XATT(l,mm)*delta(l,mm,j,i)+2.*XAT(l,mm)*deltaT(l,mm,j,i) 
              + XA(l,mm)*deltaTT(l,mm,j,i)) + sum2;
          }
          psi2D(++p,mm) = 4.*XAT(j,i)*XA_xm_T(j,i,mm)/XA(j,i)+2.*XATT(j,i)*XA_xm(j,i,mm)/XA(j,i)
           - 6.*XAT(j,i)*XAT(j,i)*XA_xm(j,i,mm)/XA(j,i)/XA(j,i)-XA(j,i)*XA(j,i)*num_den*sum1;
        }
      }
    }     

    // Creating and Calculating XA_xm_T_T matrix (derivative of XA wrt xm wrt T wrt T)
    for (auto mm = 0; mm < ncomp; mm++) {
      std::fill(dXA.begin(),dXA.end(),0.);
      for (p = 0; p < order; p++) {
        for (q = 0; q < order; q++) {
          dXA[p] += inv_lambda(p,q)*psi2D(q,mm);
        }
      }      
      p = -1;
      for (auto j = 0; j < s; j++) {
        for (auto i = 0; i < ncomp; i++) {
          XA_xm_T_T(j,i,mm) = dXA[++p];
        }
      }         
    } 

    // Calculating psi_xm_rho (lambda * XA_xm_rho = psi__xm_rho)
    for (auto mm = 0; mm < ncomp; mm++) {
      p = -1;
      for (auto j = 0; j < s; j++) {
        for (auto i = 0; i < ncomp; i++){
          double sum1 = 0;
          for (auto l = 0; l < s; l++){
            if (l==j) continue;
            double sum2 = 0;
            for (auto k = 0; k < ncomp; k++){              
              sum2 += x[k]*S(l,k)*(XA(l,k)*delta_xm_rho(l,k,j,i,mm)+XA_xm(l,k,mm)*deltaD(l,k,j,i)
              + XAD(l,k)*delta_xm(l,k,j,i,mm));
            } 
            sum1 += S(l,mm)*(XA(l,mm)*deltaD(l,mm,j,i) + XAD(l,mm)*delta(l,mm,j,i)) + sum2;
          }
          psi2D(++p,mm) = 2./XA(j,i)*XA_xm(j,i,mm)*XAD(j,i) + XA_xm(j,i,mm)/num_den
            -XA(j,i)*XA(j,i)*num_den*sum1;
        }
      }
    }

    // Creating and Calculating XA_xm_rho matrix (derivative of XA wrt xm wrt rho)
    for (auto mm = 0; mm < ncomp; mm++) {
      std::fill(dXA.begin(),dXA.end(),0.);
      for (p = 0; p < order; p++) {
        for (q = 0; q < order; q++) {
          dXA[p] += inv_lambda(p,q)*psi2D(q,mm);
        }
      }      
      p = -1;
      for (auto j = 0; j < s; j++) {
        for (auto i = 0; i < ncomp; i++) {
          XA_xm_rho(j,i,mm) = dXA[++p];
        }
      }         
    }    

    // Calculating psi_xm_rho_rho (lambda * XA_xm_rho_rho = psi__xm_rho_rho)
    for (auto mm = 0; mm < ncomp; mm++) {
      p = -1;
      for (auto j = 0; j < s; j++) {
        for (auto i = 0; i < ncomp; i++){
          double sum1 = 0;
          for (auto l = 0; l < s; l++){
            if (l==j) continue;
            double sum2 = 0;
            for (auto k = 0; k < ncomp; k++){              
              sum2 += x[k]*S(l,k)*(XA(l,k)*delta_xm_rho_rho(l,k,j,i,mm)+XADD(l,k)*delta_xm(l,k,j,i,mm)+
                2.*XAD(l,k)*delta_xm_rho(l,k,j,i,mm)+2.*XA_xm_rho(l,k,mm)*deltaD(l,k,j,i)+
                XA_xm(l,k,mm)*deltaDD(l,k,j,i));
            } 
            sum1 += S(l,mm)*(XADD(l,mm)*delta(l,mm,j,i) + 2.*XAD(l,mm)*deltaD(l,mm,j,i)+
              XA(l,mm)*deltaDD(l,mm,j,i)) + sum2;
          }
          psi2D(++p,mm) = -6./XA(j,i)/XA(j,i)*XAD(j,i)*XAD(j,i)*XA_xm(j,i,mm)+
            2./XA(j,i)*XADD(j,i)*XA_xm(j,i,mm)+4./XA(j,i)*XAD(j,i)*XA_xm_rho(j,i,mm)-
            2./num_den/num_den*XA_xm(j,i,mm)+2./num_den*XA_xm_rho(j,i,mm)-
            4./num_den/XA(j,i)*XAD(j,i)*XA_xm(j,i,mm)-XA(j,i)*XA(j,i)*num_den*sum1;
        }
      }
    }      

    // Creating and Calculating XA_xm_rho_rho matrix (derivative of XA wrt xm wrt rho wrt rho)
    for (auto mm = 0; mm < ncomp; mm++) {
      std::fill(dXA.begin(),dXA.end(),0.);
      for (p = 0; p < order; p++) {
        for (q = 0; q < order; q++) {
          dXA[p] += inv_lambda(p,q)*psi2D(q,mm);
        }
      }      
      p = -1;
      for (auto j = 0; j < s; j++) {
        for (auto i = 0; i < ncomp; i++) {
          XA_xm_rho_rho(j,i,mm) = dXA[++p];
        }
      }         
    }     


    // Calculating psi_xm_rho_rho_rho (lambda * XA_xm_rho_rho_rho = psi__xm_rho_rho_rho)
    for (auto mm = 0; mm < ncomp; mm++) {
      p = -1;
      for (auto j = 0; j < s; j++) {
        for (auto i = 0; i < ncomp; i++){
          double sum1 = 0;
          for (auto l = 0; l < s; l++){
            if (l==j) continue;
            double sum2 = 0;
            for (auto k = 0; k < ncomp; k++){              
              sum2 += x[k]*S(l,k)*(XA(l,k)*delta_xm_rho_rho_rho(l,k,j,i,mm)+3.*XAD(l,k)*delta_xm_rho_rho(l,k,j,i,mm)+
                XADDD(l,k)*delta_xm(l,k,j,i,mm)+3.*XADD(l,k)*delta_xm_rho(l,k,j,i,mm)+
                3.*XA_xm_rho_rho(l,k,mm)*deltaD(l,k,j,i)+3.*XA_xm_rho(l,k,mm)*deltaDD(l,k,j,i)+
                XA_xm(l,k,mm)*deltaDDD(l,k,j,i));
            } 
            sum1 += S(l,mm)*(XADDD(l,mm)*delta(l,mm,j,i) + 3.*XADD(l,mm)*deltaD(l,mm,j,i)+
              3.*XAD(l,mm)*deltaDD(l,mm,j,i)+XA(l,mm)*deltaDDD(l,mm,j,i)) + sum2;
          }
          psi2D(++p,mm) = 2./XA(j,i)*(XADDD(j,i)*XA_xm(j,i,mm)+3.*XADD(j,i)*XA_xm_rho(j,i,mm))
            +24./XA(j,i)/XA(j,i)/XA(j,i)*XAD(j,i)*XAD(j,i)*XAD(j,i)*XA_xm(j,i,mm)
            -18./XA(j,i)/XA(j,i)*XAD(j,i)*(XADD(j,i)*XA_xm(j,i,mm)+XAD(j,i)*XA_xm_rho(j,i,mm))
            +6./XA(j,i)*XAD(j,i)*XA_xm_rho_rho(j,i,mm) + 6./num_den/num_den/num_den*XA_xm(j,i,mm)
            -6./num_den/num_den*XA_xm_rho(j,i,mm)+3./num_den*XA_xm_rho_rho(j,i,mm) 
            +12./num_den/num_den/XA(j,i)*XAD(j,i)*XA_xm(j,i,mm)
            +18./num_den/XA(j,i)/XA(j,i)*XAD(j,i)*XAD(j,i)*XA_xm(j,i,mm)
            -6./num_den/XA(j,i)*XADD(j,i)*XA_xm(j,i,mm)
            -12./num_den/XA(j,i)*XAD(j,i)*XA_xm_rho(j,i,mm)-XA(j,i)*XA(j,i)*num_den*sum1;
        }
      }
    }      

    // Creating and Calculating XA_xm_rho_rho_rho matrix (derivative of XA wrt xm wrt rho wrt rho wrt rho)
    for (auto mm = 0; mm < ncomp; mm++) 
    {
      std::fill(dXA.begin(),dXA.end(),0.);
      for (p = 0; p < order; p++) 
      {
        for (q = 0; q < order; q++) 
        {
          dXA[p] += inv_lambda(p,q)*psi2D(q,mm);
        }
      }      
      p = -1;
      for (auto j = 0; j < s; j++) {
        for (auto i = 0; i < ncomp; i++) {
          XA_xm_rho_rho_rho(j,i,mm) = dXA[++p];
        }
      }         
    } 

    // Calculating psi_xm_xa (lambda * XA_xm_xa = psi_xm_xa) (Tan et al. (2004)
    for (auto aa = 0; aa < ncomp; aa++) 
    {
      for (auto mm = 0; mm < ncomp; mm++) 
      {
        p = -1;
        for (auto j = 0; j < s; j++) 
        {
          for (auto i = 0; i < ncomp; i++)
          {
            auto sum1 = 0.;
            for (auto l = 0; l < s; l++)
            {
              if (l==j) continue;
              auto sum2 = 0.;
              for (auto k = 0; k < ncomp; k++)
              {              
                sum2 += x[k]*S(l,k)*(XA(l,k)*delta_xm_xa(l,k,j,i,mm,aa)+XA_xm(l,k,mm)*
                  delta_xm(l,k,j,i,aa)+XA_xm(l,k,aa)*delta_xm(l,k,j,i,mm));
              } 
              sum1 += S(l,mm)*(XA_xm(l,mm,aa)*delta(l,mm,j,i)+XA(l,mm)*delta_xm(l,mm,j,i,aa))+
                S(l,aa)*(XA_xm(l,aa,mm)*delta(l,aa,j,i)+XA(l,aa)*delta_xm(l,aa,j,i,mm))+sum2;
            }
            psi3D(++p,mm,aa) = 2./XA(j,i)*XA_xm(j,i,mm)*XA_xm(j,i,aa)-
              XA(j,i)*XA(j,i)*num_den*sum1;
          }
        }
      }      
    }

    // Creating and Calculating XA_xm_xa matrix (derivative of XA wrt xm wrt xa)
    for (auto aa = 0; aa < ncomp; aa++) 
    {    
      for (auto mm = 0; mm < ncomp; mm++) 
      {
        std::fill(dXA.begin(),dXA.end(),0.);
        for (p = 0; p < order; p++) 
        {
          for (q = 0; q < order; q++) 
          {
            dXA[p] += inv_lambda(p,q)*psi3D(q,mm,aa);
          }
        }      
        p = -1;
        for (auto j = 0; j < s; j++) 
        {
          for (auto i = 0; i < ncomp; i++) 
          {
            XA_xm_xa(j,i,mm,aa) = dXA[++p];
          }
        }         
      }  
    }

    //Results.testVecDeriv = XA_xm_xa;
    //Results.testVec = XA_xm;

    // Calculating mu_assoc and its derivatives - EQ. A2 (Chapman et al. (1990))
    for (auto i = 0; i < ncomp; i++) 
    {
      auto sum1 = 0.;
      auto Dsum1Drho = 0.;
      auto Dsum1DT = 0.;
      std::fill(auxDxj.begin(),auxDxj.end(),0.);
      for (auto j = 0; j < s; j++) 
      {
        sum1 += S(j,i)*(log(XA(j,i)) - XA(j,i)/2. + 0.5);
        for (auto k = 0; k < ncomp; k++) auxDxj[k] +=  S(j,i)*(1./XA(j,i)*XA_xm(j,i,k) - 
          XA_xm(j,i,k)/2.);
        Dsum1Drho += S(j,i)*(1./XA(j,i)*XAD(j,i) - XAD(j,i)/2.);
        Dsum1DT += S(j,i)*(1./XA(j,i)*XAT(j,i) - XAT(j,i)/2.);
      }
      
      auto sum2 = 0.;
      auto Dsum2Drho = 0.;
      auto Dsum2DT = 0.;    
      std::fill(aux2Dxj.begin(),aux2Dxj.end(),0.);  
      for (auto k = 0; k < ncomp; k++) 
      {
        auto sum3 = 0.;
        auto Dsum3Drho = 0.;
        auto Dsum3DT = 0.;
        std::fill(aux3Dxj.begin(),aux3Dxj.end(),0.);
        for (auto j = 0; j < s; j++) 
        {
          sum3 += S(j,k)*XA_xm(j,k,i)*(1./XA(j,k)-0.5);
          for (auto aa = 0; aa < ncomp; aa++) aux3Dxj[aa] += S(j,k)*(XA_xm_xa(j,k,i,aa)*(1./XA(j,k)-0.5)+
            XA_xm(j,k,i)*(-1./XA(j,k)/XA(j,k)*XA_xm(j,k,aa)));
          Dsum3Drho += S(j,k)*(XA_xm_rho(j,k,i)*(1./XA(j,k)-0.5)+XA_xm(j,k,i)*(-1./XA(j,k)/XA(j,k)*XAD(j,k)));
          Dsum3DT += S(j,k)*(XA_xm_T(j,k,i)*(1./XA(j,k)-0.5)+XA_xm(j,k,i)*(-1./XA(j,k)/XA(j,k)*XAT(j,k)));
        }
        sum2 += x[k]*sum3;
        for (auto aa = 0; aa < ncomp; aa++) 
        {
          auto deltaka = 0.;
          if (aa==k) deltaka = 1.;
          aux2Dxj[aa] += x[k]*aux3Dxj[aa]+deltaka*sum3;
        }
        Dsum2Drho += x[k]*Dsum3Drho;
        Dsum2DT += x[k]*Dsum3DT;
      }

      assoc.mu[i] = sum1+sum2;
      for (auto j = 0; j < ncomp; j++) mu_assocDxj(i,j) = auxDxj[j]+aux2Dxj[j];
      assoc.muD[i] = (Dsum1Drho+Dsum2Drho)*num_denD; // num_denD transforms derivative wrt numerical density into derivative wrt real density 
      assoc.muT[i] = Dsum1DT+Dsum2DT;
    }

    //Results.testVecDeriv = mu_assocDxj;
    //Results.testVec = mu_assoc;    

    // Calculating a_assoc - EQ. 1 (Tan et al. (2004)) and a_assocT
    auto sum1 = 0.;
    auto sum1D = 0.;
    auto sum1T = 0.;
    auto sum1TT = 0.;
    std::fill(auxDxj.begin(),auxDxj.end(),0.);
    for (auto i = 0; i < ncomp; i++) 
    {
      auto sum2 = 0.;
      auto sum2D = 0.;
      auto sum2T = 0.;
      auto sum2TT = 0.;
      std::fill(aux2Dxj.begin(),aux2Dxj.end(),0.);
      for (auto j = 0; j < s; j++) 
      {
        sum2 += S(j,i)*(log(XA(j,i)) - XA(j,i)/2. + 0.5);
        sum2D += S(j,i)*(1./XA(j,i)*XAD(j,i) - XAD(j,i)/2.);
        for (auto k = 0; k < ncomp; k++) 
        {
          aux2Dxj[k] +=  S(j,i)*(1./XA(j,i)*XA_xm(j,i,k) - XA_xm(j,i,k)/2.);
        }
        sum2T += S(j,i)*(1./XA(j,i)*XAT(j,i) - XAT(j,i)/2.);
        sum2TT += S(j,i)*(XATT(j,i)*(1./XA(j,i)-0.5)-XAT(j,i)*XAT(j,i)/XA(j,i)/XA(j,i));
      }
      sum1 += x[i]*sum2;
      sum1D += x[i]*sum2D;
      for (auto j = 0; j < ncomp; j++) 
      {
        auto deltaji = 0.;
        if (j==i) deltaji = 1.;
        auxDxj[j] += x[i]*aux2Dxj[j]+deltaji*sum2;
      }     
      sum1T += x[i]*sum2T;
      sum1TT += x[i]*sum2TT;
    }
    assoc.a = sum1; 
    assoc.aD = sum1D*num_denD; // *num_denD Transforms derivative wrt numerical density to derivative wrt rho (mol/m³)
    for (auto j = 0; j < ncomp; j++) 
    {
      a_assocDxj[j] = auxDxj[j];
    }
    assoc.aT = sum1T; // Derivative of a_assoc wrt temperature 
    assoc.aTT = sum1TT; // Second derivative of a_assoc wrt temperature 

    //Results.testVecDeriv = a_assocDxj;
    //Results.testVec[0] = a_assoc;

    // Calculating Zassoc - EQ. A10 (Chapman et al. (1990))
    for (auto i = 0; i < ncomp; i++)
    {
      assoc.Z += x[i]*assoc.mu[i];
      for (auto j = 0; j < ncomp; j++)
      {  
        auto deltaji = 0.;
        if (j==i) deltaji = 1.;
        assoc.Zx[j] += x[i]*mu_assocDxj(i,j)+deltaji*assoc.mu[i];      
      }
    }    
    assoc.Z -= assoc.a;
    for (auto j = 0; j < ncomp; j++) assoc.Zx[j] -= a_assocDxj[j];    

    //Results.testVecDeriv = ZassocDxj;
    //Results.testVec[0] = Zassoc;    

    // Calculating ZassocD
    for (auto i = 0; i < ncomp; i++){
      sum1 = 0.;
      for (auto k = 0; k < ncomp; k++){
        auto sum2 = 0.;
        for (auto j = 0; j < s; j++){
          sum2 += S(j,k)*(XA_xm_rho(j,k,i)*(1./XA(j,k)-0.5)-XA_xm(j,k,i)*XAD(j,k)/XA(j,k)/XA(j,k));
        }
        sum1 += x[k]*sum2;
      }      
      assoc.ZD += x[i]*sum1;
    }
    assoc.ZD *= num_denD; // Transform derivative wrt numerical density to derivative wrt rho (mol/m³)

    // Calculating ZassocDD
    for (auto i = 0; i < ncomp; i++){
      sum1 = 0.;
      for (auto k = 0; k < ncomp; k++){
        auto sum2 = 0.;
        for (auto j = 0; j < s; j++){
          sum2 += S(j,k)*(XA_xm_rho_rho(j,k,i)*(1./XA(j,k)-0.5)-2./XA(j,k)/XA(j,k)*XAD(j,k)*XA_xm_rho(j,k,i)+
            XA_xm(j,k,i)*(2.*XAD(j,k)*XAD(j,k)/XA(j,k)/XA(j,k)/XA(j,k)-
            XADD(j,k)/XA(j,k)/XA(j,k)));
        }
        sum1 += x[k]*sum2;
      }      
      assoc.ZDD += x[i]*sum1;
    }
    assoc.ZDD *= num_denD*num_denD; // Transform derivative wrt numerical density to derivative wrt rho (mol/m³)       

    // Calculating ZassocDDD
    for (auto i = 0; i < ncomp; i++){
      sum1 = 0.;
      for (auto k = 0; k < ncomp; k++){
        auto sum2 = 0.;
        for (auto j = 0; j < s; j++)
        {
          sum2 += S(j,k)*(XA_xm_rho_rho_rho(j,k,i)*(1./XA(j,k)-0.5)-3./XA(j,k)/XA(j,k)*XAD(j,k)*XA_xm_rho_rho(j,k,i)+
            3.*XA_xm_rho(j,k,i)/XA(j,k)/XA(j,k)*(2.*XAD(j,k)*XAD(j,k)/XA(j,k)-XADD(j,k))+
            6.*XA_xm(j,k,i)*XAD(j,k)/XA(j,k)/XA(j,k)/XA(j,k)*(XADD(j,k)-XAD(j,k)*XAD(j,k)/XA(j,k))-
            XA_xm(j,k,i)/XA(j,k)/XA(j,k)*XADDD(j,k));
        }
        sum1 += x[k]*sum2;
      }      
      assoc.ZDDD += x[i]*sum1;
    }
    assoc.ZDDD *= num_denD*num_denD*num_denD; // Transform derivative wrt numerical density to derivative wrt rho (mol/m³) 

    // Calculating ZassocT
    for (auto i = 0; i < ncomp; i++){
      sum1 = 0.;
      for (auto k = 0; k < ncomp; k++){
        auto sum2 = 0.;
        for (auto j = 0; j < s; j++){
          sum2 += S(j,k)*(XA_xm_T(j,k,i)*(1./XA(j,k)-0.5)-XA_xm(j,k,i)*XAT(j,k)/XA(j,k)/XA(j,k));
        }
        sum1 += x[k]*sum2;
      }      
      assoc.ZT += x[i]*sum1;
    }

    // Calculating ZassocTT
    for (auto i = 0; i < ncomp; i++){
      sum1 = 0.;
      for (auto k = 0; k < ncomp; k++){
        auto sum2 = 0.;
        for (auto j = 0; j < s; j++){
          sum2 += S(j,k)*(XA_xm_T_T(j,k,i)*(1./XA(j,k)-0.5)-2./XA(j,k)/XA(j,k)*XAT(j,k)*XA_xm_T(j,k,i)+
            XA_xm(j,k,i)*(2.*XAT(j,k)*XAT(j,k)/XA(j,k)/XA(j,k)/XA(j,k)-
            XATT(j,k)/XA(j,k)/XA(j,k)));
        }
        sum1 += x[k]*sum2;
      }      
      assoc.ZTT += x[i]*sum1;
    }    

  } // end association term

}

auto dispersion(double T, double rho, 
  Vec<double> &x, param &parameters, int ncomp,const int &ncompChangeSigma,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  disp.setElementsZero();
  std::fill(mu_dispDxj.begin(), mu_dispDxj.end(), 0.);

  /*SummingVector5.resize(6);
  for (auto i = 0; i < 6; i++) SummingVector5[i].resize(ncomp*ncomp);
  for (auto i = 0; i < 6; i++) 
  {
    for (auto j = 0; j < ncomp*ncomp; j++) SummingVector5[i][j] = 0.;
  }  

  SummingVectork1.resize(ncomp);
  SummingVectork2.resize(ncomp); 
  for (auto i = 0; i < ncomp; i++) 
  {
    SummingVectork1[i].resize(ncomp*ncomp); 
    SummingVectork2[i].resize(ncomp*ncomp);  
  }
  for (auto i = 0; i < ncomp; i++) 
  {
    for (auto j = 0; j < ncomp*ncomp; j++) SummingVectork1[i][j] = 0.;
    for (auto j = 0; j < ncomp*ncomp; j++) SummingVectork2[i][j] = 0.;   
  }  

  SummingVectorm1.resize(ncomp*ncomp);
  SummingVectorm2.resize(ncomp*ncomp); 
  for (auto i = 0; i < ncomp*ncomp; i++) 
  {
    SummingVectorm1[i].resize(ncomp*ncomp); 
    SummingVectorm2[i].resize(ncomp*ncomp);    
  }  
  for (auto i = 0; i < ncomp*ncomp; i++) 
  {
    for (auto j = 0; j < ncomp*ncomp; j++) SummingVectorm1[i][j] = 0.;
    for (auto j = 0; j < ncomp*ncomp; j++) SummingVectorm2[i][j] = 0.;    
  }    */

  auto m2epsilonsigma3 = 0.;
  auto m2epsilonsigma3T = 0.; // derivative of m2epsilonsigma3 wrt T
  auto m2epsilonsigma3TT = 0.; // second derivative of m2epsilonsigma3 wrt T
  auto m2epsilon2sigma3 = 0.; 
  auto m2epsilon2sigma3T = 0.; // derivative of m2epsilon2sigma3 wrt T
  auto m2epsilon2sigma3TT = 0.; // derivative of m2epsilon2sigma3 wrt T

  // Calculation of m2epsilonsigma3 and m2epsilon2sigma3 (and its derivatives),
  // Calculation of epsilon_ij and sigma_ij
  auto idx = 0;
  std::fill(m2epsilonsigma3Dxk.begin(),m2epsilonsigma3Dxk.end(),0.);
  std::fill(m2epsilon2sigma3Dxk.begin(),m2epsilon2sigma3Dxk.end(),0.);
  std::fill(m2epsilonsigma3D2xkxm.begin(),m2epsilonsigma3D2xkxm.end(),0.);
  std::fill(m2epsilon2sigma3D2xkxm.begin(),m2epsilon2sigma3D2xkxm.end(),0.);

  #ifdef kijAsFuncOfTemp
    // Fall back to a temperature-independent kij matrix when no callback is provided.
    if (kij_function_of_T == nullptr)
    {
      std::fill(kijT.begin(), kijT.end(), 0.);
      std::fill(kijTT.begin(), kijTT.end(), 0.);
    }
    else
    {
      kij_function_of_T(T,components,parameters.kij,kijT,kijTT,ncomp);
    }
  #endif  

  for (auto i = 0; i < ncomp; i++)
  {
    for (auto j = 0; j < ncomp; j++)
    {

      // Calculation of m2epsilonsigma3 and m2epsilon2sigma3 (and its derivatives),
      // Calculation of epsilon_ij and sigma_ij      
      sigma_ij[idx] = (sigma(i) + sigma(j))/2.; // EQ. 23  
      if (!parameters.charge.empty()) epsilon_ij[idx] = (charge(i)*charge(j) <= 0) ? sqrt(epsilon(i) * epsilon(j)) * (1. - k_ij(idx)) : 0.0 ; // EQ. 24 in Gross and Sadowski (2001), for two cations or two anions e_ij is kept at zero to avoid dispersion between like ions (see Held et al. 2014)     
      else epsilon_ij[idx] = sqrt(epsilon(i) * epsilon(j)) * (1. - k_ij(idx)); // EQ. 24 in Gross and Sadowski (2001)     
      auto aux = x[i]*x[j]*m(i)*m(j)*epsilon_ij[idx]*(sigma_ij[idx]*sigma_ij[idx]*sigma_ij[idx])/T;
      // 0 - Summing Analysis
      m2epsilonsigma3 +=  aux;// EQ. A12
      //SummingVector5[0][idx] = m2epsilonsigma3; 
      // 1 - Summing Analysis
      m2epsilonsigma3T -= aux/T; 
      //SummingVector5[1][idx] = m2epsilonsigma3T; 
      // 2 - Summing Analysis
      m2epsilonsigma3TT += 2.*aux/T/T;  
      //SummingVector5[2][idx] = m2epsilonsigma3TT; 
      auto aux2 = x[i]*x[j]*m(i)*m(j)*((epsilon_ij[idx]/T)*(epsilon_ij[idx]/T))*(sigma_ij[idx]*sigma_ij[idx]*sigma_ij[idx]);       
      // 3 - Summing Analysis
      m2epsilon2sigma3 +=  aux2;// EQ. A13
      //SummingVector5[3][idx] = m2epsilon2sigma3;
      // 4 - Summing Analysis
      m2epsilon2sigma3T -= 2.*aux2/T; 
      //SummingVector5[4][idx] = m2epsilon2sigma3T;
      // 5 - Summing Analysis
      m2epsilon2sigma3TT += 6.*aux2/T/T;     
      //SummingVector5[5][idx] = m2epsilon2sigma3TT;

      // Cancel the mole-fraction product analytically when either species is absent.
      // This keeps first and second derivatives finite at the exact dilute limit.
      auto divisor = x[i] * x[j];
      auto derivative_weight = aux;
      auto derivative_weight2 = aux2;
      if (x[i] == 0.0 || x[j] == 0.0)
      {
        const auto sigma3 = sigma_ij[idx]*sigma_ij[idx]*sigma_ij[idx];
        derivative_weight = m(i)*m(j)*epsilon_ij[idx]*sigma3/T;
        derivative_weight2 = m(i)*m(j)*((epsilon_ij[idx]/T)*(epsilon_ij[idx]/T))*sigma3;
        divisor = 1.0;
      }
      auto idxm = -1;
      for (auto k = 0; k < ncomp; k++)
      {
        auto deltaik = 0.; auto deltajk = 0.;
        if (i==k) deltaik = 1.;
        if (j==k) deltajk = 1.;
        auto aux3 = (deltaik*x[j]+x[i]*deltajk)/divisor;
        // 6 - Summing Analysis
        m2epsilonsigma3Dxk[k] += derivative_weight*aux3;
        //SummingVectork1[k][idx] = m2epsilonsigma3Dxk[k];
        // 7 - Summing Analysis
        m2epsilon2sigma3Dxk[k] += derivative_weight2*aux3;
        //SummingVectork2[k][idx] = m2epsilon2sigma3Dxk[k];
        for (auto mm = 0; mm < ncomp; mm++)
        {
          idxm++;
          auto deltaim = 0.; auto deltajm = 0.;
          if (i==mm) deltaim = 1.;
          if (j==mm) deltajm = 1.;
          aux3 = (deltaik*deltajm+deltaim*deltajk)/divisor;
          // 8 - Summing Analysis
          m2epsilonsigma3D2xkxm(k,mm) += derivative_weight*aux3;
          //SummingVectorm1[idxm][idx] = m2epsilonsigma3D2xkxm(k,mm);
          // 9 - Summing Analysis
          m2epsilon2sigma3D2xkxm(k,mm) += derivative_weight2*aux3;
          //SummingVectorm2[idxm][idx] = m2epsilon2sigma3D2xkxm(k,mm);                  
        }
      }          
      idx++;  
    }
  } 
  /*std::cout << "\n\t\tSummingVector5 ratios Max/min" << std::endl;
  for (auto i = 0; i < 6; i++) ratioMaxMinValueOfVector(SummingVector5[i],i);
  std::cout << "\n\t\tSummingVectork1 ratios Max/min" << std::endl;
  for (auto i = 0; i < ncomp; i++) ratioMaxMinValueOfVector(SummingVectork1[i],i);
  std::cout << "\n\t\tSummingVectork2 ratios Max/min" << std::endl;
  for (auto i = 0; i < ncomp; i++) ratioMaxMinValueOfVector(SummingVectork2[i],i);
  std::cout << "\n\t\tSummingVectorm1 ratios Max/min" << std::endl;
  for (auto i = 0; i < ncomp*ncomp; i++) ratioMaxMinValueOfVector(SummingVectorm1[i],i);
  std::cout << "\n\t\tSummingVectorm2 ratios Max/min" << std::endl;
  for (auto i = 0; i < ncomp*ncomp; i++) ratioMaxMinValueOfVector(SummingVectorm2[i],i);  */    

  //Results.testVecDeriv = m2epsilonsigma3D2xkxm; 
  //Results.testVec = m2epsilonsigma3Dxk;   
  
  static double auxx,auxDbl,auxDbl1,auxDbl2,auxDblkij,auxSigmaij,auxEpsilonij;

  #ifdef SigmaAsFuncOfTemp
    idx = 0;
    for (auto i = 0; i < ncomp; i++)
    {
      for (auto j = 0; j < ncomp; j++)
      { 
        auxDbl = x[i]*x[j]*m(i)*m(j)*epsilon_ij[idx]; 
        sigma_ijT[idx] = (sigmaNewT[i] + sigmaNewT[j])/2.;
        sigma_ijTT[idx] = (sigmaNewTT[i] + sigmaNewTT[j])/2.;
        auxDbl1 = sigma_ij[idx]*sigma_ij[idx]*sigma_ijT[idx];
        auxDbl2 = 2.0*sigma_ij[idx]*sigma_ijT[idx]*sigma_ijT[idx]+sigma_ij[idx]*sigma_ij[idx]*sigma_ijTT[idx];
        m2epsilonsigma3T += auxDbl*3.0*auxDbl1/T;
        m2epsilonsigma3TT += 2.*auxDbl*(-1./T/T)*3.0*auxDbl1 + auxDbl/T*3.0*(auxDbl2);
        auxDbl *= epsilon_ij[idx];   
        m2epsilon2sigma3T += auxDbl*3.0*auxDbl1/T/T;  
        m2epsilon2sigma3TT += 2.*auxDbl*(-2./T/T/T)*3.0*auxDbl1 + auxDbl/T/T*3.0*(auxDbl2);
        idx++;   
      }
    }
  #endif

  #ifdef kijAsFuncOfTemp
    idx = 0;
    for (auto i = 0; i < ncomp; i++)
    {
      for (auto j = 0; j < ncomp; j++)
      { 
        auxSigmaij = (sigma(i)+sigma(j))/2.;
        auxEpsilonij = sqrt(epsilon(i)*epsilon(j));
        auxDblkij = x[i]*x[j]*m(i)*m(j)*auxSigmaij*auxSigmaij*auxSigmaij*auxEpsilonij/T; 
        m2epsilonsigma3T -= auxDblkij*kijT[idx];
        m2epsilonsigma3TT += -auxDblkij*kijTT[idx]+2.*auxDblkij*kijT[idx]/T;
        auxDblkij *= (auxEpsilonij/T);
        m2epsilon2sigma3T -= auxDblkij*2.*(1.-k_ij(idx))*kijT[idx];  
        m2epsilon2sigma3TT += auxDblkij*2.*(kijT[idx]*kijT[idx]-
          (1.-k_ij(idx))*kijTT[idx]+4./T*(1.-k_ij(idx))*kijT[idx]);
        idx++;
      }
    }
  #endif

  #ifdef kijAsFuncOfTemp 
    #ifdef SigmaAsFuncOfTemp
      idx = 0;
      for (auto i = 0; i < ncomp; i++)
      {
        for (auto j = 0; j < ncomp; j++)
        {     
          auxSigmaij = (sigma(i)+sigma(j))/2.;
          auxEpsilonij = sqrt(epsilon(i)*epsilon(j));
          auxx = x[i]*x[j]*m(i)*m(j)*auxEpsilonij/T*auxSigmaij*auxSigmaij*
            sigma_ijT[idx]*kijT[idx];
          m2epsilonsigma3TT -= auxx*6.;
          m2epsilon2sigma3TT -= auxx*12.*(auxEpsilonij/T)*(1.-k_ij(idx));
          idx++;
        }
      }      
    #endif
  #endif

  /*int nnn = 1;
  Vec<double> veccT(nnn), veccTT(nnn);
  //for (auto i = 0; i < nnn; i++) {disp.Z = m2epsilonsigma3; veccT[i] = m2epsilonsigma3T; veccTT[i] = m2epsilonsigma3TT;}
  for (auto i = 0; i < nnn; i++) {disp.Z = m2epsilon2sigma3; veccT[i] = m2epsilon2sigma3T; veccTT[i] = m2epsilon2sigma3TT;}
  printMatrixAs1DVector(veccT,nnn,1);
  printMatrixAs1DVector(veccTT,nnn,1);
  int aaa = 2;
  return;*/

  // Calculation of a and b vectors
  static double a[7]; 
  static double b[7]; 
  for (auto i = 0; i < 7; i++)
  {
    a[i] = a0[i] + (m_avg-1.)/m_avg*a1[i] + (m_avg-1.)/m_avg*(m_avg-2.)/m_avg*a2[i]; // EQ. A18
    for (auto j = 0; j < ncomp; j++)
    {
      aDxj(i,j) = m(j)/m_avg/m_avg*(a1[i]+(3.-4./m_avg)*a2[i]);
      for (auto k = 0; k < ncomp; k++) aD2xjxm(i,j,k) = -2.*m(k)*aDxj(i,j)/m_avg + 4.*a2[i]*m(j)*m(k)/m_avg/m_avg/m_avg/m_avg; 
    }
    b[i] = b0[i] + (m_avg-1.)/m_avg*b1[i] + (m_avg-1.)/m_avg*(m_avg-2.)/m_avg*b2[i]; // EQ. A19
    for (auto j = 0; j < ncomp; j++) 
    {
      bDxj(i,j) = m(j)/m_avg/m_avg*(b1[i]+(3.-4./m_avg)*b2[i]);
      for (auto k = 0; k < ncomp; k++) bD2xjxm(i,j,k) = -2.*m(k)*bDxj(i,j)/m_avg + 4.*b2[i]*m(j)*m(k)/m_avg/m_avg/m_avg/m_avg; 
    }
  } 

  //Results.testVecDeriv = bDxj; 
  //for (auto i = 0; i < 7; i++) Results.testVec[i] = b[i]; 
  //Results.testVecDeriv = aD2xjxm; 
  //Results.testVec = aDxj; 

  // Calculation of I1, I2 (and its derivatives)
  static double I1,I1D,I1DD,I1DDD,I1T,I1TT,I2,I2D,I2DD,I2DDD,I2T,I2TT,
    DI1,DI1D,DI1DD,DI1DDD,DI1T,DI1TT,DI2,DI2D,DI2DD,DI2DDD,DI2T,DI2TT;
  I1 = 0.;  // I1
  I1D = 0.; // derivative of I1 wrt rho
  I1DD = 0.; // second derivative of I1 wrt rho
  I1DDD = 0.; // third derivative of I1 wrt rho  
  I1T = 0.; // derivative of I1 wrt T
  I1TT = 0.; // second derivative of I1 wrt T
  I2 = 0.;  // I2
  I2D = 0.; // derivative of I2 wrt rho
  I2DD = 0.; // second derivative of I2 wrt rho
  I2DDD = 0.; // third derivative of I2 wrt rho   
  I2T = 0.; // derivative of I2 wrt T
  I2TT = 0.; // second derivative of I2 wrt T  
  DI1 = 0.; // DetaI1_Deta
  DI1D = 0.; // derivative of DI1 wrt rho
  DI1DD = 0.; // second derivative of DI1D wrt rho
  DI1DDD = 0.; // third derivative of DI1D wrt rho  
  DI1T = 0.; // derivative of DI1 wrt T
  DI1TT = 0.; // second derivative of DI1 wrt T
  DI2 = 0.; // DetaI2_Deta
  DI2D = 0.; // derivative of DI2 wrt rho
  DI2DD = 0.; // second derivative of DI2D wrt rho
  DI2DDD = 0.; // third derivative of DI2D wrt rho   
  DI2T = 0.; // derivative of DI2 wrt T 
  DI2TT = 0.; // second derivative of DI2 wrt T
  auto p_eta = 1.;
  auto p_eta1 = 1./eta;
  auto p_eta2 = 1./eta/eta;
  auto p_eta3 = 1./eta/eta/eta;
  std::fill(I1Dxj.begin(),I1Dxj.end(),0.);
  std::fill(I2Dxj.begin(),I2Dxj.end(),0.);
  std::fill(I1D2xjxm.begin(),I1D2xjxm.end(),0.);
  std::fill(I2D2xjxm.begin(),I2D2xjxm.end(),0.); 
  std::fill(DI1Dxj.begin(),DI1Dxj.end(),0.);
  std::fill(DI2Dxj.begin(),DI2Dxj.end(),0.);
  std::fill(DI1D2xjxm.begin(),DI1D2xjxm.end(),0.);
  std::fill(DI2D2xjxm.begin(),DI2D2xjxm.end(),0.);   
  auto eta2 = eta*eta;  auto eta3 = eta2*eta;  auto eta4 = eta3*eta;  auto eta5 = eta4*eta;  auto eta6 = eta5*eta;  
  auto eta7 = eta6*eta;  auto eta8 = eta7*eta;  auto eta9 = eta8*eta;  auto eta10 = eta9*eta;  
  for (auto i = 0; i < 7; i++) 
  {
    auto aux = a[i]*p_eta;
    I1 += aux; // EQ. A16
    for (auto j = 0; j < ncomp; j++) 
    {
      I1Dxj[j] += aDxj(i,j)*p_eta+a[i]*i*p_eta1*etaDxj[j]; 
      for (auto mm = 0; mm < ncomp; mm++) I1D2xjxm(j,mm) += p_eta2*(eta2*aD2xjxm(i,j,mm)+
        (-1 + i)*i*a[i]*etaDxj[j]*etaDxj[mm]+i*eta*(etaDxj[j]*aDxj(i,mm) + aDxj(i,j)*etaDxj[mm])); 
    }
    I1D += i*aux/eta*etaD;
    I1DD += i*a[i]*etaD*(-(p_eta2*etaD) + i*p_eta2*etaD) + i*a[i]*p_eta1*etaDD;
    I1DDD += 2*i*a[i]*(-(p_eta2*etaD) + i*p_eta2*etaD)*etaDD + i*a[i]*etaD*(-(etaD*(-2*p_eta3*etaD + i*p_eta3*etaD)) + 
      i*etaD*(-2*p_eta3*etaD + i*p_eta3*etaD) - p_eta2*etaDD + i*p_eta2*etaDD) + i*a[i]*p_eta1*etaDDD;
    I1T += i*aux/eta*etaT;
    I1TT += i*a[i]*etaT*(-(p_eta2*etaT) + i*p_eta2*etaT) + i*a[i]*p_eta1*etaTT;
    aux = b[i]*p_eta;
    I2 += aux; // EQ. A17
    for (auto j = 0; j < ncomp; j++) 
    {
      I2Dxj[j] += bDxj(i,j)*p_eta+b[i]*i*p_eta1*etaDxj[j]; 
      for (auto mm = 0; mm < ncomp; mm++) I2D2xjxm(j,mm) += p_eta2*(eta2*bD2xjxm(i,j,mm)+
        (-1 + i)*i*b[i]*etaDxj[j]*etaDxj[mm]+i*eta*(etaDxj[j]*bDxj(i,mm) + bDxj(i,j)*etaDxj[mm]));
    }        
    I2D += i*aux/eta*etaD;
    I2DD += i*b[i]*etaD*(-(p_eta2*etaD) + i*p_eta2*etaD) + i*b[i]*p_eta1*etaDD;
    I2DDD += 2*i*b[i]*(-(p_eta2*etaD) + i*p_eta2*etaD)*etaDD + i*b[i]*etaD*(-(etaD*(-2*p_eta3*etaD + i*p_eta3*etaD)) + 
      i*etaD*(-2*p_eta3*etaD + i*p_eta3*etaD) - p_eta2*etaDD + i*p_eta2*etaDD) + i*b[i]*p_eta1*etaDDD;    
    I2T += i*aux/eta*etaT;
    I2TT += i*b[i]*etaT*(-(p_eta2*etaT) + i*p_eta2*etaT) + i*b[i]*p_eta1*etaTT;
    aux =  a[i]*(i+1.)*p_eta;   
    DI1 += aux; // EQ. A29
    for (auto j = 0; j < ncomp; j++) 
    {
      DI1Dxj[j] += (i+1)*(p_eta*aDxj(i,j)+a[i]*i*p_eta1*etaDxj[j]); 
      for (auto mm = 0; mm < ncomp; mm++) DI1D2xjxm(j,mm) += (1 + i)*p_eta2*((eta2)*
      aD2xjxm(i,j,mm) + (-1 + i)*i*a[i]*etaDxj[j]*etaDxj[mm] + i*eta*(etaDxj[j]*aDxj(i,mm) + 
      aDxj(i,j)*etaDxj[mm]));
    }     
    DI1D += i*aux/eta*etaD;
    DI1DD += i*(1 + i)*a[i]*etaD*(-(p_eta2*etaD) + i*p_eta2*etaD) + i*(1 + i)*a[i]*p_eta1*etaDD; 
    DI1DDD += 2*i*(1 + i)*a[i]*(-(p_eta2*etaD) + i*p_eta2*etaD)*etaDD + i*(1 + i)*a[i]*etaD*(-(etaD*(-2*p_eta3*etaD + 
      i*p_eta3*etaD)) + i*etaD*(-2*p_eta3*etaD + i*p_eta3*etaD) - p_eta2*etaDD + i*p_eta2*etaDD) + i*(1 + i)*a[i]*p_eta1*etaDDD;
    DI1T += i*aux/eta*etaT;
    DI1TT += i*(1 + i)*a[i]*etaT*(-(p_eta2*etaT) + i*p_eta2*etaT) + i*(1 + i)*a[i]*p_eta1*etaTT; 
    aux = b[i]*(i+1.)*p_eta;
    DI2 += aux; // EQ. A30
    for (auto j = 0; j < ncomp; j++) 
    {
      DI2Dxj[j] += (i+1)*(p_eta*bDxj(i,j)+b[i]*i*p_eta1*etaDxj[j]); 
      for (auto mm = 0; mm < ncomp; mm++) DI2D2xjxm(j,mm) += (1 + i)*p_eta2*((eta2)*
      bD2xjxm(i,j,mm) + (-1 + i)*i*b[i]*etaDxj[j]*etaDxj[mm] + i*eta*(etaDxj[j]*bDxj(i,mm) + 
      bDxj(i,j)*etaDxj[mm]));
    }     
    DI2D += i*aux/eta*etaD;
    DI2DD += i*(1 + i)*b[i]*etaD*(-(p_eta2*etaD) + i*p_eta2*etaD) + i*(1 + i)*b[i]*p_eta1*etaDD;
    DI2DDD += 2*i*(1 + i)*b[i]*(-(p_eta2*etaD) + i*p_eta2*etaD)*etaDD + i*(1 + i)*b[i]*etaD*(-(etaD*(-2*p_eta3*etaD + 
      i*p_eta3*etaD)) + i*etaD*(-2*p_eta3*etaD + i*p_eta3*etaD) - p_eta2*etaDD + i*p_eta2*etaDD) + i*(1 + i)*b[i]*p_eta1*etaDDD;
    DI2T += i*aux/eta*etaT;
    DI2TT += i*(1 + i)*b[i]*etaT*(-(p_eta2*etaT) + i*p_eta2*etaT) + i*(1 + i)*b[i]*p_eta1*etaTT;
    p_eta*=eta;
    p_eta1*=eta;
    p_eta2*=eta;
    p_eta3*=eta;
  }

  //Results.testVecDeriv = DI1Dxj; 
  //Results.testVec[0] = DI1;   
  //Results.testVecDeriv = DI1D2xjxm; 
  //Results.testVec = DI1Dxj;   

  // Calculation of C1, C2 (and its derivatives)
  static double C1,C1D,C1DD,C1DDD,C1T,C1TT,C2,C2D,C2DD,C2DDD,C2T,C2TT;
  C1 = 1./(1. + m_avg*(8.*eta-2.*eta2)/((1.-eta)*(1.-eta)*(1.-eta)*(1.-eta)) + 
      (1.-m_avg)*(20.*eta-27.*eta2+12.*(eta3)-2.*(eta4))/((1.-eta)*(2.-eta)*(1.-eta)*(2.-eta))); // EQ. A11
  
  C1D =  (-2*(-2 + eta)*((eta-1.)*(eta-1.)*(eta-1.))*(((eta-1.)*(eta-1.))*(20 - 24*eta + 6*(eta2) + 
      (eta3)) + m_avg*(12 + 96*eta - 186*(eta2) + 115*(eta3) - 26*(eta4) + 
      (eta5)))*etaD)/((((eta-1.)*(eta-1.))*(-4 - 8*eta + 14*(eta2) - 6*(eta3) + 
      (eta4)) - m_avg*eta*(12 + 27*eta - 70*(eta2) + 51*(eta3) - 16*(eta4) + 
      2*(eta5)))*(((eta-1.)*(eta-1.))*(-4 - 8*eta + 14*(eta2) - 6*(eta3) + 
      (eta4)) - m_avg*eta*(12 + 27*eta - 70*(eta2) + 51*(eta3) - 16*(eta4) + 
      2*(eta5))));  // derivative of C1 wrt rho

  C1DD =  (-2*((eta-1.)*(eta-1.))*(-((-(((1.-eta)*(1.-eta)*(1.-eta)*(1.-eta))*(-1072 + 3936*eta - 6456*(eta2) + 6200*(eta3) - 3744*(eta4) + 
      1368*(eta5) - 250*(eta6) + 6*(eta7) + 3*(eta8))) + m_avg*((eta-1.)*(eta-1.))*(528 + 8208*eta - 39252*(eta2) + 
      77200*(eta3) - 88460*(eta4) + 65596*(eta5) - 32137*(eta6) + 10004*(eta7) - 1756*(eta8) + 120*(eta9) + 3*(eta10)) + (m_avg*m_avg)*(576 + 5040*eta + 8172*(eta2) - 95280*(eta3) + 233112*(eta4) - 311268*(eta5) + 269557*(eta6) - 160048*(eta7) + 65442*(eta8) - 17812*(eta9) + 2971*(eta10) - 252*(eta10*eta) + 6*(eta10*eta2)))*(etaD*etaD)) + 
      (2 - 3*eta + (eta2))*(-(((1.-eta)*(1.-eta)*(1.-eta)*(1.-eta))*(-80 - 64*eta + 448*(eta2) - 508*(eta3) + 240*(eta4) - 
      46*(eta5) + (eta7))) + m_avg*((eta-1.)*(eta-1.))*(48 + 720*eta + 108*(eta2) - 4276*(eta3) + 6858*(eta4) - 4963*(eta5) + 1908*(eta6) - 378*(eta7) + 28*(eta8) + (eta9)) + (m_avg*m_avg)*eta*(144 + 1476*eta - 480*(eta2) - 9750*(eta3) + 
      20517*(eta4) - 19738*(eta5) + 10880*(eta6) - 3608*(eta7) + 697*(eta8) - 68*(eta9) + 2*(eta10)))*etaDD))/
      ((-(((eta-1.)*(eta-1.))*(-4 - 8*eta + 14*(eta2) - 6*(eta3) + (eta4))) + m_avg*eta*(12 + 27*eta - 70*(eta2) + 51*(eta3) - 16*(eta4) + 2*(eta5)))*(-(((eta-1.)*(eta-1.))*(-4 - 8*eta + 14*(eta2) - 6*(eta3) + (eta4))) + m_avg*eta*(12 + 27*eta - 70*(eta2) + 51*(eta3) - 16*(eta4) + 2*(eta5)))*(-(((eta-1.)*(eta-1.))*(-4 - 8*eta + 14*(eta2) - 6*(eta3) + (eta4))) + m_avg*eta*(12 + 27*eta - 70*(eta2) + 51*(eta3) - 16*(eta4) + 2*(eta5))));  // second derivative of C1 wrt rho

  C1DDD = (-2*(-1 + eta)*(12*(-2 + eta)*(((-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta))*
    (1728 - 5936*eta + 9376*(eta2) - 8936*(eta3) + 5752*(eta4) - 2600*(eta5) + 784*(eta6) - 128*(eta7) + 4*(eta8) + 
    (eta9)) - m_avg*((-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta))*(-592 - 20848*eta + 86904*(eta2) - 161556*(eta3) + 181188*(eta4) - 
    137532*(eta5) + 74378*(eta6) - 28687*(eta7) + 7428*(eta8) - 1102*(eta9) + 56*(eta10) + 3*(eta10*eta)) + 
    (m_avg*m_avg)*((-1 + eta)*(-1 + eta))*(144 + 6864*eta + 50652*(eta2) - 527612*(eta3) + 1780992*(eta4) - 3404740*(eta5) + 4322670*(eta6) - 3928155*(eta7) + 
    2658426*(eta8) - 1363355*(eta9) + 528174*(eta10) - 150445*(eta10*eta) + 29674*(eta10*eta2) - 3597*(eta10*eta3) + 200*(eta10*eta4)) + 
    2*(m_avg*m_avg*m_avg)*(432 + 4536*eta + 9630*(eta2) - 28836*(eta3) - 279732*(eta4) + 1417776*(eta5) - 3227854*(eta6) + 4647053*(eta7) - 4730052*(eta8) + 3588948*(eta9) - 
    2084234*(eta10) + 934340*(eta10*eta) - 320758*(eta10*eta2) + 82110*(eta10*eta3) - 14884*(eta10*eta4) + 1739*(eta10*eta5) - 108*(eta10*eta6) + 2*(eta10*eta7)))*(etaD*etaD*etaD) - 
    3*(-1 + eta)*(((-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta))*(4288 - 7168*eta - 20672*(eta2) + 88384*(eta3) - 149696*(eta4) + 
    153952*(eta5) - 106016*(eta6) + 49792*(eta7) - 15512*(eta8) + 2928*(eta9) - 244*(eta10) - 12*(eta10*eta) + 3*(eta10*eta2)) - 
    3*m_avg*((-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta))*(-704 - 16640*eta + 39008*(eta2) + 73600*(eta3) - 430704*(eta4) + 854032*(eta5) - 
    1016720*(eta6) + 822256*(eta7) - 470152*(eta8) + 190604*(eta9) - 53394*(eta10) + 9676*(eta10*eta) - 959*(eta10*eta2) + 
    22*(eta10*eta3) + 3*(eta10*eta4)) + 3*(m_avg*m_avg)*((-1 + eta)*(-1 + eta))*(768 + 10368*eta + 59232*(eta2) - 223072*(eta3) - 198524*(eta4) + 
    2059472*(eta5) - 4797576*(eta6) + 6509088*(eta7) -6019223*(eta8) + 4011784*(eta9) - 1962780*(eta10) + 
    702204*(eta10*eta) - 179371*(eta10*eta2) + 31076*(eta10*eta3) - 3282*(eta10*eta4) + 160*(eta10*eta5)) + (m_avg*m_avg*m_avg)*eta*(6912 + 76032*eta + 193824*(eta2) - 1246140*(eta3) - 
    99432*(eta4) + 9565692*(eta5) - 26467344*(eta6) + 40575759*(eta7) - 42200002*(eta8) + 31950469*(eta9) - 
    18124108*(eta10) + 7761457*(eta10*eta) - 2490282*(eta10*eta2) + 585199*(eta10*eta3) - 96432*(eta10*eta4) + 10280*(eta10*eta5) - 600*(eta10*eta6) + 12*(eta10*eta7)))*etaD*etaDD + 
    (-2 + eta)*((-1 + eta)*(-1 + eta))*(((-1 + eta)*(-1 + eta))*(20 - 24*eta + 6*(eta2) + (eta3)) +m_avg*(12 + 96*eta - 186*(eta2) + 115*(eta3) - 26*(eta4) + 
    (eta5)))*(((-1 + eta)*(-1 + eta))*(-4 - 8*eta + 14*(eta2) - 6*(eta3) + (eta4)) - m_avg*eta*(12 + 27*eta - 70*(eta2) + 51*(eta3) - 16*(eta4) + 
    2*(eta5))*((-1 + eta)*(-1 + eta))*(-4 - 8*eta + 14*(eta2) - 6*(eta3) + (eta4)) - m_avg*eta*(12 + 27*eta - 70*(eta2) + 51*(eta3) - 16*(eta4) + 
    2*(eta5)))*etaDDD))/((((-1 + eta)*(-1 + eta))*(-4 - 8*eta + 14*(eta2) - 6*(eta3) + (eta4)) -m_avg*eta*(12 + 27*eta - 70*(eta2) + 51*(eta3) - 16*(eta4) + 
    2*(eta5)))*(((-1 + eta)*(-1 + eta))*(-4 - 8*eta + 14*(eta2) - 6*(eta3) + (eta4)) - m_avg*eta*(12 + 27*eta - 70*(eta2) + 51*(eta3) - 16*(eta4) + 
    2*(eta5)))*(((-1 + eta)*(-1 + eta))*(-4 - 8*eta + 14*(eta2) - 6*(eta3) + (eta4)) - m_avg*eta*(12 + 27*eta - 70*(eta2) + 51*(eta3) - 16*(eta4) + 
    2*(eta5)))*(((-1 + eta)*(-1 + eta))*(-4 - 8*eta + 14*(eta2) - 6*(eta3) + (eta4)) - m_avg*eta*(12 + 27*eta - 70*(eta2) + 51*(eta3) - 16*(eta4) + 2*(eta5)))); // third derivative of C1 wrt rho

  C1T =  (-2*(-2 + eta)*((eta-1.)*(eta-1.)*(eta-1.))*(((eta-1.)*(eta-1.))*(20 - 24*eta + 6*(eta2) + (eta3)) + 
      m_avg*(12 + 96*eta - 186*(eta2) + 115*(eta3) - 26*(eta4) + (eta5)))*
      etaT)/((((eta-1.)*(eta-1.))*(-4 - 8*eta + 14*(eta2) - 6*(eta3) + (eta4)) - 
      m_avg*eta*(12 + 27*eta - 70*(eta2) + 51*(eta3) - 16*(eta4) + 2*(eta5)))*(((eta-1.)*(eta-1.))*(-4 - 8*eta + 14*(eta2) - 6*(eta3) + (eta4)) - 
      m_avg*eta*(12 + 27*eta - 70*(eta2) + 51*(eta3) - 16*(eta4) + 2*(eta5))));  // derivative of C1 wrt T
  
  C1TT = (-2*((eta-1.)*(eta-1.))*(-((-(((1.-eta)*(1.-eta)*(1.-eta)*(1.-eta))*(-1072 + 3936*eta - 6456*(eta2) + 6200*(eta3) - 3744*(eta4) + 
      1368*(eta5) - 250*(eta6) + 6*(eta7) + 3*(eta8))) + m_avg*((eta-1.)*(eta-1.))*(528 + 8208*eta - 39252*(eta2) + 
      77200*(eta3) - 88460*(eta4) + 65596*(eta5) - 32137*(eta6) + 10004*(eta7) - 1756*(eta8) + 120*(eta9) + 3*(eta10)) + (m_avg*m_avg)*(576 + 5040*eta + 8172*(eta2) - 95280*(eta3) + 233112*(eta4) - 311268*(eta5) + 269557*(eta6) - 160048*(eta7) + 65442*(eta8) - 17812*(eta9) + 2971*(eta10) - 252*(eta10*eta) + 6*(eta10*eta2)))*(etaT*etaT)) + 
      (2 - 3*eta + (eta2))*(-(((1.-eta)*(1.-eta)*(1.-eta)*(1.-eta))*(-80 - 64*eta + 448*(eta2) - 508*(eta3) + 240*(eta4) - 
      46*(eta5) + (eta7))) + m_avg*((eta-1.)*(eta-1.))*(48 + 720*eta + 108*(eta2) - 4276*(eta3) + 6858*(eta4) - 4963*(eta5) + 1908*(eta6) - 378*(eta7) + 28*(eta8) + (eta9)) + (m_avg*m_avg)*eta*(144 + 1476*eta - 480*(eta2) - 9750*(eta3) + 
      20517*(eta4) - 19738*(eta5) + 10880*(eta6) - 3608*(eta7) + 697*(eta8) - 68*(eta9) + 2*(eta10)))*etaTT))/
      ((-(((eta-1.)*(eta-1.))*(-4 - 8*eta + 14*(eta2) - 6*(eta3) + (eta4))) + m_avg*eta*(12 + 27*eta - 70*(eta2) + 51*(eta3) - 16*(eta4) + 2*(eta5)))*(-(((eta-1.)*(eta-1.))*(-4 - 8*eta + 14*(eta2) - 6*(eta3) + (eta4))) + m_avg*eta*(12 + 27*eta - 70*(eta2) + 51*(eta3) - 16*(eta4) + 2*(eta5)))*(-(((eta-1.)*(eta-1.))*(-4 - 8*eta + 14*(eta2) - 6*(eta3) + (eta4))) + m_avg*eta*(12 + 27*eta - 70*(eta2) + 51*(eta3) - 16*(eta4) + 2*(eta5)))); // second derivative of C1 wrt T

  C2 = -1.*C1*C1*(m_avg*(-4.*eta2+20.*eta+8.)/((1.-eta)*(1.-eta)*(1.-eta)*(1.-eta)*(1.-eta)) + 
      (1.-m_avg)*(2.*(eta3)+12.*eta2-48.*eta+40.)/((1.-eta)*(2.-eta)*(1.-eta)*(2.-eta)*(1.-eta)*(2.-eta))); // EQ. A31

  C2D = (2*C1*(-2*(2 - 3*eta + (eta2))*(((eta-1.)*(eta-1.))*(20 - 24*eta + 6*(eta2) + (eta3)) + 
      m_avg*(12 + 96*eta - 186*(eta2) + 115*(eta3) - 26*(eta4) + (eta5)))*C1D + 
      3*C1*(((eta-1.)*(eta-1.))*(-44 + 80*eta - 48*(eta2) + 8*(eta3) + (eta4)) + m_avg*(-116 - 40*eta + 428*(eta2) - 456*(eta3) + 
      197*(eta4) - 34*(eta5) + (eta6)))*etaD))/(((-2 + eta)*(-2 + eta)*(-2 + eta)*(-2 + eta))*((-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta))); // derivative of C2 wrt rho

  C2DD = (-4*((2 - 3*eta + (eta2))*(2 - 3*eta + (eta2)))*(((eta-1.)*(eta-1.))*(20 - 24*eta + 6*(eta2) + (eta3)) + 
      m_avg*(12 + 96*eta - 186*(eta2) + 115*(eta3) - 26*(eta4) + (eta5)))*(C1D*C1D) + 
      24*C1*(2 - 3*eta + (eta2))*(((eta-1.)*(eta-1.))*(-44 + 80*eta - 48*(eta2) + 8*(eta3) + (eta4)) + m_avg*(-116 - 40*eta + 428*(eta2) - 
      456*(eta3) + 197*(eta4) - 34*(eta5) + (eta6)))*C1D*etaD - 2*C1*(2*((2 - 3*eta + (eta2))*(2 - 3*eta + (eta2)))*(((eta-1.)*(eta-1.))*(20 - 24*eta + 6*(eta2) + (eta3)) + 
      m_avg*(12 + 96*eta - 186*(eta2) + 115*(eta3) - 26*(eta4) + (eta5)))*C1DD + 3*C1*(4*(((eta-1.)*(eta-1.))*(92 - 220*eta + 200*(eta2) - 
      80*(eta3) + 10*(eta4) + (eta5)) + m_avg*(484 - 588*eta - 476*(eta2) + 1260*(eta3) - 910*(eta4) + 301*(eta5) - 
      42*(eta6) + (eta7)))*(etaD*etaD) - (2 - 3*eta + (eta2))*(((eta-1.)*(eta-1.))*(-44 + 80*eta - 48*(eta2) + 8*(eta3) + (eta4)) + 
      m_avg*(-116 - 40*eta + 428*(eta2) - 456*(eta3) + 197*(eta4) - 34*(eta5) + (eta6)))*etaDD)))/(((-2 + eta)*(-2 + eta)*(-2 + eta)*(-2 + eta)*(-2 + eta))*((-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta))); // second derivative of C2 wrt rho

  C2DDD = (36*(((-1 + eta)*(-1 + eta))*(-44 + 80*eta - 48*(eta2) + 8*(eta3) + (eta4)) + m_avg*(-116 - 40*eta + 428*(eta2) - 456*(eta3) + 197*(eta4) - 
    34*(eta5) + (eta6)))*etaD*((C1D*C1D) + C1*C1DD))/(((-2 + eta)*(-2 + eta)*(-2 + eta)*(-2 + eta))*((-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta))) + (36*C1*C1D*(-4*(((-1 + eta)*(-1 + eta))*
    (92 - 220*eta + 200*(eta2) - 80*(eta3) + 10*(eta4) + (eta5))+ m_avg*(484 - 588*eta - 476*(eta2) + 1260*(eta3) - 910*(eta4) + 301*(eta5) - 42*(eta6) + (eta7)))*(etaD*etaD) + 
    (2 - 3*eta + (eta2))*(((-1 + eta)*(-1 + eta))*(-44 + 80*eta - 48*(eta2) + 8*(eta3) + (eta4)) + m_avg*(-116 - 40*eta + 428*(eta2) - 456*(eta3) + 197*(eta4) - 
    34*(eta5) + (eta6)))*etaDD))/(((-2 + eta)*(-2 + eta)*(-2 + eta)*(-2 + eta)*(-2 + eta))*((-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta))) - 2*((4*m_avg*(-2 - 5*eta + (eta2)))/((-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)) - 
    (2*(-1 + m_avg)*(20 - 24*eta + 6*(eta2) + (eta3)))/(((-2 + eta)*(-2 + eta)*(-2 + eta))*((-1 + eta)*(-1 + eta)*(-1 + eta))))*(3*C1D*C1DD + C1*C1DDD) + 
    (6*(C1*C1)*(20*(((-1 + eta)*(-1 + eta))*(-188 + 552*eta - 660*(eta2) + 400*(eta3) - 120*(eta4) + 12*(eta5) + (eta6)) + 
    m_avg*(-1604 + 3424*eta - 1568*(eta2) - 2016*(eta3) + 2940*(eta4) - 1596*(eta5) + 427*(eta6) - 50*(eta7) + (eta8)))*(etaD*etaD*etaD) - 
    12*(2 - 3*eta + (eta2))*(((-1 + eta)*(-1 + eta))*(92 - 220*eta + 200*(eta2) - 80*(eta3) + 10*(eta4) + (eta5))+ m_avg*(484 - 588*eta - 476*(eta2) + 1260*(eta3) - 910*(eta4) + 
    301*(eta5) - 42*(eta6) + (eta7)))*etaD*etaDD + ((2 - 3*eta + (eta2))*(2 - 3*eta + (eta2)))*
    (((-1 + eta)*(-1 + eta))*(-44 + 80*eta - 48*(eta2) + 8*(eta3) + (eta4)) + m_avg*(-116 - 40*eta + 428*(eta2) - 456*(eta3) + 197*(eta4) - 
    34*(eta5) + (eta6)))*etaDDD))/(((-2 + eta)*(-2 + eta)*(-2 + eta)*(-2 + eta)*(-2 + eta)*(-2 + eta))*((-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta))); // third derivative of C2 wrt rho
  
  C2T = (2*C1*(-2*(2 - 3*eta + (eta2))*(((eta-1.)*(eta-1.))*
      (20 - 24*eta + 6*(eta2) + (eta3)) + m_avg*(12 + 96*eta - 186*(eta2) + 115*(eta3) - 26*(eta4) + (eta5)))*
      C1T + 3*C1*(((eta-1.)*(eta-1.))*(-44 + 80*eta - 48*(eta2) + 8*(eta3) + (eta4)) + 
      m_avg*(-116 - 40*eta + 428*(eta2) - 456*(eta3) + 197*(eta4) - 
      34*(eta5) + (eta6)))*etaT))/(((-2 + eta)*(-2 + eta)*(-2 + eta)*(-2 + eta))*((-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta))); // derivative of C2 wrt T   

  C2TT = (-4*((2 - 3*eta + (eta2))*(2 - 3*eta + (eta2)))*(((eta-1.)*(eta-1.))*(20 - 24*eta + 6*(eta2) + (eta3)) + 
      m_avg*(12 + 96*eta - 186*(eta2) + 115*(eta3) - 26*(eta4) + (eta5)))*(C1T*C1T) + 
      24*C1*(2 - 3*eta + (eta2))*(((eta-1.)*(eta-1.))*(-44 + 80*eta - 48*(eta2) + 8*(eta3) + (eta4)) + m_avg*(-116 - 40*eta + 428*(eta2) - 
      456*(eta3) + 197*(eta4) - 34*(eta5) + (eta6)))*C1T*etaT - 2*C1*(2*((2 - 3*eta + (eta2))*(2 - 3*eta + (eta2)))*(((eta-1.)*(eta-1.))*(20 - 24*eta + 6*(eta2) + (eta3)) + 
      m_avg*(12 + 96*eta - 186*(eta2) + 115*(eta3) - 26*(eta4) + (eta5)))*C1TT + 3*C1*(4*(((eta-1.)*(eta-1.))*(92 - 220*eta + 200*(eta2) - 
      80*(eta3) + 10*(eta4) + (eta5)) + m_avg*(484 - 588*eta - 476*(eta2) + 1260*(eta3) - 910*(eta4) + 301*(eta5) - 
      42*(eta6) + (eta7)))*(etaT*etaT) - (2 - 3*eta + (eta2))*(((eta-1.)*(eta-1.))*(-44 + 80*eta - 48*(eta2) + 8*(eta3) + (eta4)) + 
      m_avg*(-116 - 40*eta + 428*(eta2) - 456*(eta3) + 197*(eta4) - 34*(eta5) + (eta6)))*etaTT)))/(((-2 + eta)*(-2 + eta)*(-2 + eta)*(-2 + eta)*(-2 + eta))*((-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta))); // second derivative of C2 wrt T


  // Calculating derivatives of C1 and C2 wrt molar fraction
  for (auto k = 0; k < ncomp; k++) 
  {
    C1Dxk[k] = C2*etaDxj[k] - C1*C1*m(k)*((8*eta - 2*eta2)/
      (1 - eta)/(1 - eta)/(1 - eta)/(1 - eta) - (20*eta - 27*eta2 + 12*eta3 - 
      2*eta4)/((1 - eta)*(2 - eta)*(1 - eta)*(2 - eta)));
    C2Dxk[k] = (C1*((-160. + (eta3)*(1424. - 3536.*m_avg) + (eta5)*(180. - 780.*m_avg) + eta*(752. - 624.*m_avg) + 
      (eta7)*(-4. - 4.*m_avg) - 96.*m_avg + (eta6)*(-4. + 116.*m_avg) + (eta4)*(-748. + 2332.*m_avg) + 
      (eta2)*(-1440. + 2592.*m_avg))*C1Dxk[k] + C1*((-264. + (eta3)*(1104. - 2736.*m_avg) + eta*(1008. - 240.*m_avg) + (eta5)*(36. - 204.*m_avg) - 
      696.*m_avg + (eta6)*(6. + 6.*m_avg) + (eta4)*(-378. + 1182.*m_avg) + 
      (eta2)*(-1512. + 2568.*m_avg))*etaDxj[k] + (-48. - 312.*eta + 1296.*(eta2) - 1768.*(eta3) + 1166.*(eta4) - 390.*(eta5) + 
      58.*(eta6) - 2.*(eta7))*m(k))))/(((eta-2)*(eta-2)*(eta-2)*(eta-2))*((eta-1)*(eta-1)*(eta-1)*(eta-1)*(eta-1)*(eta-1)));        
  }

  for (auto k = 0; k < ncomp; k++) 
  {
    for (auto mm = 0; mm < ncomp; mm++) 
    {
      C1D2xkxm(k,mm) = (-2*C1*eta*(12 + 27*eta - 70*(eta2) + 51*(eta3) - 16*(eta4) + 2*(eta5))*m(k)*
        C1Dxk[mm])/(((eta-2)*(eta-2))*((eta-1)*(eta-1)*(eta-1)*(eta-1))) + etaDxj[k]*C2Dxk[mm] - 
        (2*C1*C1*(12 + 96*eta - 186*(eta2) + 115*(eta3) - 26*(eta4) + (eta5))*m(k)*
        etaDxj[mm])/(((eta-2)*(eta-2)*(eta-2))*((eta-1)*(eta-1)*(eta-1)*(eta-1)*(eta-1)));
      C2D2xkxm(k,mm) = (-2*(2*C1Dxk[k]*(2 - 3*eta + (eta2))*((2 - 3*eta + (eta2))*
        ((eta2)*(74 - 186*m_avg) + (eta4)*(4 - 26*m_avg) + (eta5)*(1 + m_avg) + 
        32*eta*(-2 + 3*m_avg) + 4*(5 + 3*m_avg) + 5*(eta3)*(-7 + 23*m_avg))*C1Dxk[mm] + 
        C1*(-3*((eta5)*(6 - 34*m_avg) + (eta6)*(1 + m_avg) - 8*eta*(-21 + 5*m_avg) - 4*(11 + 29*m_avg) - 
        8*(eta3)*(-23 + 57*m_avg) + 4*(eta2)*(-63 + 107*m_avg) + (eta4)*(-63 + 197*m_avg))*
        etaDxj[mm] + (24 + 156*eta - 648*(eta2) + 884*(eta3) - 583*(eta4) + 
        195*(eta5) - 29*(eta6) + (eta7))*m(mm))) + 
        C1*((2 - 3*eta + (eta2))*(2*(2 - 3*eta + (eta2))*
        ((eta2)*(74 - 186*m_avg) + (eta4)*(4 - 26*m_avg) + (eta5)*(1 + m_avg) + 
        32*eta*(-2 + 3*m_avg) + 4*(5 + 3*m_avg) + 5*(eta3)*(-7 + 23*m_avg))*C1D2xkxm(k,mm) + 
        m(k)*(2*(24 + 156*eta - 648*(eta2) + 884*(eta3) - 583*(eta4) + 195*(eta5) - 
        29*(eta6) + (eta7))*C1Dxk[mm] - 
        3*C1*(-116 - 40*eta + 428*(eta2) - 456*(eta3) + 197*(eta4) - 34*(eta5) + 
        (eta6))*etaDxj[mm])) - 3*etaDxj[k]*(2*(2 - 3*eta + (eta2))*
        ((eta5)*(6 - 34*m_avg) + (eta6)*(1 + m_avg) - 8*eta*(-21 + 5*m_avg) - 4*(11 + 29*m_avg) - 
        8*(eta3)*(-23 + 57*m_avg) + 4*(eta2)*(-63 + 107*m_avg) + (eta4)*(-63 + 197*m_avg))*
        C1Dxk[mm] + C1*(-4*(92 + (eta4)*(370 - 910*m_avg) + (eta2)*(732 - 476*m_avg) + 
        (eta6)*(8 - 42*m_avg) + 484*m_avg + (eta7)*(1 + m_avg) + 140*(eta3)*(-5 + 9*m_avg) - 
        4*eta*(101 + 147*m_avg) + (eta5)*(-99 + 301*m_avg))*etaDxj[mm] + 
        (-232 + 268*eta + 860*(eta2) - 2236*(eta3) + 2190*(eta4) - 1115*(eta5) + 
        301*(eta6) - 37*(eta7) + (eta8))*m(mm))))))/
        (((eta-2)*(eta-2)*(eta-2)*(eta-2)*(eta-2))*((eta-1)*(eta-1)*(eta-1)*(eta-1)*(eta-1)*(eta-1)*(eta-1)));  
    }
  }

  //Results.testVecDeriv = C2Dxk; 
  //Results.testVec[0] = C2;   
  //Results.testVecDeriv = C1D2xkxm; 
  //Results.testVec = C1Dxk; 

  disp.Z = -2.*pi*num_den*DI1*m2epsilonsigma3 - 
    pi*num_den*m_avg*(C1*DI2 + C2*eta*I2)*m2epsilon2sigma3; // EQ. A28

  for (auto j = 0; j < ncomp; j++) disp.Zx[j] = num_den*pi*(-2*m2epsilonsigma3*DI1Dxj[j] - 
    m2epsilon2sigma3*m_avg*(DI2*C1Dxk[j] + C1*DI2Dxj[j] + C2*I2*etaDxj[j] + 
    eta*(I2*C2Dxk[j] + C2*I2Dxj[j])) - (C1*DI2 + C2*eta*I2)*m_avg*m2epsilon2sigma3Dxk[j]-
    2*DI1*m2epsilonsigma3Dxk[j] - (C1*DI2 + C2*eta*I2)*m2epsilon2sigma3*m(j));     

  disp.ZD = pi*(-2*m2epsilonsigma3*num_den*DI1D - m2epsilon2sigma3*m_avg*num_den*(DI2*C1D + C1*DI2D + C2*eta*I2D + 
    I2*(eta*C2D + C2*etaD)) - 2*m2epsilonsigma3*DI1*num_denD - m2epsilon2sigma3*m_avg*(C1*DI2 + C2*I2*eta)*num_denD);  // derivative of Zdisp wrt rho
 
  disp.ZDD = -2*m2epsilonsigma3*pi*(2*DI1D*num_denD + num_den*DI1DD + DI1*num_denDD) - 
    m2epsilon2sigma3*pi*m_avg*(2*(DI2*C1D + C1*DI2D + C2*eta*I2D + I2*(eta*C2D + C2*etaD))*num_denD + 
    num_den*(2*C1D*DI2D + 2*(I2*C2D + C2*I2D)*etaD + DI2*C1DD + C1*DI2DD + eta*(2*C2D*I2D + I2*C2DD + C2*I2DD) + 
    C2*I2*etaDD) + (C1*DI2 + C2*I2*eta)*num_denDD); // second derivative of Zdisp wrt rho

  disp.ZDDD = -2*m2epsilonsigma3*pi*(3*num_denD*DI1DD + 3*DI1D*num_denDD + num_den*DI1DDD + 
    DI1*num_denDDD) - m2epsilon2sigma3*pi*m_avg*(3*num_denD*(2*C1D*DI2D + 2*(I2*C2D + C2*I2D)*etaD + 
    DI2*C1DD + C1*DI2DD + eta*(2*C2D*I2D + I2*C2DD + C2*I2DD) + C2*I2*etaDD) + 3*(DI2*C1D + C1*DI2D + 
    C2*eta*I2D + I2*(eta*C2D + C2*etaD))*num_denDD + num_den*(3*DI2D*C1DD + 3*C1D*DI2DD + 3*etaD*(2*C2D*I2D + 
    I2*C2DD + C2*I2DD) + 3*(I2*C2D + C2*I2D)*etaDD + DI2*C1DDD + C1*DI2DDD + eta*(3*I2D*C2DD + 
    3*C2D*I2DD + I2*C2DDD + C2*I2DDD) + C2*I2*etaDDD) + (C1*DI2 + C2*I2*eta)*num_denDDD);

  disp.ZT = pi*num_den*(-2*m2epsilonsigma3*DI1T - m_avg*(C1*DI2 + C2*I2*eta)*m2epsilon2sigma3T - 2*DI1*m2epsilonsigma3T - 
    m2epsilon2sigma3*m_avg*(DI2*C1T + C1*DI2T + C2*eta*I2T + I2*(eta*C2T + C2*etaT)));  // derivative of Zdisp wrt T

  disp.ZTT = pi*num_den*(-2*(2*DI1T*m2epsilonsigma3T + m2epsilonsigma3*DI1TT + DI1*m2epsilonsigma3TT) - m_avg*
    (2*m2epsilon2sigma3T*(DI2*C1T + C1*DI2T + C2*eta*I2T + I2*(eta*C2T + C2*etaT)) + (C1*DI2 + C2*I2*eta)*m2epsilon2sigma3TT + 
    m2epsilon2sigma3*(2*C1T*DI2T + 2*(I2*C2T + C2*I2T)*etaT + DI2*C1TT + C1*DI2TT + eta*(2*C2T*I2T + I2*C2TT + 
    C2*I2TT) + C2*I2*etaTT)));  //second derivative of Zdisp wrt T  

  /*int nnn = 1;
  Vec<double> veccT(nnn), veccTT(nnn);
  for (auto i = 0; i < nnn; i++) {veccT[i] = disp.ZT; veccTT[i] = disp.ZTT;}
  printMatrixAs1DVector(veccT,nnn,1);
  printMatrixAs1DVector(veccTT,nnn,1);
  return;*/

  //Results.testVecDeriv = ZdispDxj; 
  //Results.testVec[0] = Zdisp;  

  
  disp.a = -2.*pi*num_den*I1*m2epsilonsigma3 - pi*num_den*m_avg*C1*I2*m2epsilon2sigma3; // EQ. A10, dispersion contribution to Helmholtz Free Energy
  disp.aD = -(pi*(2*I1*m2epsilonsigma3*num_denD + num_den*(m_avg*I2*m2epsilon2sigma3*C1D + 
    2*m2epsilonsigma3*I1D) + m_avg*C1*(m2epsilon2sigma3*num_den*I2D + I2*(m2epsilon2sigma3*num_denD))));
  disp.aT = -2.*pi*num_den*(I1T*m2epsilonsigma3 + I1*m2epsilonsigma3T) 
    - pi*num_den*m_avg*(C1T*I2*m2epsilon2sigma3 + C1*(I2T*m2epsilon2sigma3+I2*m2epsilon2sigma3T));
  disp.aTT = num_den*pi*(-(m_avg*(2*(I2*C1T + C1*I2T)*m2epsilon2sigma3T + m2epsilon2sigma3*(2*C1T*I2T + 
    I2*C1TT + C1*I2TT) + C1*I2*m2epsilon2sigma3TT)) - 2*(2*I1T*m2epsilonsigma3T + m2epsilonsigma3*I1TT + I1*m2epsilonsigma3TT));    

  static double Da_Dx, Db_Dx, DI1_Dx, DI2_Dx, Dm2es3_Dx, Dm2e2s3_Dx, DC1_Dx,
    D2I1_Dx_Drho, D2I2_Dx_Drho, D2C1_Dx_Drho, D2I1_Dx_DT, D2I2_Dx_DT, D2m2es3_Dx_DT, 
    D2m2e2s3_Dx_DT, D2C1_Dx_DT, Dzeta3_Dx, D2zeta3_Dx_Drho, D2zeta3_Dx_DT;  

  for (auto i = 0; i < ncomp; i++) 
  {
    Dzeta3_Dx = pi/6.*num_den*m(i)*(d[i]*d[i]*d[i]);
    D2zeta3_Dx_Drho = Dzeta3_Dx/num_den*num_denD;
    D2zeta3_Dx_DT = 0.5*m(i)*pi*(d[i]*d[i])*num_den*dDT[i];    
    DI1_Dx = 0.;
    D2I1_Dx_Drho = 0.;
    D2I1_Dx_DT = 0.;    
    DI2_Dx = 0.;
    D2I2_Dx_Drho = 0.;
    D2I2_Dx_DT = 0.;
    Dm2es3_Dx = 0.;
    D2m2es3_Dx_DT = 0.;
    Dm2e2s3_Dx = 0.;
    D2m2e2s3_Dx_DT = 0.;
    p_eta = 1.;
    p_eta1 = 1./eta;
    p_eta2 = 1./eta/eta;
    for (auto j = 0; j < 7; j++) {
      Da_Dx = m(i)/m_avg/m_avg*a1[j] + m(i)/m_avg/m_avg*(3.-4./m_avg)*a2[j]; // EQ. 44
      Db_Dx = m(i)/m_avg/m_avg*b1[j] + m(i)/m_avg/m_avg*(3.-4./m_avg)*b2[j]; // EQ. 45
      DI1_Dx += a[j]*j*Dzeta3_Dx*p_eta1 + Da_Dx*p_eta; // EQ. A42
      D2I1_Dx_Drho += a[j]*j*(D2zeta3_Dx_Drho*p_eta1+Dzeta3_Dx*(j-1.)*p_eta2*etaD)+Da_Dx*j*p_eta1*etaD;
      D2I1_Dx_DT += a[j]*j*(D2zeta3_Dx_DT*p_eta1+Dzeta3_Dx*(j-1.)*p_eta2*etaT)+Da_Dx*j*p_eta1*etaT;
      DI2_Dx += b[j]*j*Dzeta3_Dx*p_eta1 + Db_Dx*p_eta; // EQ. A43 
      D2I2_Dx_Drho += b[j]*j*(D2zeta3_Dx_Drho*p_eta1+Dzeta3_Dx*(j-1.)*p_eta2*etaD)+Db_Dx*j*p_eta1*etaD;
      D2I2_Dx_DT += b[j]*j*(D2zeta3_Dx_DT*p_eta1+Dzeta3_Dx*(j-1.)*p_eta2*etaT)+Db_Dx*j*p_eta1*etaT;
      p_eta *= eta;
      p_eta1 *= eta;
      p_eta2 *= eta;
    }
    for (auto j = 0; j < ncomp; j++) 
    {
      auto aux = x[j]*m(j)*(epsilon_ij[i*ncomp+j]/T)*((sigma_ij[i*ncomp+j])*(sigma_ij[i*ncomp+j])*(sigma_ij[i*ncomp+j]));
      Dm2es3_Dx += aux;
      D2m2es3_Dx_DT -= aux/T; 
      aux = x[j]*m(j)*((epsilon_ij[i*ncomp+j]/T)*(epsilon_ij[i*ncomp+j]/T))*((sigma_ij[i*ncomp+j])*(sigma_ij[i*ncomp+j])*(sigma_ij[i*ncomp+j]));
      Dm2e2s3_Dx += aux;
      D2m2e2s3_Dx_DT -= 2.*aux/T;

      
      #ifdef SigmaAsFuncOfTemp
        auto aux1 = x[j]*m(j)*(epsilon_ij[i*ncomp+j])/T;
        auxDbl = 3.0*sigma_ij[i*ncomp+j]*sigma_ij[i*ncomp+j]*sigma_ijT[i*ncomp+j];
        D2m2es3_Dx_DT += aux1*auxDbl;
        aux1 *= (epsilon_ij[i*ncomp+j]);
        D2m2e2s3_Dx_DT += aux1/T*auxDbl;
      #endif

      #ifdef kijAsFuncOfTemp
        auxEpsilonij = sqrt(epsilon(i)*epsilon(j));
        auto aux2 = x[j]*m(j)*sigma_ij[i*ncomp+j]*sigma_ij[i*ncomp+j]*sigma_ij[i*ncomp+j]*
          auxEpsilonij/T;
        D2m2es3_Dx_DT -= aux2*kijT[i*ncomp+j];
        D2m2e2s3_Dx_DT -= aux2*2.*(auxEpsilonij/T)*(1.-k_ij(i*ncomp+j))*kijT[i*ncomp+j];
      #endif

      D2ahc_Dx_Drho[i] += x[j]*(m(j)-1.)*(-1./ghs[j*ncomp+j]/ghs[j*ncomp+j]*ghsD[j*ncomp+j]*Dghsii_Dx[i*ncomp+j] + 1./ghs[j*ncomp+j]*D2ghsii_Dx_Drho[i*ncomp+j]); 
      D2ahc_Dx_DT[i] += x[j]*(m(j)-1.)*(-1./ghs[j*ncomp+j]/ghs[j*ncomp+j]*ghsT[j*ncomp+j]*Dghsii_Dx[i*ncomp+j] + 1./ghs[j*ncomp+j]*D2ghsii_Dx_DT[i*ncomp+j]); 
    }
    Dm2es3_Dx = 2.*m(i)*Dm2es3_Dx; // EQ. A39
    D2m2es3_Dx_DT = 2.*m(i)*D2m2es3_Dx_DT;
    Dm2e2s3_Dx = 2.*m(i)*Dm2e2s3_Dx; // EQ. A40 
    D2m2e2s3_Dx_DT = 2.*m(i)*D2m2e2s3_Dx_DT;
    DC1_Dx = C2*Dzeta3_Dx - C1*C1*(m(i)*(8.*eta-2.*eta2)/((1.-eta)*(1.-eta)*(1.-eta)*(1.-eta)) -
      m(i)*(20.*eta-27.*eta2+12.*(eta3)-2.*(eta4))/(((1.-eta)*(2.-eta))*((1.-eta)*(2.-eta)))); // EQ. 41
    D2C1_Dx_Drho = (-2*m(i)*C1*eta*(12 + 27*eta - 70*(eta2) + 51*(eta3) - 16*(eta4) + 2*(eta5))*C1D)/
      (((-2 + eta)*(-2 + eta))*((-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta))) + Dzeta3_Dx*C2D + C2*D2zeta3_Dx_Drho - 
      (2*m(i)*(C1*C1)*(12 + 96*eta - 186*(eta2) + 115*(eta3) - 26*(eta4) + (eta5))*etaD)/
      (((-2 + eta)*(-2 + eta)*(-2 + eta))*((-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)));
    D2C1_Dx_DT = (-2*m(i)*C1*eta*(12 + 27*eta - 70*(eta2) + 51*(eta3) - 16*(eta4) + 2*(eta5))*C1T)/
      (((-2 + eta)*(-2 + eta))*((-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta))) + Dzeta3_Dx*C2T + C2*D2zeta3_Dx_DT - 
      (2*m(i)*(C1*C1)*(12 + 96*eta - 186*(eta2) + 115*(eta3) - 26*(eta4) + (eta5))*etaT)/
      (((-2 + eta)*(-2 + eta)*(-2 + eta))*((-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)*(-1 + eta)));

    Dadisp_Dx[i] = -2.*pi*num_den*(DI1_Dx*m2epsilonsigma3 + I1*Dm2es3_Dx) - pi*num_den
      *((m(i)*C1*I2 + m_avg*DC1_Dx*I2 + m_avg*C1*DI2_Dx)*m2epsilon2sigma3
      + m_avg*C1*I2*Dm2e2s3_Dx); // EQ. A38

    D2adisp_Dx_Drho[i] = pi*(-((m_avg*DC1_Dx*I2*m2epsilon2sigma3 +C1*(m_avg*Dm2e2s3_Dx*I2 + (m_avg*DI2_Dx + m(i)*I2)*m2epsilon2sigma3))*
      num_denD) - 2*(Dm2es3_Dx*I1 + DI1_Dx*m2epsilonsigma3)*num_denD - 2*num_den*(m2epsilonsigma3*D2I1_Dx_Drho + Dm2es3_Dx*I1D) - 
      num_den*(m_avg*Dm2e2s3_Dx*I2*C1D + m_avg*C1*Dm2e2s3_Dx*I2D + m2epsilon2sigma3*(m_avg*DI2_Dx*C1D + I2*(m(i)*C1D + m_avg*D2C1_Dx_Drho) + 
      m_avg*C1*D2I2_Dx_Drho + m(i)*C1*I2D + m_avg*DC1_Dx*I2D)));

    D2adisp_Dx_DT[i] = -2*pi*num_den*(I1*D2m2es3_Dx_DT + DI1_Dx*m2epsilonsigma3T + m2epsilonsigma3*D2I1_Dx_DT + Dm2es3_Dx*I1T) - 
      pi*num_den*(m_avg*Dm2e2s3_Dx*I2*C1T + m_avg*DI2_Dx*m2epsilon2sigma3*C1T + m(i)*I2*m2epsilon2sigma3*C1T + m_avg*I2*m2epsilon2sigma3*D2C1_Dx_DT + 
      m_avg*DC1_Dx*(I2*m2epsilon2sigma3T + m2epsilon2sigma3*I2T) + C1*(m_avg*DI2_Dx*m2epsilon2sigma3T + I2*(m_avg*D2m2e2s3_Dx_DT + m(i)*m2epsilon2sigma3T) + 
      m_avg*m2epsilon2sigma3*D2I2_Dx_DT + m_avg*Dm2e2s3_Dx*I2T + m(i)*m2epsilon2sigma3*I2T));  
  }

  for (auto mm = 0; mm < ncomp; mm++)
  {
    for (auto k = 0; k < ncomp; k++) 
    {
      Dadisp_D2xi_xj(k,mm) = -2*num_den*pi*(m2epsilonsigma3*I1D2xjxm(k,mm) + I1*m2epsilonsigma3D2xkxm(k,mm) + m2epsilonsigma3Dxk[k]*I1Dxj[mm] + 
        I1Dxj[k]*m2epsilonsigma3Dxk[mm]) - num_den*pi*(m2epsilon2sigma3Dxk[k]*I2*m_avg*C1Dxk[mm] + 
        C1*I2*m_avg*m2epsilon2sigma3D2xkxm(k,mm) + C1*m2epsilon2sigma3Dxk[k]*m_avg*I2Dxj[mm] + 
        (C1Dxk[k]*I2*m_avg + C1*(I2*m(k) + I2Dxj[k]*m_avg))*m2epsilon2sigma3Dxk[mm] + C1*m2epsilon2sigma3Dxk[k]*I2*m(mm) + 
        m2epsilon2sigma3*(C1*m_avg*I2D2xjxm(k,mm) + C1*m(k)*I2Dxj[mm] + C1Dxk[k]*m_avg*I2Dxj[mm] + 
        I2Dxj[k]*(m_avg*C1Dxk[mm] + C1*m(mm)) + I2*(m(k)*C1Dxk[mm] + m_avg*C1D2xkxm(k,mm) + C1Dxk[k]*m(mm)))); 
    }
  } 

  //Results.testVecDeriv = Dadisp_D2xi_xj;
  //Results.testVec =  Dadisp_Dx;  
  //Results.testVecDeriv = Dadisp_Dx;
  //Results.testVec[0] =  a_disp;  

  std::fill(mu_dispDxj.begin(),mu_dispDxj.end(),0.);  
  for (auto i = 0; i < ncomp; i++) 
  {
    for (auto j = 0; j < ncomp; j++) 
    {
      disp.mu[i] += x[j]*Dadisp_Dx[j];
      disp.muD[i] += x[j]*D2adisp_Dx_Drho[j];
      disp.muT[i] += x[j]*D2adisp_Dx_DT[j];
      for (auto mm = 0; mm < ncomp; mm++) mu_dispDxj(i,mm) += x[j]*Dadisp_D2xi_xj(mm,j);
    }
    for (auto mm = 0; mm < ncomp; mm++) mu_dispDxj(i,mm) = disp.Zx[mm]+
      Dadisp_D2xi_xj(mm,i)-mu_dispDxj(i,mm);
    
    disp.mu[i] = disp.a + disp.Z + Dadisp_Dx[i] - disp.mu[i]; // EQ. A33
    disp.muD[i] = disp.aD + disp.ZD + D2adisp_Dx_Drho[i] - disp.muD[i]; 
    disp.muT[i] = disp.aT + disp.ZT + D2adisp_Dx_DT[i] - disp.muT[i];  
  }  

}

auto hardChain(double T, double rho, 
  Vec<double> &x, param &parameters, int ncomp,const int &ncompChangeSigma) -> void
{
  hc.setElementsZero();
  std::fill(mu_hcDxj.begin(), mu_hcDxj.end(), 0.);

  //  Calculating d and its derivatives
  static double aux, auxT, auxTT;
  if (!parameters.charge.empty())
  {
    for (auto i = 0; i < ncomp; i++)
    {
      if (charge(i) != 0) {d[i] = sigma(i)*(1.-0.12); dDT[i] = 0.; dDTT[i] = 0.; continue;} //for ions the diameter is assumed to be temperature independent (see Held et al. 2014) 
      aux = exp(-3.*epsilon(i)/T);
      d[i] = sigma(i)*(1.-0.12*aux); // EQ. 3 (gross and sadowski, 2001)
      dDT[i] = -9.*epsilon(i)*sigma(i)/25./T/T*aux; // derivative of d[i] wrt T
      dDTT[i] = 9.*(2.*T-3.*epsilon(i))*epsilon(i)*sigma(i)/25./T/T/T/T*aux; // second derivative of d[i] wrt T
    }  
  }
  else
  {
    for (auto i = 0; i < ncomp; i++)
    {
      aux = exp(-3.*epsilon(i)/T);
      d[i] = sigma(i)*(1.-0.12*aux); // EQ. 3 (gross and sadowski, 2001)
      dDT[i] = -9.*epsilon(i)*sigma(i)/25./T/T*aux; // derivative of d[i] wrt T
      dDTT[i] = 9.*(2.*T-3.*epsilon(i))*epsilon(i)*sigma(i)/25./T/T/T/T*aux; // second derivative of d[i] wrt T
    }      
  }

  #ifdef SigmaAsFuncOfTemp
    for (auto j = 0; j < ncompChangeSigma; j++) 
    {
      idx_aux = idxChangingSigma[j];
      aux = exp(-3.*epsilon(idx_aux)/T);
      auxT = 3.*aux*epsilon(idx_aux)/T/T;
      //auxTT = -auxT/T/T*(2.*T-3.*epsilon(idx_aux));
      dDT[idx_aux] += sigmaNewT[idx_aux]*d[idx_aux]/sigma(idx_aux);
      dDTT[idx_aux] += sigmaNewTT[idx_aux]*d[idx_aux]/sigma(idx_aux)
       -0.24 * sigmaNewT[idx_aux]*auxT; 
    }
  #endif


  //  Calculating numerical density and its derivatives
  num_den = rho*n_av/1.e30; // numerical density, part/angs³
  num_denD = num_den/rho; // derivative of num_den wrt rho
  num_denDD = 0.; // second derivative of num_den wrt rho
  num_denDDD = 0.; // third derivative of num_den wrt rho  

  /*// testing derivatives 
  hc.Z = num_denD;
  std::cout << std::setprecision(16) << num_denD << std::endl; // for scalar variable
  return;*/

  //  Calculating zeta and its derivatives
  std::fill(p_dj.begin(),p_dj.end(),1.);
  for (auto i = 0; i < 4; i++)
  {
    summation = 0.;
    summationT = 0.;
    summationTT = 0.;
    for (auto j = 0; j < ncomp; j++)
    {
      aux = x[j]*m(j)*p_dj[j];
      summation += aux; 
      summationT += aux/d[j]*dDT[j];
      summationTT +=  (double)i*x[j]*m(j)*dDT[j]*p_dj[j]/d[j]/d[j]*dDT[j]*((double)i-1.) +
        (double)i*x[j]*m(j)*p_dj[j]/d[j]*dDTT[j]; 
      DzetaiDxj(i,j) = pi/6.*num_den*m(j)*p_dj[j];      
      p_dj[j] *= d[j];
    }
    zeta[i] = pi/6.*num_den*summation; // EQ. 9 , zetas are functions of T and rho 
    zetaD[i] =  zeta[i]/rho; // derivative of zeta[i] wrt rho
    zetaDD[i] = 0.; // second derivative of zeta[i] wrt rho
    zetaDDD[i] = 0.; // third derivative of zeta[i] wrt rho
    zetaT[i] =  pi/6.*num_den*(double)i*summationT;  // derivative of zeta[i] wrt T
    zetaTT[i] = pi/6.*num_den*summationTT; // second derivative of zeta[i] wrt T
  }
  // Derivatives of DzetaiDxj(i,j) wrt xj are 0

  /*int nnn = 4;
  Vec<double> veccT(nnn),veccTT(nnn);
  for (auto i = 0; i < nnn; i++) {veccT[i] = zetaT[i]; veccTT[i] = zetaTT[i];}
  printMatrixAs1DVector(veccT,nnn,1);
  printMatrixAs1DVector(veccTT,nnn,1);  
  int aaa = 2;*/


  //  Calculating eta and its derivatives
  eta = zeta[3]; // packing fraction, below EQ. 13
  etaD = zetaD[3]; // derivative of eta wrt rho
  etaDD = zetaDD[3]; // second derivative of eta wrt rho
  etaDDD = zetaDDD[3]; // third derivative of eta wrt rho
  etaT = zetaT[3]; // derivative of eta wrt T
  etaTT = zetaTT[3]; // second derivative of eta wrt T
  for (auto j = 0; j < ncomp; j++) etaDxj[j] = DzetaiDxj(3,j); // etaDxj is allocated in resizing_vectors
  // Second derivative of eta wrt molar fraction are zero 

  //Results.testVecDeriv = DzetaiDxj; 
  //for (auto i = 0; i < 4; i++) Results.testVec[i] = zeta[i];  

  m_avg = 0.;
  for (auto j = 0; j < ncomp; j++) m_avg += x[j]*m(j); // EQ. 6
  // Derivative of m_avg wrt to xj is mj, the second derivative wrt xk is 0

  // Auxiliary variables to calculate Zhs and its derivatives
  static double auxD,auxDD,auxDDD,aux21,aux21D,aux21DD,aux21DDD,aux22,aux22D,aux22DD,aux22DDD,
    aux2,aux2D,aux2DD,aux2DDD,aux31,aux31D,aux31DD,aux31DDD,aux32,aux32D,aux32DD,aux32DDD,
    aux3,aux3D,aux3DD,aux3DDD;
  aux = zeta[3]/(1.-zeta[3]);
  for (auto j = 0; j < ncomp; j++) auxDxj[j] = DzetaiDxj(3,j)/(1. - zeta[3]) + 
    (zeta[3]*DzetaiDxj(3,j))/(1. - zeta[3])/(1. - zeta[3]);  
  auxD = zetaD[3]/(1. - zeta[3]) + (zeta[3]*zetaD[3])/(1. - zeta[3])/(1. - zeta[3]);
  auxDD = (-2.*(zetaD[3]*zetaD[3]) + (-1. + 1.*zeta[3])*zetaDD[3])/(-1. + zeta[3])/(-1. + zeta[3])/(-1. + zeta[3]);//2*auxD*auxD/(1.+aux)+zetaDD[3]*aux/zetaD[3];
  auxDDD = (6.*((zetaD[3])*(zetaD[3])*(zetaD[3])) + (6. - 6.*zeta[3])*zetaD[3]*
    zetaDD[3] + ((1. - 1.*zeta[3])*(1. - 1.*zeta[3]))*zetaDDD[3])/
    ((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]));
  aux21 = 3.*zeta[1]/zeta[0];
  for (auto j = 0; j < ncomp; j++) aux21Dxj[j] = 3.*(DzetaiDxj(1,j)/zeta[0] - 
    zeta[1]*DzetaiDxj(0,j)/zeta[0]/zeta[0]);  
  aux21D = 0.; // It's identically zero
  aux21DD = 0.;
  aux21DDD = 0.; 
  aux22 = zeta[2]/(1.-zeta[3])/(1.-zeta[3]);
  for (auto j = 0; j < ncomp; j++) aux22Dxj[j] = DzetaiDxj(2,j)/(1. - zeta[3])/(1. - zeta[3]) 
    +(2*zeta[2]*DzetaiDxj(3,j))/(1. - zeta[3])/(1. - zeta[3])/(1. - zeta[3]);
  aux22D = zetaD[2]/(1. - zeta[3])/(1. - zeta[3]) + (2*zeta[2]*zetaD[3])/(1. - zeta[3])/(1. - zeta[3])/(1. - zeta[3]);
  aux22DD = ((4. - 4.*zeta[3])*zetaD[2]*zetaD[3] +(1. - 2.*zeta[3] + (zeta[3]*zeta[3]))*zetaDD[2] + 
    zeta[2]*(6.*(zetaD[3]*zetaD[3]) + (2. - 2.*zeta[3])*zetaDD[3]))/((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]));//aux22D*aux22D/aux22 + aux22*(-zetaD[2]*zetaD[2]/zeta[2]/zeta[2]+zetaDD[2]/zeta[2] + 2.*zetaD[3]*zetaD[3]/(1.-zeta[3])/(1.-zeta[3])+2.*zetaDD[3]/(1.-zeta[3]));
  aux22DDD = (-1.*(6.*((-1. + zeta[3])*(-1. + zeta[3]))*zetaD[3]*zetaDD[2] + 
    6.*(-1. + zeta[3])*zetaD[2]*(-3.*(zetaD[3]*zetaD[3]) + (-1. + zeta[3])*zetaDD[3]) - 
    1.*((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]))*zetaDDD[2] + 
    2*zeta[2]*(12*(zetaD[3]*zetaD[3]*zetaD[3]) - 9.*(-1. + zeta[3])*zetaD[3]*zetaDD[3] + 
    ((-1. + zeta[3])*(-1. + zeta[3]))*zetaDDD[3])))/
    ((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]));
  aux2 = aux21*aux22;
  for (auto j = 0; j < ncomp; j++) aux2Dxj[j] = aux21Dxj[j]*aux22+aux21*aux22Dxj[j];
  aux2D = aux21D*aux22+aux21*aux22D;
  aux2DD = aux21DD*aux22+aux21D*aux22D+aux21D*aux22D+aux21*aux22DD;
  aux2DDD = aux21DDD*aux22+aux21DD*aux22D+aux21DD*aux22D+aux21D*aux22DD+aux21DD*aux22D+aux21D*aux22DD+aux21D*aux22DD+aux21*aux22DDD;   
  aux31 = zeta[2]*zeta[2]*zeta[2]/zeta[0];
  for (auto j = 0; j < ncomp; j++) aux31Dxj[j] = (zeta[2]*zeta[2]*
    (-zeta[2]*DzetaiDxj(0,j) + 3*zeta[0]*DzetaiDxj(2,j)))/zeta[0]/zeta[0];
  aux31D = (zeta[2]*zeta[2]*(-zeta[2]*zetaD[0] + 3*zeta[0]*zetaD[2]))/zeta[0]/zeta[0];
  aux31DD = (zeta[2]*(6*zeta[0]*zeta[0]*(zetaD[2]*zetaD[2]) + (zeta[2]*zeta[2])*(2*zetaD[0]*zetaD[0] - zeta[0]*zetaDD[0]) + 
    3.*zeta[0]*zeta[2]*(-2*zetaD[0]*zetaD[2] + zeta[0]*zetaDD[2])))/(zeta[0]*zeta[0]*zeta[0]);//aux31D*aux31D/aux31 + aux31*(zetaD[0]*zetaD[0]/zeta[0]/zeta[0] - zetaDD[0]/zeta[0] - 3.*zetaD[2]*zetaD[2]/(zeta[2])/(zeta[2])+3.*zetaDD[2]/(zeta[2]));; 
  aux31DDD = (6*(zeta[0]*zeta[0]*zeta[0])*((zetaD[2])*(zetaD[2])*(zetaD[2])) + 
    18*((zeta[0])*(zeta[0]))*zeta[2]*zetaD[2]*(-(zetaD[0]*zetaD[2]) + zeta[0]*zetaDD[2]) - 
    ((zeta[2])*(zeta[2])*(zeta[2]))*(6*((zetaD[0])*(zetaD[0])*(zetaD[0])) - 6*zeta[0]*zetaD[0]*zetaDD[0] + 
    ((zeta[0])*(zeta[0]))*zetaDDD[0]) + 3*zeta[0]*((zeta[2])*(zeta[2]))*(6*((zetaD[0])*(zetaD[0]))*zetaD[2] - 
    3*zeta[0]*zetaD[0]*zetaDD[2] + zeta[0]*(-3*zetaD[2]*zetaDD[0] + zeta[0]*zetaDDD[2])))/((zeta[0])*(zeta[0])*(zeta[0])*(zeta[0]));
  aux32 = (3.-zeta[3])/(1.-zeta[3])/(1.-zeta[3])/(1.-zeta[3]);
  for (auto j = 0; j < ncomp; j++) aux32Dxj[j] = ((8.- 2.*zeta[3])*DzetaiDxj(3,j))/
    (-1. + zeta[3])/(-1. + zeta[3])/(-1. + zeta[3])/(-1. + zeta[3]);
  aux32D = ((8.- 2.*zeta[3])*zetaD[3])/(-1. + zeta[3])/(-1. + zeta[3])/(-1. + zeta[3])/(-1. + zeta[3]);
  aux32DD = ((-30. + 6.*zeta[3])*(zetaD[3]*zetaD[3]) + (-8. + 10.*zeta[3] - 2.*(zeta[3]*zeta[3]))*zetaDD[3])/((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]));//aux32D*(aux32D/aux32+zetaD[3]/(1.-zeta[3])+zetaDD[3]/zetaD[3]);
  aux32DDD = ((144. - 24.*zeta[3])*((zetaD[3])*(zetaD[3])*(zetaD[3])) + 
    (90. - 108.*zeta[3] + 18.*((zeta[3])*(zeta[3])))*zetaD[3]*zetaDD[3] - 
    2.*((1. - 1.*zeta[3])*(1. - 1.*zeta[3]))*(-4. + 1.*zeta[3])*zetaDDD[3])/((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]));
  aux3 = aux31*aux32;
  for (auto j = 0; j < ncomp; j++) aux3Dxj[j] = aux31Dxj[j]*aux32+aux31*aux32Dxj[j];
  aux3D = aux31D*aux32+aux31*aux32D;
  aux3DD = aux31DD*aux32+aux31D*aux32D+aux31D*aux32D+aux31*aux32DD;
  aux3DDD = aux31DDD*aux32+aux31DD*aux32D+aux31DD*aux32D+aux31D*aux32DD+aux31DD*aux32D+aux31D*aux32DD+aux31D*aux32DD+aux31*aux32DDD;
 
  static double aux21T,aux21TT,aux22T,aux22TT,
    aux2T,aux2TT,aux31T,aux31TT,aux32T,aux32TT,aux3T,aux3TT;
  auxT = zetaT[3]/(1. - zeta[3]) + (zeta[3]*zetaT[3])/(1. - zeta[3])/(1. - zeta[3]);
  auxTT = (-2.*(zetaT[3]*zetaT[3]) + (-1. + 1.*zeta[3])*zetaTT[3])/(-1. + zeta[3])/(-1. + zeta[3])/(-1. + zeta[3]);//2*auxT*auxT/(1.+aux)+zetaTT[3]*aux/zetaT[3];
  aux21T = (3.*(-zeta[1]*zetaT[0] + zeta[0]*zetaT[1]))/zeta[0]/zeta[0];
  aux21TT = (6*zeta[1]*zetaT[0]*zetaT[0] - 6*zeta[0]*zetaT[0]*zetaT[1] - 
    3*zeta[0]*zeta[1]*zetaTT[0] + 3*zeta[0]*zeta[0]*zetaTT[1])/(zeta[0]*zeta[0]*zeta[0]);//(-2.*aux21T*zetaT[0]-aux21*zetaTT[0]+3.*zetaTT[1])/zeta[0];
  aux22T = zetaT[2]/(1. - zeta[3])/(1. - zeta[3]) + (2*zeta[2]*zetaT[3])/(1. - zeta[3])/(1. - zeta[3])/(1. - zeta[3]);
  aux22TT = ((4. - 4.*zeta[3])*zetaT[2]*zetaT[3] +(1. - 2.*zeta[3] + (zeta[3]*zeta[3]))*zetaTT[2] + 
    zeta[2]*(6.*(zetaT[3]*zetaT[3]) + (2. - 2.*zeta[3])*zetaTT[3]))/((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]));//aux22T*aux22T/aux22 + aux22*(-zetaT[2]*zetaT[2]/zeta[2]/zeta[2]+zetaTT[2]/zeta[2] + 2.*zetaT[3]*zetaT[3]/(1.-zeta[3])/(1.-zeta[3])+2.*zetaTT[3]/(1.-zeta[3]));
  aux2T = aux21T*aux22+aux21*aux22T;
  aux2TT = aux21TT*aux22+aux21T*aux22T+aux21T*aux22T+aux21*aux22TT;
  aux31T = (zeta[2]*zeta[2]*(-zeta[2]*zetaT[0] + 3*zeta[0]*zetaT[2]))/zeta[0]/zeta[0];
  aux31TT = (zeta[2]*(6*zeta[0]*zeta[0]*(zetaT[2]*zetaT[2]) + (zeta[2]*zeta[2])*(2*zetaT[0]*zetaT[0] - zeta[0]*zetaTT[0]) + 
    3*zeta[0]*zeta[2]*(-2*zetaT[0]*zetaT[2] + zeta[0]*zetaTT[2])))/(zeta[0]*zeta[0]*zeta[0]);//aux31T*aux31T/aux31 + aux31*(zetaT[0]*zetaT[0]/zeta[0]/zeta[0] - zetaTT[0]/zeta[0] - 3.*zetaT[2]*zetaT[2]/(zeta[2])/(zeta[2])+3.*zetaTT[2]/(zeta[2]));; 
  aux32T = ((8.- 2.*zeta[3])*zetaT[3])/(-1. + zeta[3])/(-1. + zeta[3])/(-1. + zeta[3])/(-1. + zeta[3]);
  aux32TT = ((-30. + 6.*zeta[3])*(zetaT[3]*zetaT[3]) + (-8. + 10.*zeta[3] - 2.*(zeta[3]*zeta[3]))*zetaTT[3])/((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]));//aux32T*(aux32T/aux32+zetaT[3]/(1.-zeta[3])+zetaTT[3]/zetaT[3]);
  aux3T = aux31T*aux32+aux31*aux32T;
  aux3TT = aux31TT*aux32+aux31T*aux32T+aux31T*aux32T+aux31*aux32TT;  
  
  auto Zhs = aux+aux2+aux3;
  for (auto j = 0; j < ncomp; j++) ZhsDxj[j] = auxDxj[j]+aux2Dxj[j]+aux3Dxj[j];
  auto ZhsD = auxD+aux2D+aux3D;
  auto ZhsDD = auxDD+aux2DD+aux3DD;
  auto ZhsDDD = auxDDD+aux2DDD+aux3DDD;
  auto ZhsT = auxT+aux2T+aux3T; 
  auto ZhsTT = auxTT+aux2TT+aux3TT; 

  /*int nnn = 1;
  Vec<double> veccT(nnn),veccTT(nnn);
  for (auto i = 0; i < nnn; i++) {hc.Z = aux; hc.ZT = veccT[i] = auxT; hc.ZTT = veccTT[i] = auxTT;}
  //for (auto i = 0; i < nnn; i++) {hc.Z = Zhs; hc.ZT = veccT[i] = ZhsT; hc.ZTT = veccTT[i] = ZhsTT;}
  printMatrixAs1DVector(veccT,nnn,1);
  printMatrixAs1DVector(veccTT,nnn,1);  
  int aaa = 2;
  return;*/


  //Results.testVecDeriv = ZhsDxj; 
  //Results.testVec[0] = Zhs;   

  // Calculation of ghs and its derivatives,
  // Calculation of Dghs and its derivatives, 
  auto idx = 0;
  for (auto i = 0; i < ncomp; i++)
  {
    for (auto j = 0; j < ncomp; j++)
    {
      // Calculation of auxiliary variables to obtain ghs and its derivatives
      aux = 1./(1.-zeta[3]);
      for (auto jj = 0; jj < ncomp; jj++) 
      {
        auxDxj[jj] = aux*aux*DzetaiDxj(3,jj);
        for (auto k = 0; k < ncomp; k++) auxD2xjxk(jj,k) = 2.*aux*aux*aux*DzetaiDxj(3,k)*DzetaiDxj(3,jj);
      }
      aux21 = (d[i]*d[j]/(d[i]+d[j]));
      for (auto jj = 0; jj < ncomp; jj++) aux21Dxj[jj] = 0.;
      for (auto jj = 0; jj < ncomp; jj++) {for (auto k = 0; k < ncomp; k++) aux21D2xjxk(jj,k) = 0.;}
      aux22 = 3.*zeta[2]/(1.-zeta[3])/(1.-zeta[3]);
      for (auto jj = 0; jj < ncomp; jj++) aux22Dxj[jj] = (3*(-1 + zeta[3])*DzetaiDxj(2,jj) - 
        6*zeta[2]*DzetaiDxj(3,jj))/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
      for (auto jj = 0; jj < ncomp; jj++) {for (auto k = 0; k < ncomp; k++) aux22D2xjxk(jj,k) = (3*(6*DzetaiDxj(3,jj)*zeta[2]*DzetaiDxj(3,k) - 
        2*(-1 + zeta[3])*(DzetaiDxj(3,jj)*DzetaiDxj(2,k) + DzetaiDxj(2,jj)*DzetaiDxj(3,k))))/
        ((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));}      
      aux2 = aux21*aux22;
      for (auto jj = 0; jj < ncomp; jj++) aux2Dxj[jj] = aux21Dxj[jj]*aux22+aux21*aux22Dxj[jj];
      for (auto jj = 0; jj < ncomp; jj++) {for (auto k = 0; k < ncomp; k++) aux2D2xjxk(jj,k) = aux21*aux22D2xjxk(jj,k);}      
      aux31 = (d[i]*d[j]/(d[i]+d[j]))*(d[i]*d[j]/(d[i]+d[j]));
      for (auto jj = 0; jj < ncomp; jj++) aux31Dxj[jj] = 0.;
      for (auto jj = 0; jj < ncomp; jj++) {for (auto k = 0; k < ncomp; k++) aux31D2xjxk(jj,k) = 0.;}
      aux32 = 2.*zeta[2]*zeta[2]/(1.-zeta[3])/(1.-zeta[3])/(1.-zeta[3]); 
      for (auto jj = 0; jj < ncomp; jj++) aux32Dxj[jj] = (zeta[2]*((4. - 4.*zeta[3])*
        DzetaiDxj(2,jj) + 6.*zeta[2]*DzetaiDxj(3,jj)))/((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]));
      for (auto jj = 0; jj < ncomp; jj++) {for (auto k = 0; k < ncomp; k++) aux32D2xjxk(jj,k) = (-2*(2*DzetaiDxj(2,jj)*((-1 + zeta[3])*(-1 + zeta[3]))*DzetaiDxj(2,k) + 
        (zeta[2]*zeta[2])*(12*DzetaiDxj(3,jj)*DzetaiDxj(3,k)) + 2*zeta[2]*(-1 + zeta[3])*(-3*(DzetaiDxj(3,jj)*DzetaiDxj(2,k) + 
        DzetaiDxj(2,jj)*DzetaiDxj(3,k)))))/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));}      
      aux3 = aux31*aux32;
      for (auto jj = 0; jj < ncomp; jj++) aux3Dxj[jj] = aux31Dxj[jj]*aux32+aux31*aux32Dxj[jj];
      for (auto jj = 0; jj < ncomp; jj++) {for (auto k = 0; k < ncomp; k++) aux3D2xjxk(jj,k) = aux31*aux32D2xjxk(jj,k);}      
      auxD = zetaD[3]/((-1 + zeta[3])*(-1 + zeta[3]));
      auxDD = (-2*(zetaD[3]*zetaD[3]) + (-1 + zeta[3])*zetaDD[3])/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
      auxDDD = (6*((zetaD[3])*(zetaD[3])*(zetaD[3])) - 6*(-1 + zeta[3])*zetaD[3]*
        zetaDD[3] + ((-1 + zeta[3])*(-1 + zeta[3]))*zetaDDD[3])/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
      aux21D = 0.;
      aux21DD = 0.;
      aux21DDD = 0;
      aux22D = (3*(-1 + zeta[3])*zetaD[2] - 6*zeta[2]*zetaD[3])/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
      aux22DD = (3*(-4*(-1 + zeta[3])*zetaD[2]*zetaD[3] + 6*zeta[2]*(zetaD[3]*zetaD[3]) + ((-1 + zeta[3])*(-1 + zeta[3]))*zetaDD[2] - 
        2*zeta[2]*(-1 + zeta[3])*zetaDD[3]))/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
      aux22DDD = (-3*(-6*(-1 + zeta[3])*zetaD[2]*(3*((zetaD[3])*(zetaD[3])) - (-1 + zeta[3])*zetaDD[3]) + 
        ((-1 + zeta[3])*(-1 + zeta[3]))*(6*zetaD[3]*zetaDD[2] - (-1 + zeta[3])*zetaDDD[2]) + 
        2*zeta[2]*(12*((zetaD[3])*(zetaD[3])*(zetaD[3])) - 9*(-1 + zeta[3])*zetaD[3]*zetaDD[3] + 
        ((-1 + zeta[3])*(-1 + zeta[3]))*zetaDDD[3])))/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
      aux31D = 0.;
      aux31DD = 0.;
      aux31DDD = 0;
      aux32D = (zeta[2]*((4. - 4.*zeta[3])*zetaD[2] + 6.*zeta[2]*zetaD[3]))/((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]));
      aux32DD = (-4.*((1. - zeta[3])*(1. - zeta[3]))*(zetaD[2]*zetaD[2]) + zeta[2]*(-24. + 24.*zeta[3])*zetaD[2]*zetaD[3] + 
        zeta[2]*(-4.*((1. - zeta[3])*(1. - zeta[3]))*zetaDD[2] + zeta[2]*(-24.*(zetaD[3]*zetaD[3]) + (-6. + 6.*zeta[3])*zetaDD[3])))
        /((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));        
      aux32DDD = (2*(18.*((-1. + zeta[3])*(-1. + zeta[3]))*zetaD[3]*((zetaD[2]*zetaD[2]) + zeta[2]*zetaDD[2]) + 
        18.*zeta[2]*(-1. + zeta[3])*zetaD[2]*(-4.*(zetaD[3]*zetaD[3]) + (-1. + zeta[3])*zetaDD[3]) - 
        2.*((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]))*(3.*zetaD[2]*zetaDD[2] + 
        zeta[2]*zetaDDD[2]) + 3*(zeta[2]*zeta[2])*(20*(zetaD[3]*zetaD[3]*zetaD[3]) - 
        12.*(-1. + zeta[3])*zetaD[3]*zetaDD[3] + ((-1. + zeta[3])*(-1. + zeta[3]))*zetaDDD[3])))/((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]));;
      aux2D = aux21D*aux22+aux21*aux22D;
      aux2DD = aux21DD*aux22+aux21D*aux22D+aux21D*aux22D+aux21*aux22DD; 
      aux2DDD = aux21DDD*aux22+aux21DD*aux22D+aux21DD*aux22D+aux21D*aux22DD+aux21DD*aux22D+aux21D*aux22DD+aux21D*aux22DD+aux21*aux22DDD;
      aux3D = aux31D*aux32+aux31*aux32D;
      aux3DD = aux31DD*aux32+aux31D*aux32D+aux31D*aux32D+aux31*aux32DD;
      aux3DDD = aux31DDD*aux32+aux31DD*aux32D+aux31DD*aux32D+aux31D*aux32DD+aux31DD*aux32D+aux31D*aux32DD+aux31D*aux32DD+aux31*aux32DDD;
        

      auxT = zetaT[3]/((-1 + zeta[3])*(-1 + zeta[3]));
      auxTT = (-2*(zetaT[3]*zetaT[3]) + (-1 + zeta[3])*zetaTT[3])/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
      aux21T = ((d[j]*d[j])*dDT[i] + (d[i]*d[i])*dDT[j])/((d[i] + d[j])*(d[i] + d[j]));
      aux21TT = ((d[j]*d[j]*d[j])*dDTT[i] + (d[j]*d[j])*(-2*(dDT[i]*dDT[i]) + d[i]*dDTT[i]) + 
        d[i]*d[j]*(4*dDT[i]*dDT[j] + d[i]*dDTT[j]) + (d[i]*d[i])*(-2*(dDT[j]*dDT[j]) + d[i]*dDTT[j]))/
        ((d[i] + d[j])*(d[i] + d[j])*(d[i] + d[j]));
      aux22T = (3*(-1 + zeta[3])*zetaT[2] - 6*zeta[2]*zetaT[3])/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])); 
      aux22TT = (3*(-4*(-1 + zeta[3])*zetaT[2]*zetaT[3] + 6*zeta[2]*(zetaT[3]*zetaT[3]) + ((-1 + zeta[3])*(-1 + zeta[3]))*zetaTT[2] - 
        2*zeta[2]*(-1 + zeta[3])*zetaTT[3]))/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
      aux31T = (2*(d[i]*(d[j]*d[j]*d[j])*dDT[i] + (d[i]*d[i]*d[i])*d[j]*dDT[j]))/((d[i] + d[j])*(d[i] + d[j])*(d[i] + d[j])); 
      aux31TT = (2*((d[j]*d[j]*d[j]*d[j])*(dDT[i]*dDT[i]) + d[i]*(d[j]*d[j]*d[j])*(-2*(dDT[i]*dDT[i]) + d[j]*dDTT[i]) + 
        (d[i]*d[i])*(d[j]*d[j])*(6*dDT[i]*dDT[j] + d[j]*dDTT[i]) + (d[i]*d[i]*d[i])*d[j]*
        (-2*(dDT[j]*dDT[j]) + d[j]*dDTT[j]) + (d[i]*d[i]*d[i]*d[i])*((dDT[j]*dDT[j]) + d[j]*dDTT[j])))/
        ((d[i] + d[j])*(d[i] + d[j])*(d[i] + d[j])*(d[i] + d[j]));
      aux32T = (zeta[2]*((4. - 4.*zeta[3])*zetaT[2] + 6.*zeta[2]*zetaT[3]))/((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])); 
      aux32TT = (-4.*((1. - zeta[3])*(1. - zeta[3]))*(zetaT[2]*zetaT[2]) + zeta[2]*(-24. + 24.*zeta[3])*zetaT[2]*zetaT[3] + 
        zeta[2]*(-4.*((1. - zeta[3])*(1. - zeta[3]))*zetaTT[2] + zeta[2]*(-24.*(zetaT[3]*zetaT[3]) + (-6. + 6.*zeta[3])*zetaTT[3])))
        /((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));        
      aux2T = aux21T*aux22+aux21*aux22T;
      aux2TT = aux21TT*aux22+aux21T*aux22T+aux21T*aux22T+aux21*aux22TT;
      aux3T = aux31T*aux32+aux31*aux32T;
      aux3TT = aux31TT*aux32+aux31T*aux32T+aux31T*aux32T+aux31*aux32TT;  

      ghs[idx] = aux+aux2+aux3; 
      for (auto jj = 0; jj < ncomp; jj++) 
      {
        ghsDxk(idx,jj) = auxDxj[jj]+aux2Dxj[jj]+aux3Dxj[jj];    
        for (auto k = 0; k < ncomp; k++) ghsD2xkxm(idx,jj,k) = auxD2xjxk(jj,k)+
          aux2D2xjxk(jj,k)+aux3D2xjxk(jj,k);
      }
      ghsD[idx] = auxD+aux2D+aux3D; 
      ghsDD[idx] = auxDD+aux2DD+aux3DD; 
      ghsDDD[idx] = auxDDD+aux2DDD+aux3DDD; 
      ghsT[idx] = auxT+aux2T+aux3T; 
      ghsTT[idx] = auxTT+aux2TT+aux3TT; 
      

      // Calculation of auxiliary variables to obtain Dghs and its derivatives
      aux = zeta[3]/(1.-zeta[3])/(1.-zeta[3]);
      for (auto jj = 0; jj < ncomp; jj++) auxDxj[jj] = -(((1 + zeta[3])*DzetaiDxj(3,jj))/
        ((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])));
      aux21 = (d[i]*d[j]/(d[i]+d[j]));
      // for (auto jj = 0; jj < ncomp; jj++) aux21Dxj[jj] = 0.; the same as in ghsDxk
      aux22 = 3.*zeta[2]/(1.-zeta[3])/(1.-zeta[3]) + 6.*zeta[2]*zeta[3]/(1.-zeta[3])/(1.-zeta[3])/(1.-zeta[3]);
      for (auto jj = 0; jj < ncomp; jj++) aux22Dxj[jj] = (-3*(-1 + (zeta[3]*zeta[3]))*
        DzetaiDxj(2,jj) + 6*zeta[2]*(2 + zeta[3])*DzetaiDxj(3,jj))/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
      aux2 = aux21*aux22;
      for (auto jj = 0; jj < ncomp; jj++) aux2Dxj[jj] = aux21Dxj[jj]*aux22+aux21*aux22Dxj[jj];
      aux31 = (d[i]*d[j]/(d[i]+d[j]))*(d[i]*d[j]/(d[i]+d[j]));
      // for (auto jj = 0; jj < ncomp; jj++) aux31Dxj[jj] = 0.; the same as in ghsDxk
      aux32 = 4.*zeta[2]*zeta[2]/(1.-zeta[3])/(1.-zeta[3])/(1.-zeta[3])+6.*zeta[2]*zeta[2]*zeta[3]/(1.-zeta[3])/(1.-zeta[3])/(1.-zeta[3])/(1.-zeta[3]);
      for (auto jj = 0; jj < ncomp; jj++) aux32Dxj[jj] = (4*zeta[2]*(-2 + zeta[3] + 
        (zeta[3]*zeta[3]))*DzetaiDxj(2,jj) - 6*(zeta[2]*zeta[2])*(3 + zeta[3])*DzetaiDxj(3,jj))/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
      aux3 = aux31*aux32;
      for (auto jj = 0; jj < ncomp; jj++) aux3Dxj[jj] = aux31Dxj[jj]*aux32+aux31*aux32Dxj[jj];
      auxD = -(((1 + zeta[3])*zetaD[3])/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])));
      auxDD = (2*(2 + zeta[3])*(zetaD[3]*zetaD[3]) - (-1 + (zeta[3]*zeta[3]))*zetaDD[3])/
        ((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
      auxDDD = (-6*(3 + zeta[3])*((zetaD[3])*(zetaD[3])*(zetaD[3])) + 6*(-2 + zeta[3] + ((zeta[3])*(zeta[3])))*zetaD[3]*zetaDD[3] - 
        ((-1 + zeta[3])*(-1 + zeta[3]))*(1 + zeta[3])*zetaDDD[3])/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
      aux21D = 0.;
      aux21DD = 0.;
      aux21DDD = 0;
      aux22D = (-3*(-1 + (zeta[3]*zeta[3]))*zetaD[2] + 6*zeta[2]*(2 + zeta[3])*zetaD[3])/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
      aux22DD = (12*(-2 + zeta[3] + (zeta[3]*zeta[3]))*zetaD[2]*zetaD[3] - 3*((-1 + zeta[3])*(-1 + zeta[3]))*(1 + zeta[3])*zetaDD[2] + 
        6*zeta[2]*(-3*(3 + zeta[3])*(zetaD[3]*zetaD[3]) + (-2 + zeta[3] + (zeta[3]*zeta[3]))*zetaDD[3]))/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
      aux22DDD = (3*(-6*(-1 + zeta[3])*zetaD[2]*(3*(3 + zeta[3])*((zetaD[3])*(zetaD[3])) - 
        (-2 + zeta[3] + ((zeta[3])*(zeta[3])))*zetaDD[3]) + ((-1 + zeta[3])*(-1 + zeta[3]))*(6*(2 + zeta[3])*zetaD[3]*zetaDD[2] - 
        (-1 + ((zeta[3])*(zeta[3])))*zetaDDD[2]) + 2*zeta[2]*(12*(4 + zeta[3])*((zetaD[3])*(zetaD[3])*(zetaD[3])) - 
        9*(-3 + 2*zeta[3] + ((zeta[3])*(zeta[3])))*zetaD[3]*zetaDD[3] + (2 - 3*zeta[3] + ((zeta[3])*(zeta[3])*(zeta[3])))*zetaDDD[3])))/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
      aux31D = 0.;
      aux31DD = 0.;
      aux31DDD = 0.;
      aux32D = (4*zeta[2]*(-2 + zeta[3] + (zeta[3]*zeta[3]))*zetaD[2] - 6*(zeta[2]*zeta[2])*(3 + zeta[3])*zetaD[3])/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
      aux32DD = (4*(2 - 3*zeta[3] + (zeta[3]*zeta[3]*zeta[3]))*(zetaD[2]*zetaD[2]) - 
        24*zeta[2]*(-3 + 2*zeta[3] + (zeta[3]*zeta[3]))*zetaD[2]*zetaD[3] + 4*zeta[2]*(2 - 3*zeta[3] + (zeta[3]*zeta[3]*zeta[3]))*zetaDD[2] + 6*(zeta[2]*zeta[2])*
        (4*(4 + zeta[3])*(zetaD[3]*zetaD[3]) - (-3 + 2*zeta[3] + (zeta[3]*zeta[3]))*zetaDD[3]))/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));        
      aux32DDD = (-2*(18*((-1 + zeta[3])*(-1 + zeta[3]))*(3 + zeta[3])*((zetaD[2])*(zetaD[2]))*
        zetaD[3] - 6*(-1 + zeta[3])*zetaD[2]*((2 - 3*zeta[3] + ((zeta[3])*(zeta[3])*(zeta[3])))*zetaDD[2] + 
        3*zeta[2]*(4*(4 + zeta[3])*((zetaD[3])*(zetaD[3])) - (-3 + 2*zeta[3] + ((zeta[3])*(zeta[3])))*zetaDD[3])) + 
        zeta[2]*(-2*((-1 + zeta[3])*(-1 + zeta[3]))*(-9*(3 + zeta[3])*zetaD[3]*zetaDD[2] + 
        (-2 + zeta[3] + ((zeta[3])*(zeta[3])))*zetaDDD[2]) + 3*zeta[2]*(20*(5 + zeta[3])*((zetaD[3])*(zetaD[3])*(zetaD[3])) - 
        12*(-4 + 3*zeta[3] + ((zeta[3])*(zeta[3])))*zetaD[3]*zetaDD[3] + ((-1 + zeta[3])*(-1 + zeta[3]))*(3 + zeta[3])*zetaDDD[3]))))/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));   
      aux2D = aux21D*aux22+aux21*aux22D;
      aux2DD = aux21DD*aux22+aux21D*aux22D+aux21D*aux22D+aux21*aux22DD; 
      aux2DDD = aux21DDD*aux22+aux21DD*aux22D+aux21DD*aux22D+aux21D*aux22DD+aux21DD*aux22D+aux21D*aux22DD+aux21D*aux22DD+aux21*aux22DDD;
      aux3D = aux31D*aux32+aux31*aux32D;
      aux3DD = aux31DD*aux32+aux31D*aux32D+aux31D*aux32D+aux31*aux32DD; 
      aux3DDD = aux31DDD*aux32+aux31DD*aux32D+aux31DD*aux32D+aux31D*aux32DD+aux31DD*aux32D+aux31D*aux32DD+aux31D*aux32DD+aux31*aux32DDD;

      auxT = -(((1 + zeta[3])*zetaT[3])/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])));
      auxTT = (2*(2 + zeta[3])*(zetaT[3]*zetaT[3]) - (-1 + (zeta[3]*zeta[3]))*zetaTT[3])/
        ((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
      //aux21T,  the same as in ghs calculations
      //aux21TT, the same as in ghs calculations
      aux22T = (-3*(-1 + (zeta[3]*zeta[3]))*zetaT[2] + 6*zeta[2]*(2 + zeta[3])*zetaT[3])/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
      aux22TT = (12*(-2 + zeta[3] + (zeta[3]*zeta[3]))*zetaT[2]*zetaT[3] - 3*((-1 + zeta[3])*(-1 + zeta[3]))*(1 + zeta[3])*zetaTT[2] + 
        6*zeta[2]*(-3*(3 + zeta[3])*(zetaT[3]*zetaT[3]) + (-2 + zeta[3] + (zeta[3]*zeta[3]))*zetaTT[3]))/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
      //aux31T, the same as in ghs calculations
      //aux31TT, the same as in ghs calculations
      aux32T = (4*zeta[2]*(-2 + zeta[3] + (zeta[3]*zeta[3]))*zetaT[2] - 6*(zeta[2]*zeta[2])*(3 + zeta[3])*zetaT[3])/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));
      aux32TT = (4*(2 - 3*zeta[3] + (zeta[3]*zeta[3]*zeta[3]))*(zetaT[2]*zetaT[2]) - 
        24*zeta[2]*(-3 + 2*zeta[3] + (zeta[3]*zeta[3]))*zetaT[2]*zetaT[3] + 4*zeta[2]*(2 - 3*zeta[3] + (zeta[3]*zeta[3]*zeta[3]))*
        zetaTT[2] + 6*(zeta[2]*zeta[2])*(4*(4 + zeta[3])*(zetaT[3]*zetaT[3]) - 
        (-3 + 2*zeta[3] + (zeta[3]*zeta[3]))*zetaTT[3]))/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]));          
      aux2T = aux21T*aux22+aux21*aux22T;
      aux2TT = aux21TT*aux22+aux21T*aux22T+aux21T*aux22T+aux21*aux22TT;
      aux3T = aux31T*aux32+aux31*aux32T;
      aux3TT = aux31TT*aux32+aux31T*aux32T+aux31T*aux32T+aux31*aux32TT;

      Dghs[idx] = aux+aux2+aux3; 
      for (auto jj = 0; jj < ncomp; jj++) DghsDxk(idx,jj) = auxDxj[jj]+aux2Dxj[jj]+aux3Dxj[jj];
      DghsD[idx] = auxD+aux2D+aux3D; 
      DghsDD[idx] = auxDD+aux2DD+aux3DD;
      DghsDDD[idx] = auxDDD+aux2DDD+aux3DDD; 
      DghsT[idx] = auxT+aux2T+aux3T; 
      DghsTT[idx] = auxTT+aux2TT+aux3TT;        
      
      idx += 1;  
    }
  }   

  summation = 0.;summationD = 0.,summationDD = 0.,summationDDD = 0.;summationT = 0.;summationTT = 0.;
  std::fill(summationDxj.begin(),summationDxj.end(),0.);
  for (auto i = 0; i < ncomp; i++)
  {
    aux = (ghs[i*ncomp+i]*ghs[i*ncomp+i]);
    summation += x[i]*(m(i)-1.)/ghs[i*ncomp+i]*Dghs[i*ncomp+i];
    for (auto j = 0; j < ncomp; j++) summationDxj[i] += x[j]*(m(j)-1.)*(1./ghs[j*ncomp+j]*
      DghsDxk[i+ncomp*(j+ncomp*j)]-1./ghs[j*ncomp+j]/ghs[j*ncomp+j]*
      ghsDxk[i+ncomp*(j+ncomp*j)]*Dghs[j*ncomp+j]);
    summationDxj[i] += (m(i)-1.)/ghs[i*ncomp+i]*Dghs[i*ncomp+i];
    summationD += ((-1 + m(i))*x[i]*DghsD[i*ncomp+i])/ghs[i*ncomp+i] - ((-1 + m(i))*x[i]*Dghs[i*ncomp+i]*ghsD[i*ncomp+i])/aux; 
    summationDD += (-2*(-1 + m(i))*x[i]*DghsD[i*ncomp+i]*ghsD[i*ncomp+i])/(aux) + (2*(-1 + m(i))*x[i]*Dghs[i*ncomp+i]*
    (ghsD[i*ncomp+i]*ghsD[i*ncomp+i]))/(ghs[i*ncomp+i]*ghs[i*ncomp+i]*ghs[i*ncomp+i]) + ((-1 + m(i))*x[i]*DghsDD[i*ncomp+i])/ghs[i*ncomp+i] - 
    ((-1 + m(i))*x[i]*Dghs[i*ncomp+i]*ghsDD[i*ncomp+i])/(aux);
    summationDDD += ((-1 + m(i))*x[i]*(((ghs[i*ncomp+i])*(ghs[i*ncomp+i])*(ghs[i*ncomp+i]))*DghsDDD[i*ncomp+i] - 
       6*Dghs[i*ncomp+i]*((ghsD[i*ncomp+i])*(ghsD[i*ncomp+i]))*ghsD[i*ncomp+i] + 
       2*ghs[i*ncomp+i]*(((ghsD[i*ncomp+i])*(ghsD[i*ncomp+i]))*DghsD[i*ncomp+i] + Dghs[i*ncomp+i]*ghsDD[i*ncomp+i]*ghsD[i*ncomp+i] + 
       2*ghsD[i*ncomp+i]*(DghsD[i*ncomp+i]*ghsD[i*ncomp+i] + Dghs[i*ncomp+i]*ghsDD[i*ncomp+i])) - 
       ((ghs[i*ncomp+i])*(ghs[i*ncomp+i]))*(ghsDD[i*ncomp+i]*DghsD[i*ncomp+i] + 2*ghsD[i*ncomp+i]*DghsDD[i*ncomp+i] + 
       DghsDD[i*ncomp+i]*ghsD[i*ncomp+i] + 2*DghsD[i*ncomp+i]*ghsDD[i*ncomp+i] + 
       Dghs[i*ncomp+i]*ghsDDD[i*ncomp+i])))/((ghs[i*ncomp+i])*(ghs[i*ncomp+i])*(ghs[i*ncomp+i])*(ghs[i*ncomp+i]));
    summationT += ((-1 + m(i))*x[i]*DghsT[i*ncomp+i])/ghs[i*ncomp+i] - ((-1 + m(i))*x[i]*Dghs[i*ncomp+i]*ghsT[i*ncomp+i])/aux;
    summationTT += (-2*(-1 + m(i))*x[i]*DghsT[i*ncomp+i]*ghsT[i*ncomp+i])/(aux) + (2*(-1 + m(i))*x[i]*Dghs[i*ncomp+i]*
    ((ghsT[i*ncomp+i])*(ghsT[i*ncomp+i])))/(ghs[i*ncomp+i]*ghs[i*ncomp+i]*ghs[i*ncomp+i]) + ((-1 + m(i))*x[i]*DghsTT[i*ncomp+i])/ghs[i*ncomp+i] - 
    ((-1 + m(i))*x[i]*Dghs[i*ncomp+i]*ghsTT[i*ncomp+i])/(aux);        
  }
  //Results.testVecDeriv = summationDxj;
  //Results.testVec[0] = summation;

  hc.Z = m_avg*Zhs - summation; // EQ. A25
  for (auto j = 0; j < ncomp; j++) hc.Zx[j] = m(j)*Zhs+m_avg*ZhsDxj[j]-summationDxj[j];
  hc.ZD = m_avg*ZhsD - summationD; // derivative of Zhc wrt rho
  hc.ZDD = m_avg*ZhsDD - summationDD; // second derivative of Zhc wrt rho
  hc.ZDDD = m_avg*ZhsDDD - summationDDD; // third derivative of Zhc wrt rho
  hc.ZT = m_avg*ZhsT - summationT; // derivative of Zhc wrt T
  hc.ZTT = m_avg*ZhsTT - summationTT; // second derivative of Zhc wrt T  

  /*int nnn = 1;
  Vec<double> veccT(nnn),veccTT(nnn);
  for (auto i = 0; i < nnn; i++) {veccT[i] = hc.ZT; veccTT[i] = hc.ZTT;}
  printMatrixAs1DVector(veccT,nnn,1);
  printMatrixAs1DVector(veccTT,nnn,1);  */

  // Begin calculating ln of fugacity coefficients and Chemical Potential  
  static double a_hs,a_hsD,a_hsT,a_hsTT;  
  auto logvar = log(1.-zeta[3]);
  for (auto j = 0; j < ncomp; j++) logvarDxj[j] = -DzetaiDxj(3,j)/(1. - zeta[3]); 
  auto logvarD = -zetaD[3]/(1. - zeta[3]);
  auto logvarT = -zetaT[3]/(1. - zeta[3]);

  a_hs = 1./zeta[0]*(3.*zeta[1]*zeta[2]/(1.-zeta[3]) + (zeta[2]*zeta[2]*zeta[2])/(zeta[3]*((1.-zeta[3])*(1.-zeta[3])))
      + ((zeta[2]*zeta[2]*zeta[2])/(zeta[3]*zeta[3]) - zeta[0])*logvar); // EQ. A6,  Helmholtz free energy of the hard-sphere fluid on a per-segment basis

  a_hsD = -logvarD - (zeta[2]*(logvar*(zeta[2]*zeta[2])*((-1 + zeta[3])*(-1 + zeta[3])) + zeta[3]*((zeta[2]*zeta[2]) - 3*zeta[1]*(-1 + zeta[3])*zeta[3]))*
    zetaD[0])/((zeta[0]*zeta[0])*((-1 + zeta[3])*(-1 + zeta[3]))*(zeta[3]*zeta[3])) + ((-3*zeta[1]*zetaD[2])/(-1 + zeta[3]) + 
    (3*(zeta[2]*zeta[2])*(logvar + zeta[3]/((-1 + zeta[3])*(-1 + zeta[3])))*zetaD[2])/(zeta[3]*zeta[3]) - 
    (3*zeta[2]*((-1 + zeta[3])*zetaD[1] - zeta[1]*zetaD[3]))/((-1 + zeta[3])*(-1 + zeta[3])) + ((zeta[2]*zeta[2]*zeta[2])*(-2*logvar*zetaD[3] - 
    (2*(zeta[3]*zeta[3])*zetaD[3])/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])) + zeta[3]*(logvarD - zetaD[3]/((-1 + zeta[3])*(-1 + zeta[3])))))/(zeta[3]*zeta[3]*zeta[3]))/zeta[0];  

  a_hsT = 1/zeta[0]*(3*(zetaT[1]*zeta[2] + zeta[1]*zetaT[2])/(1-zeta[3])
      + 3*zeta[1]*zeta[2]*zetaT[3]/((1.-zeta[3])*(1.-zeta[3])) + 3*(zeta[2]*zeta[2])*zetaT[2]/zeta[3]/((1.-zeta[3])*(1.-zeta[3]))
      + (zeta[2]*zeta[2]*zeta[2])*zetaT[3]*(3*zeta[3]-1)/(zeta[3]*zeta[3])/((1.-zeta[3])*(1.-zeta[3])*(1.-zeta[3]))
      + (3*(zeta[2]*zeta[2])*zetaT[2]*zeta[3] - 2*(zeta[2]*zeta[2]*zeta[2])*zetaT[3])/(zeta[3]*zeta[3]*zeta[3])
      * logvar + (zeta[0]-(zeta[2]*zeta[2]*zeta[2])/(zeta[3]*zeta[3]))*zetaT[3]/(1-zeta[3])); // Derivative of a_hs wrt Temperature

  a_hsTT = (-2*zeta[0]*(1 - zeta[3])*zeta[3]*zetaT[0]*(3*zeta[2]*((-1 + zeta[3])*(-1 + zeta[3]))*(zeta[3]*zeta[3]*zeta[3])*
      zetaT[1] - 3*(zeta[2]*zeta[2])*(-1 + zeta[3])*(zeta[3]*zeta[3])*zetaT[2] + 3*zeta[1]*((-1 + zeta[3])*(-1 + zeta[3]))*(zeta[3]*zeta[3]*zeta[3])*
      zetaT[2] + (zeta[2]*zeta[2]*zeta[2])*(-1 + zeta[3])*zeta[3]*zetaT[3] + 2*(zeta[2]*zeta[2]*zeta[2])*(zeta[3]*zeta[3])*zetaT[3] - 3*zeta[1]*zeta[2]*(-1 + zeta[3])*(zeta[3]*zeta[3]*zeta[3])*
      zetaT[3] + ((-1 + zeta[3])*(-1 + zeta[3]))*zeta[3]*(-(zeta[2]*zeta[2]*zeta[2]) + zeta[0]*(zeta[3]*zeta[3]))*zetaT[3] + logvar*((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]))*
      ((zeta[3]*zeta[3]*zeta[3])*zetaT[0] - 3*(zeta[2]*zeta[2])*zeta[3]*zetaT[2] + 2*(zeta[2]*zeta[2]*zeta[2])*zetaT[3])) + ((-1 + zeta[3])*(-1 + zeta[3]))*(zeta[3]*zeta[3])*
      ((zeta[2]*zeta[2]*zeta[2])*zeta[3] - 3*zeta[1]*zeta[2]*(-1 + zeta[3])*(zeta[3]*zeta[3]) + logvar*((-1 + zeta[3])*(-1 + zeta[3]))*
      ((zeta[2]*zeta[2]*zeta[2]) - zeta[0]*(zeta[3]*zeta[3])))*(2*(zetaT[0]*zetaT[0]) - zeta[0]*zetaTT[0]) + (zeta[0]*zeta[0])*(6*((-1 + zeta[3])*(-1 + zeta[3]))*(zeta[3]*zeta[3]*zeta[3]*zeta[3])*
      zetaT[1]* (-((-1 + zeta[3])*zetaT[2]) + zeta[2]*zetaT[3]) + 2*(zeta[2]*zeta[2])*(-1 + zeta[3])*(zeta[3]*zeta[3])*zetaT[3]*
      (-3*(-1 + zeta[3])*zetaT[2] + 2*zeta[2]*zetaT[3]) - 2*((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]))*zeta[3]*zetaT[3]*((zeta[3]*zeta[3]*zeta[3])*zetaT[0] - 
      3*(zeta[2]*zeta[2])*zeta[3]*zetaT[2] + 2*(zeta[2]*zeta[2]*zeta[2])*zetaT[3]) - 3*zeta[2]*((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]))*(zeta[3]*zeta[3]*zeta[3]*zeta[3])*
      zetaTT[1] - ((-1 + zeta[3])*(-1 + zeta[3]))*(zeta[3]*zeta[3])*((zeta[2]*zeta[2]*zeta[2]) - zeta[0]*(zeta[3]*zeta[3]))*((zetaT[3]*zetaT[3]) - 
      (-1 + zeta[3])*zetaTT[3]) - (zeta[2]*zeta[2]*zeta[2])*((-1 + zeta[3])*(-1 + zeta[3]))*zeta[3]*(-2*(zetaT[3]*zetaT[3]) + zeta[3]*zetaTT[3]) + 
      3*zeta[1]*(1 - zeta[3])*(zeta[3]*zeta[3]*zeta[3]*zeta[3])*(-2*(-1 + zeta[3])*zetaT[2]*zetaT[3] + ((-1 + zeta[3])*(-1 + zeta[3]))*zetaTT[2] + 
      zeta[2]*(2*(zetaT[3]*zetaT[3]) - (-1 + zeta[3])*zetaTT[3])) + zeta[2]*(zeta[3]*zeta[3]*zeta[3])*(-12*zeta[2]*(-1 + zeta[3])*zetaT[2]*
      zetaT[3] + 3*((-1 + zeta[3])*(-1 + zeta[3]))*(2*(zetaT[2]*zetaT[2]) + zeta[2]*zetaTT[2]) + 2*(zeta[2]*zeta[2])*(3*(zetaT[3]*zetaT[3]) - 
      (-1 + zeta[3])*zetaTT[3])) - logvar*((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]))*(-6*zeta[2]*(zeta[3]*zeta[3])*(zetaT[2]*zetaT[2]) + 
      (zeta[3]*zeta[3]*zeta[3]*zeta[3])*zetaTT[0] - 3*(zeta[2]*zeta[2])*zeta[3]*(-4*zetaT[2]*zetaT[3] + zeta[3]*zetaTT[2]) + (zeta[2]*zeta[2]*zeta[2])*(-6*(zetaT[3]*zetaT[3]) + 
      2*zeta[3]*zetaTT[3]))))/((zeta[0]*zeta[0]*zeta[0])*((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]))*(zeta[3]*zeta[3]*zeta[3]*zeta[3])); // second derivative of a_hs wrt Temperature    


  summation = 0.;
  summationD = 0.;
  summationT = 0.;
  summationTT = 0.;
  for (auto i = 0; i < ncomp; i++) 
  {
    aux = x[i]*(m(i)-1.);
    summation += aux*log(ghs[i*ncomp+i]);
    summationD += aux/ghs[i*ncomp+i]*ghsD[i*ncomp+i];
    summationT += aux/ghs[i*ncomp+i]*ghsT[i*ncomp+i];
    summationTT += aux*(ghsTT[i*ncomp+i]/ghs[i*ncomp+i]-ghsT[i*ncomp+i]*ghsT[i*ncomp+i]/ghs[i*ncomp+i]/ghs[i*ncomp+i]);
  }

  hc.a = m_avg*a_hs - summation;  // EQ. A4, hard-chain reference contribution to Helmholtz Free Energy
  hc.aD = m_avg*a_hsD - summationD; // Derivative of a_hc wrt Density 
  hc.aT = m_avg*a_hsT - summationT; // Derivative of a_hc wrt Temperature
  hc.aTT = m_avg*a_hsTT - summationTT; // second derivative of a_hc wrt Temperature

  /*int nnn = 1;
  Vec<double> veccT(nnn),veccTT(nnn);
  for (auto i = 0; i < nnn; i++) {veccT[i] = hc.aT; veccTT[i] = hc.aTT;}
  printMatrixAs1DVector(veccT,nnn,1);
  printMatrixAs1DVector(veccTT,nnn,1);*/

  static double Dzeta_Dx[4];
  static double D2zeta_Dx_Drho[4];
  static double D2zeta_Dx_DT[4];
  idx = 0;
  for (auto i = 0; i < ncomp; i++) 
  {
    auto p_di = 1.; 
    for (auto j = 0; j < 4; j++) 
    {
      Dzeta_Dx[j] = pi/6.*num_den*m(i)*p_di; // EQ A.34
      D2zeta_Dx_Drho[j] = Dzeta_Dx[j]/num_den*num_denD;
      D2zeta_Dx_DT[j] = Dzeta_Dx[j]*((double) j)/d[i]*dDT[i];
      p_di *= d[i];
    }

    Dahs_Dx[i] = -Dzeta_Dx[0]/zeta[0]*a_hs + 1./zeta[0]*(3.*(Dzeta_Dx[1]*zeta[2]
      + zeta[1]*Dzeta_Dx[2])/(1.-zeta[3]) + 3.*zeta[1]*zeta[2]*Dzeta_Dx[3]
      /(1.-zeta[3])/(1.-zeta[3]) + 3.*zeta[2]*zeta[2]*Dzeta_Dx[2]/zeta[3]/(1.-zeta[3])/(1.-zeta[3])
      + (zeta[2]*zeta[2]*zeta[2])*Dzeta_Dx[3]*(3*zeta[3]-1.)/zeta[3]/zeta[3]/((1.-zeta[3])*(1.-zeta[3])*(1.-zeta[3]))
      + logvar*((3.*zeta[2]*zeta[2]*Dzeta_Dx[2]*zeta[3] -
      2.*(zeta[2]*zeta[2]*zeta[2])*Dzeta_Dx[3])/(zeta[3]*zeta[3]*zeta[3]) - Dzeta_Dx[0]) +
      (zeta[0]-(zeta[2]*zeta[2]*zeta[2])/zeta[3]/zeta[3])*Dzeta_Dx[3]/(1.-zeta[3])); // EQ. 36

    D2ahs_Dx_Drho[i] = (-(Dzeta_Dx[0]*zeta[0]*a_hsD) - a_hs*zeta[0]*D2zeta_Dx_Drho[0] + 
      a_hs*Dzeta_Dx[0]*zetaD[0] - 1.*((3.*Dzeta_Dx[3]*zeta[1]*zeta[2])/((-1. + zeta[3])*(-1. + zeta[3])) + 
      (-3.*Dzeta_Dx[2]*zeta[1] - 3.*Dzeta_Dx[1]*zeta[2])/(-1. + zeta[3]) - (1.*Dzeta_Dx[3]*(zeta[0] - (zeta[2]*zeta[2]*zeta[2])/(zeta[3]*zeta[3])))/
      (-1. + zeta[3]) - (3.*Dzeta_Dx[3]*(zeta[2]*zeta[2]*zeta[2])*(-1./3. + zeta[3]))/(((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]))*(zeta[3]*zeta[3])) + 
      (3.*Dzeta_Dx[2]*(zeta[2]*zeta[2]))/(((-1. + zeta[3])*(-1. + zeta[3]))*zeta[3]) + logvar*(-Dzeta_Dx[0] + ((zeta[2]*zeta[2])*
      (-2.*Dzeta_Dx[3]*zeta[2] + 3.*Dzeta_Dx[2]*zeta[3]))/(zeta[3]*zeta[3]*zeta[3])))* zetaD[0] + 1.*zeta[0]*
      ((3.*(zeta[2]*zeta[2])*D2zeta_Dx_Drho[2])/(((-1. + zeta[3])*(-1. + zeta[3]))*zeta[3]) + (3.*zeta[1]*zeta[2]*D2zeta_Dx_Drho[3])/((-1. + zeta[3])*(-1. + zeta[3])) - 
      (1.*(zeta[0] - (zeta[2]*zeta[2]*zeta[2])/(zeta[3]*zeta[3]))*D2zeta_Dx_Drho[3])/(-1. + zeta[3]) - (3.*(zeta[2]*zeta[2]*zeta[2])*(-1./3. + zeta[3])*
      D2zeta_Dx_Drho[3])/(((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]))*(zeta[3]*zeta[3])) +  (-Dzeta_Dx[0] + ((zeta[2]*zeta[2])*
      (-2.*Dzeta_Dx[3]*zeta[2] + 3.*Dzeta_Dx[2]*zeta[3]))/(zeta[3]*zeta[3]*zeta[3]))*logvarD + (3.*Dzeta_Dx[3]*zeta[2]*zetaD[1])/
      ((-1. + zeta[3])*(-1. + zeta[3])) + (3.*Dzeta_Dx[3]*zeta[1]*zetaD[2])/((-1. + zeta[3])*(-1. + zeta[3])) - (9.*Dzeta_Dx[3]*(zeta[2]*zeta[2])*
      (-1./3. + zeta[3])*zetaD[2])/(((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]))*(zeta[3]*zeta[3])) + 
      (6.*Dzeta_Dx[2]*zeta[2]*zetaD[2])/(((-1. + zeta[3])*(-1. + zeta[3]))*zeta[3]) - (3.*(zeta[2]*D2zeta_Dx_Drho[1] + zeta[1]*D2zeta_Dx_Drho[2] + 
      Dzeta_Dx[2]*zetaD[1] + Dzeta_Dx[1]*zetaD[2]))/(-1. + zeta[3]) - (6.*Dzeta_Dx[3]*zeta[1]*zeta[2]*zetaD[3])/
      ((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])) + (3.*(Dzeta_Dx[2]*zeta[1] + Dzeta_Dx[1]*zeta[2])*
      zetaD[3])/((-1. + zeta[3])*(-1. + zeta[3])) + (Dzeta_Dx[3]*(zeta[0] - (zeta[2]*zeta[2]*zeta[2])/(zeta[3]*zeta[3]))*
      zetaD[3])/((-1. + zeta[3])*(-1. + zeta[3])) + (6.*Dzeta_Dx[3]*(zeta[2]*zeta[2]*zeta[2])*(-1./3. + zeta[3])*
      zetaD[3])/(((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]))*(zeta[3]*zeta[3]*zeta[3])) - (3.*Dzeta_Dx[3]*(zeta[2]*zeta[2]*zeta[2])*zetaD[3])/
      (((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]))*(zeta[3]*zeta[3])) - (3.*Dzeta_Dx[2]*(zeta[2]*zeta[2])*zetaD[3])/
      (((-1. + zeta[3])*(-1. + zeta[3]))*(zeta[3]*zeta[3])) + (9.*Dzeta_Dx[3]*(zeta[2]*zeta[2]*zeta[2])*(-1./3. + zeta[3])*
      zetaD[3])/(((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]))*(zeta[3]*zeta[3])) - (6.*Dzeta_Dx[2]*(zeta[2]*zeta[2])*zetaD[3])/
      (((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]))*zeta[3]) - (1.*logvar*((zeta[3]*zeta[3]*zeta[3]*zeta[3])*D2zeta_Dx_Drho[0] + 
      zeta[2]*(zeta[3]*zeta[3])*(-3.*zeta[2]*D2zeta_Dx_Drho[2] - 6.*Dzeta_Dx[2]*zetaD[2]) - 6.*Dzeta_Dx[3]*(zeta[2]*zeta[2]*zeta[2])*zetaD[3] + 
      (zeta[2]*zeta[2])*zeta[3]*(2.*zeta[2]*D2zeta_Dx_Drho[3] + 6.*Dzeta_Dx[3]*zetaD[2] + 6.*Dzeta_Dx[2]*zetaD[3])))/(zeta[3]*zeta[3]*zeta[3]*zeta[3]) - 
      (1.*Dzeta_Dx[3]*(zetaD[0] + ((zeta[2]*zeta[2])*(-3*zeta[3]*zetaD[2] + 2*zeta[2]*zetaD[3]))/(zeta[3]*zeta[3]*zeta[3])))/(-1. + zeta[3])))/
      (zeta[0]*zeta[0]);

    D2ahs_Dx_DT[i] = (-(Dzeta_Dx[0]*zeta[0]*a_hsT) - a_hs*zeta[0]*D2zeta_Dx_DT[0] + 
      a_hs*Dzeta_Dx[0]*zetaT[0] - 1.*((3.*Dzeta_Dx[3]*zeta[1]*zeta[2])/((-1. + zeta[3])*(-1. + zeta[3])) + 
      (-3.*Dzeta_Dx[2]*zeta[1] - 3.*Dzeta_Dx[1]*zeta[2])/(-1. + zeta[3]) - (1.*Dzeta_Dx[3]*(zeta[0] - (zeta[2]*zeta[2]*zeta[2])/(zeta[3]*zeta[3])))/
      (-1. + zeta[3]) - (3.*Dzeta_Dx[3]*(zeta[2]*zeta[2]*zeta[2])*(-1./3. + zeta[3]))/(((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]))*(zeta[3]*zeta[3])) + 
      (3.*Dzeta_Dx[2]*(zeta[2]*zeta[2]))/(((-1. + zeta[3])*(-1. + zeta[3]))*zeta[3]) + logvar*(-Dzeta_Dx[0] + ((zeta[2]*zeta[2])*
      (-2.*Dzeta_Dx[3]*zeta[2] + 3.*Dzeta_Dx[2]*zeta[3]))/(zeta[3]*zeta[3]*zeta[3])))* zetaT[0] + 1.*zeta[0]*
      ((3.*(zeta[2]*zeta[2])*D2zeta_Dx_DT[2])/(((-1. + zeta[3])*(-1. + zeta[3]))*zeta[3]) + (3.*zeta[1]*zeta[2]*D2zeta_Dx_DT[3])/((-1. + zeta[3])*(-1. + zeta[3])) - 
      (1.*(zeta[0] - (zeta[2]*zeta[2]*zeta[2])/(zeta[3]*zeta[3]))*D2zeta_Dx_DT[3])/(-1. + zeta[3]) - (3.*(zeta[2]*zeta[2]*zeta[2])*(-1./3. + zeta[3])*
      D2zeta_Dx_DT[3])/(((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]))*(zeta[3]*zeta[3])) +  (-Dzeta_Dx[0] + ((zeta[2]*zeta[2])*
      (-2.*Dzeta_Dx[3]*zeta[2] + 3.*Dzeta_Dx[2]*zeta[3]))/(zeta[3]*zeta[3]*zeta[3]))*logvarT + (3.*Dzeta_Dx[3]*zeta[2]*zetaT[1])/
      ((-1. + zeta[3])*(-1. + zeta[3])) + (3.*Dzeta_Dx[3]*zeta[1]*zetaT[2])/((-1. + zeta[3])*(-1. + zeta[3])) - (9.*Dzeta_Dx[3]*(zeta[2]*zeta[2])*
      (-1./3. + zeta[3])*zetaT[2])/(((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]))*(zeta[3]*zeta[3])) + 
      (6.*Dzeta_Dx[2]*zeta[2]*zetaT[2])/(((-1. + zeta[3])*(-1. + zeta[3]))*zeta[3]) - (3.*(zeta[2]*D2zeta_Dx_DT[1] + zeta[1]*D2zeta_Dx_DT[2] + 
      Dzeta_Dx[2]*zetaT[1] + Dzeta_Dx[1]*zetaT[2]))/(-1. + zeta[3]) - (6.*Dzeta_Dx[3]*zeta[1]*zeta[2]*zetaT[3])/
      ((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])) + (3.*(Dzeta_Dx[2]*zeta[1] + Dzeta_Dx[1]*zeta[2])*
      zetaT[3])/((-1. + zeta[3])*(-1. + zeta[3])) + (Dzeta_Dx[3]*(zeta[0] - (zeta[2]*zeta[2]*zeta[2])/(zeta[3]*zeta[3]))*
      zetaT[3])/((-1. + zeta[3])*(-1. + zeta[3])) + (6.*Dzeta_Dx[3]*(zeta[2]*zeta[2]*zeta[2])*(-1./3. + zeta[3])*
      zetaT[3])/(((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]))*(zeta[3]*zeta[3]*zeta[3])) - (3.*Dzeta_Dx[3]*(zeta[2]*zeta[2]*zeta[2])*zetaT[3])/
      (((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]))*(zeta[3]*zeta[3])) - (3.*Dzeta_Dx[2]*(zeta[2]*zeta[2])*zetaT[3])/
      (((-1. + zeta[3])*(-1. + zeta[3]))*(zeta[3]*zeta[3])) + (9.*Dzeta_Dx[3]*(zeta[2]*zeta[2]*zeta[2])*(-1./3. + zeta[3])*
      zetaT[3])/(((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]))*(zeta[3]*zeta[3])) - (6.*Dzeta_Dx[2]*(zeta[2]*zeta[2])*zetaT[3])/
      (((-1. + zeta[3])*(-1. + zeta[3])*(-1. + zeta[3]))*zeta[3]) - (1.*logvar*((zeta[3]*zeta[3]*zeta[3]*zeta[3])*D2zeta_Dx_DT[0] + 
      zeta[2]*(zeta[3]*zeta[3])*(-3.*zeta[2]*D2zeta_Dx_DT[2] - 6.*Dzeta_Dx[2]*zetaT[2]) - 6.*Dzeta_Dx[3]*(zeta[2]*zeta[2]*zeta[2])*zetaT[3] + 
      (zeta[2]*zeta[2])*zeta[3]*(2.*zeta[2]*D2zeta_Dx_DT[3] + 6.*Dzeta_Dx[3]*zetaT[2] + 6.*Dzeta_Dx[2]*zetaT[3])))/(zeta[3]*zeta[3]*zeta[3]*zeta[3]) - 
      (1.*Dzeta_Dx[3]*(zetaT[0] + ((zeta[2]*zeta[2])*(-3*zeta[3]*zetaT[2] + 2*zeta[2]*zetaT[3]))/(zeta[3]*zeta[3]*zeta[3])))/(-1. + zeta[3])))/
      (zeta[0]*zeta[0]);   

    for (auto j = 0; j < ncomp; j++) 
    {
      Dghsii_Dx[idx] = Dzeta_Dx[3]/(1.-zeta[3])/(1.-zeta[3]) + (d[j]*d[j]/(d[j]+d[j]))*
        (3.*Dzeta_Dx[2]/(1.-zeta[3])/(1.-zeta[3]) + 6.*zeta[2]*Dzeta_Dx[3]/((1.-zeta[3])*(1.-zeta[3])*(1.-zeta[3])))
        + ((d[j]*d[j]/(d[j]+d[j]))*(d[j]*d[j]/(d[j]+d[j])))*(4.*zeta[2]*Dzeta_Dx[2]/((1.-zeta[3])*(1.-zeta[3])*(1.-zeta[3]))
        + 6.*zeta[2]*zeta[2]*Dzeta_Dx[3]/((1.-zeta[3])*(1.-zeta[3])*(1.-zeta[3])*(1.-zeta[3]))); // EQ. A37

      D2ghsii_Dx_Drho[idx] = (2*((-1 + zeta[3])*(-1 + zeta[3]))*((-1 + zeta[3])*D2zeta_Dx_Drho[3] - 2*Dzeta_Dx[3]*zetaD[3]) + 
        3*d[j]*(-1 + zeta[3])*(((-1 + zeta[3])*(-1 + zeta[3]))*D2zeta_Dx_Drho[2] - 2*(-1 + zeta[3])*(Dzeta_Dx[3]*zetaD[2] + 
        Dzeta_Dx[2]*zetaD[3]) + 2*zeta[2]*(-((-1 + zeta[3])*D2zeta_Dx_Drho[3]) + 3*Dzeta_Dx[3]*zetaD[3])) + (d[j]*d[j])*(-2*Dzeta_Dx[2]*((-1 + zeta[3])*(-1 + zeta[3]))*zetaD[2] + 
        3*(zeta[2]*zeta[2])*((-1 + zeta[3])*D2zeta_Dx_Drho[3] - 4*Dzeta_Dx[3]*zetaD[3]) - 2*zeta[2]*(-1 + zeta[3])*((-1 + zeta[3])*D2zeta_Dx_Drho[2] - 
        3*(Dzeta_Dx[3]*zetaD[2] + Dzeta_Dx[2]*zetaD[3]))))/(2.*((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])));

      D2ghsii_Dx_DT[idx] =((-1 + zeta[3])*(2*((-1 + zeta[3])*(-1 + zeta[3]))*D2zeta_Dx_DT[3] + 3*d[j]*(-1 + zeta[3])*((-1 + zeta[3])*D2zeta_Dx_DT[2] - 
        2*zeta[2]*D2zeta_Dx_DT[3]) + (d[j]*d[j])*zeta[2]*(-2*(-1 + zeta[3])*D2zeta_Dx_DT[2] + 3*zeta[2]*D2zeta_Dx_DT[3])) + 
        2*Dzeta_Dx[3]*(-(((-1 + zeta[3])*(-1 + zeta[3]))*(3*d[j]*zetaT[2] + 2*zetaT[3])) - 3*d[j]*(zeta[2]*zeta[2])*(-((-1 + zeta[3])*dDT[j]) + 
        2*d[j]*zetaT[3]) - 3*zeta[2]*(-1 + zeta[3])*((-1 + zeta[3])*dDT[j] - d[j]*(d[j]*zetaT[2] + 3*zetaT[3]))) + Dzeta_Dx[2]*(-1 + zeta[3])*(-((3 + 4*d[j]*zeta[2] - 3*zeta[3])*(-1 + zeta[3])*
        dDT[j]) + 2*d[j]*(-3*(-1 + zeta[3])*zetaT[3] + d[j]*(-((-1 + zeta[3])*zetaT[2]) + 3*zeta[2]*zetaT[3]))))/(2.*((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])));

      idx += 1;  
    }
    
  }

  for (auto i = 0; i < ncomp; i++) 
  {
    for (auto j = 0; j < ncomp; j++)  Dahs_D2xi_xj(i,j) = (-(DzetaiDxj(0,i)*zeta[0]*Dahs_Dx[j]) + 
      a_hs*DzetaiDxj(0,i)*DzetaiDxj(0,j) - ((DzetaiDxj(3,i)*(zeta[0] - (zeta[2]*zeta[2]*zeta[2])/(zeta[3]*zeta[3])))/
      (1 - zeta[3]) + (3*DzetaiDxj(3,i)*zeta[1]*zeta[2])/((-1 + zeta[3])*(-1 + zeta[3])) - (3*
      (DzetaiDxj(2,i)*zeta[1] + DzetaiDxj(1,i)*zeta[2]))/(-1 + zeta[3]) + (3*DzetaiDxj(2,i)*(zeta[2]*zeta[2]))/(((-1 + zeta[3])*(-1 + zeta[3]))*zeta[3]) - 
      (DzetaiDxj(3,i)*(zeta[2]*zeta[2]*zeta[2])*(-1 + 3*zeta[3]))/(((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]))*(zeta[3]*zeta[3])) + 
      logvar*(-DzetaiDxj(0,i) + ((zeta[2]*zeta[2])*(-2*DzetaiDxj(3,i)*zeta[2] + 3*DzetaiDxj(2,i)*zeta[3]))/
      (zeta[3]*zeta[3]*zeta[3])))*DzetaiDxj(0,j) + (zeta[0]*(-(logvar*(-3*zeta[2]*(zeta[3]*zeta[3])*(2*DzetaiDxj(2,i)*DzetaiDxj(2,j)) - 6*DzetaiDxj(3,i)*(zeta[2]*zeta[2]*zeta[2])*DzetaiDxj(3,j) + 
      2*(zeta[2]*zeta[2])*zeta[3]*(3*DzetaiDxj(3,i)*DzetaiDxj(2,j) + 3*DzetaiDxj(2,i)*DzetaiDxj(3,j)))) + 
      (zeta[3]*(3*(zeta[2]*zeta[2])*(-1 + zeta[3])*zeta[3]*(DzetaiDxj(2,i)*(zeta[3]*zeta[3]*zeta[3])*logvarDxj[j] + 
      2*DzetaiDxj(3,i)*DzetaiDxj(2,j) + (zeta[3]*zeta[3])*(-3*DzetaiDxj(2,i)*logvarDxj[j] + 
      DzetaiDxj(3,i)*DzetaiDxj(2,j)) + DzetaiDxj(2,i)*(-logvarDxj[j] + DzetaiDxj(3,j)) - 
      zeta[3]*(-3*DzetaiDxj(2,i)*logvarDxj[j] + 5*DzetaiDxj(3,i)*DzetaiDxj(2,j) + 3*DzetaiDxj(2,i)*DzetaiDxj(3,j))) - 
      ((-1 + zeta[3])*(-1 + zeta[3]))*(zeta[3]*zeta[3]*zeta[3])*((-1 + zeta[3])*(DzetaiDxj(0,i)*(-1 + zeta[3])*
      logvarDxj[j] + DzetaiDxj(3,i)*DzetaiDxj(0,j) + 3*DzetaiDxj(2,i)*DzetaiDxj(1,j) + 3*DzetaiDxj(1,i)*DzetaiDxj(2,j)) + 
      3*zeta[1]*(-DzetaiDxj(3,i)*DzetaiDxj(2,j) - DzetaiDxj(2,i)*DzetaiDxj(3,j)) + 
      zeta[0]*(-DzetaiDxj(3,i)*DzetaiDxj(3,j))) + (zeta[2]*zeta[2]*zeta[2])*((zeta[3]*zeta[3]*zeta[3]*zeta[3])*
      (-2*DzetaiDxj(3,i)*logvarDxj[j]) + zeta[3]*(DzetaiDxj(3,i)*(8*logvarDxj[j] - 
      15*DzetaiDxj(3,j))) + (zeta[3]*zeta[3]*zeta[3])*(DzetaiDxj(3,i)*(8*logvarDxj[j] - 
      3*DzetaiDxj(3,j))) - 2*DzetaiDxj(3,i)*(logvarDxj[j] - 2*DzetaiDxj(3,j)) + (zeta[3]*zeta[3])*
      (4*DzetaiDxj(3,i)*(-3*logvarDxj[j] + 5*DzetaiDxj(3,j)))) - 3*zeta[2]*(-1 + zeta[3])*(zeta[3]*zeta[3])*
      (2*DzetaiDxj(2,i)*DzetaiDxj(2,j) - (zeta[3]*zeta[3])*(DzetaiDxj(3,i)*DzetaiDxj(1,j) + DzetaiDxj(1,i)*DzetaiDxj(3,j)) + zeta[3]*( 
      DzetaiDxj(3,i)*DzetaiDxj(1,j) - 2*DzetaiDxj(2,i)*DzetaiDxj(2,j) + DzetaiDxj(1,i)*DzetaiDxj(3,j) + 
      zeta[1]*(2*DzetaiDxj(3,i)*DzetaiDxj(3,j))))))/((-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3])*(-1 + zeta[3]))))/(zeta[3]*zeta[3]*zeta[3]*zeta[3]))/(zeta[0]*zeta[0]); 
  }

  //Results.testVecDeriv = Dahs_D2xi_xj;
  //Results.testVec =  Dahs_Dx;    

  std::fill(Dahc_Dx.begin(),Dahc_Dx.end(),0.);
  std::fill(D2ahc_Dx_Drho.begin(),D2ahc_Dx_Drho.end(),0.);
  std::fill(D2ahc_Dx_DT.begin(),D2ahc_Dx_DT.end(),0.);
  for (auto i = 0; i < ncomp; i++) 
  {
    for (auto j = 0; j < ncomp; j++) 
    {
      Dahc_Dx[i] += x[j]*(m(j)-1.)/ghs[j*ncomp+j]*Dghsii_Dx[i*ncomp+j];
      D2ahc_Dx_Drho[i] += x[j]*(m(j)-1.)*(-1./ghs[j*ncomp+j]/ghs[j*ncomp+j]*ghsD[j*ncomp+j]*Dghsii_Dx[i*ncomp+j] + 1./ghs[j*ncomp+j]*D2ghsii_Dx_Drho[i*ncomp+j]); 
      D2ahc_Dx_DT[i] += x[j]*(m(j)-1.)*(-1./ghs[j*ncomp+j]/ghs[j*ncomp+j]*ghsT[j*ncomp+j]*Dghsii_Dx[i*ncomp+j] + 1./ghs[j*ncomp+j]*D2ghsii_Dx_DT[i*ncomp+j]); 
    } 
    Dahc_Dx[i] = m(i)*a_hs + m_avg*Dahs_Dx[i] - Dahc_Dx[i] - (m(i)-1.)*log(ghs[i*ncomp+i]); // EQ. A35 
    D2ahc_Dx_Drho[i] = m(i)*a_hsD + m_avg*D2ahs_Dx_Drho[i] - D2ahc_Dx_Drho[i] - (m(i)-1.)/ghs[i*ncomp+i]*ghsD[i*ncomp+i]; 
    D2ahc_Dx_DT[i] = m(i)*a_hsT + m_avg*D2ahs_Dx_DT[i] - D2ahc_Dx_DT[i] - (m(i)-1.)/ghs[i*ncomp+i]*ghsT[i*ncomp+i]; 
  }

  for (auto mm = 0; mm < ncomp; mm++)
  {
    for (auto k = 0; k < ncomp; k++) 
    {
      summation = 0.;
      for (auto i = 0; i < ncomp; i++) summation += x[i]*(m(i)-1.)*(-1./ghs[i*ncomp+i]/
        ghs[i*ncomp+i]*ghsDxk[mm+ncomp*(i+ncomp*i)]*ghsDxk[k+ncomp*(i+ncomp*i)]+
        1./ghs[i*ncomp+i]*ghsD2xkxm[mm+ncomp*(k+ncomp*(i*ncomp+i))]);
      Dahc_D2xi_xj(k,mm) = m(k)*Dahs_Dx[mm]+m(mm)*Dahs_Dx[k]+m_avg*Dahs_D2xi_xj(k,mm)
        -(m(k)-1.)/ghs[k*ncomp+k]*ghsDxk[mm+ncomp*(k+ncomp*k)]-
        (m(mm)-1.)/ghs[mm*ncomp+mm]*ghsDxk[k+ncomp*(mm+ncomp*mm)]-summation;
    }
  } 

  //Results.testVecDeriv = Dahc_D2xi_xj;
  //Results.testVec =  Dahc_Dx;  
  //Results.testVecDeriv = Dahc_Dx;
  //Results.testVec[0] =  a_hc;  

  std::fill(mu_hcDxj.begin(),mu_hcDxj.end(),0.);
  for (auto i = 0; i < ncomp; i++) 
  {
    for (auto j = 0; j < ncomp; j++) 
    {
      hc.mu[i] += x[j]*Dahc_Dx[j];
      hc.muD[i] += x[j]*D2ahc_Dx_Drho[j];
      hc.muT[i] += x[j]*D2ahc_Dx_DT[j];
      for (auto mm = 0; mm < ncomp; mm++) mu_hcDxj(i,mm) += x[j]*Dahc_D2xi_xj(mm,j);
    }
    hc.mu[i] = hc.a + hc.Z + Dahc_Dx[i] - hc.mu[i]; // EQ. A33 
    for (auto mm = 0; mm < ncomp; mm++) mu_hcDxj(i,mm) = hc.Zx[mm]+Dahc_D2xi_xj(mm,i)-mu_hcDxj(i,mm);
    hc.muD[i] = hc.aD + hc.ZD + D2ahc_Dx_Drho[i] - hc.muD[i];
    hc.muT[i] = hc.aT + hc.ZT + D2ahc_Dx_DT[i] - hc.muT[i];
  }

  /*int nnn = ncomp;
  Vec<double> veccT(nnn);
  for (auto i = 0; i < nnn; i++) {veccT[i] = hc.muT[i];}
  printMatrixAs1DVector(veccT,nnn,1);
  int aaa = 2;*/

}

auto resizing_vectors(pcsaftProp &Results, int ncomp) -> void
{
    auto order = ncomp*s;
    logvarDxj.resize(ncomp);
    d.resize(ncomp);
    dDT.resize(ncomp);
    dDTT.resize(ncomp); // temperature-dependent diameter and its derivative wrt T
    p_dj.resize(ncomp);
    ghs.resize(ncomp*ncomp);
    ghsD.resize(ncomp*ncomp); // derivative of ghs wrt rho
    ghsDD.resize(ncomp*ncomp); // second derivative of ghs wrt rho
    ghsDDD.resize(ncomp*ncomp); // third derivative of ghs wrt rho
    ghsT.resize(ncomp*ncomp); // derivative of ghs wrt T  
    ghsTT.resize(ncomp*ncomp); // second derivative of ghs wrt T                                      
    Dghs.resize(ncomp*ncomp); //rho*Dghs_Drho
    DghsD.resize(ncomp*ncomp); // derivative of Dghs wrt rho
    DghsDD.resize(ncomp*ncomp); // second derivative of Dghs wrt rho
    DghsDDD.resize(ncomp*ncomp); // third derivative of Dghs wrt rho
    DghsT.resize(ncomp*ncomp); // derivative of Dghs wrt T
    DghsTT.resize(ncomp*ncomp); // second derivative of Dghs wrt T
    epsilon_ij.resize(ncomp*ncomp);
    sigma_ij.resize(ncomp*ncomp);
    mu_assocDxj.resize(ncomp*ncomp);mu_hcDxj.resize(ncomp*ncomp);mu_dispDxj.resize(ncomp*ncomp);mu_ionDxj.resize(ncomp*ncomp);
    col.resize(order);  
    psi.resize(order);  
    dXA.resize(order);  // Auxiliary vector for calculating all XA derivatives
    Dghsii_Dx.resize(ncomp*ncomp);
    D2ghsii_Dx_Drho.resize(ncomp*ncomp);
    D2ghsii_Dx_DT.resize(ncomp*ncomp);
    Dahs_Dx.resize(ncomp);
    Dahs_D2xi_xj.resize(ncomp*ncomp);
    D2ahs_Dx_Drho.resize(ncomp);
    D2ahs_Dx_DT.resize(ncomp);
    Dadisp_Dx.resize(ncomp);
    Dadisp_D2xi_xj.resize(ncomp*ncomp);
    D2adisp_Dx_Drho.resize(ncomp);
    D2adisp_Dx_DT.resize(ncomp);
    Dahc_Dx.resize(ncomp);
    Dahc_D2xi_xj.resize(ncomp*ncomp);
    D2ahc_Dx_Drho.resize(ncomp);
    D2ahc_Dx_DT.resize(ncomp);   
    Dmu_Drho.resize(ncomp);
    Dmu_DT.resize(ncomp);    
    S.resize(order);
    delta.resize(order*order);
    deltaD.resize(order*order);
    deltaDD.resize(order*order);
    deltaDDD.resize(order*order);
    deltaT.resize(order*order);
    deltaTT.resize(order*order); 
    delta_xm.resize(order*order*ncomp);
    delta_xm_xa.resize(order*order*ncomp*ncomp); 
    delta_xm_rho.resize(order*order*ncomp); 
    delta_xm_rho_rho.resize(order*order*ncomp);
    delta_xm_rho_rho_rho.resize(order*order*ncomp); 
    delta_xm_T.resize(order*order*ncomp); 
    delta_xm_T_T.resize(order*order*ncomp); 
    XA.resize(order);
    XA_old.resize(order);
    F.resize(order);        
    dif.resize(order);  
    indx.resize(order);    
    Fprime.resize(order*order);  
    lambda.resize(order*order);      
    inv_lambda.resize(order*order);
    XAT.resize(order);
    XATT.resize(order);
    XAD.resize(order);
    XADD.resize(order);
    XADDD.resize(order);
    psi2D.resize(order*ncomp); // Auxiliary vector for calculating XA derivatives wrt molar fraction
    psi3D.resize(order*ncomp*ncomp);
    XA_xm.resize(order*ncomp);
    XA_xm_xa.resize(order*ncomp*ncomp);
    XA_xm_T.resize(order*ncomp);
    XA_xm_T_T.resize(order*ncomp);
    XA_xm_rho.resize(order*ncomp);
    XA_xm_rho_rho.resize(order*ncomp);
    XA_xm_rho_rho_rho.resize(order*ncomp);
    a_assocDxj.resize(ncomp);
    dghs_xm_xa.resize(ncomp);
    summationDxj.resize(ncomp);
    C1D2xkxm.resize(ncomp*ncomp);C2D2xkxm.resize(ncomp*ncomp);
    C1Dxk.resize(ncomp);C2Dxk.resize(ncomp);
    DI1D2xjxm.resize(ncomp*ncomp);DI2D2xjxm.resize(ncomp*ncomp);
    I1D2xjxm.resize(ncomp*ncomp);I2D2xjxm.resize(ncomp*ncomp);
    DI1Dxj.resize(ncomp);DI2Dxj.resize(ncomp);
    I1Dxj.resize(ncomp);I2Dxj.resize(ncomp);
    aD2xjxm.resize(7*ncomp*ncomp);bD2xjxm.resize(7*ncomp*ncomp);
    aDxj.resize(7*ncomp);bDxj.resize(7*ncomp);
    m2epsilonsigma3Dxk.resize(ncomp);m2epsilon2sigma3Dxk.resize(ncomp);
    m2epsilonsigma3D2xkxm.resize(ncomp*ncomp);m2epsilon2sigma3D2xkxm.resize(ncomp*ncomp);
    auxDxj.resize(ncomp);aux2Dxj.resize(ncomp);aux3Dxj.resize(ncomp);aux21Dxj.resize(ncomp);aux22Dxj.resize(ncomp);aux31Dxj.resize(ncomp);aux32Dxj.resize(ncomp);
    auxD2xjxk.resize(ncomp*ncomp);aux2D2xjxk.resize(ncomp*ncomp);aux3D2xjxk.resize(ncomp*ncomp);
    aux21D2xjxk.resize(ncomp*ncomp);aux22D2xjxk.resize(ncomp*ncomp);
    aux31D2xjxk.resize(ncomp*ncomp);aux32D2xjxk.resize(ncomp*ncomp);
    ZhsDxj.resize(ncomp);
    DzetaiDxj.resize(4*ncomp);
    DghsDxk.resize(ncomp*ncomp*ncomp);
    ghsDxk.resize(ncomp*ncomp*ncomp);
    ghsD2xkxm.resize(ncomp*ncomp*ncomp*ncomp);
    etaDxj.resize(ncomp);
    Results.ln_fugacity.resize(ncomp);
    Results.D_ln_fugacity_Dxj.resize(ncomp*ncomp);
    Results.ln_fugacity_coefficients.resize(ncomp);
    Results.D_ln_fugacity_coefficients_Dxj.resize(ncomp*ncomp);
    Results.D_ln_fugacity_coefficients_Drho.resize(ncomp);
    Results.D_ln_fugacity_coefficients_DT.resize(ncomp);
    Results.D_ln_fugacity_coefficients_DP.resize(ncomp);
    Results.mu.resize(ncomp);
    Results.Zxj.resize(ncomp);
    Results.Pxj.resize(ncomp);
    assoc.Zx.resize(ncomp);
    assoc.mu.resize(ncomp);
    assoc.muD.resize(ncomp);
    assoc.muT.resize(ncomp);
    hc.Zx.resize(ncomp);
    hc.mu.resize(ncomp);
    hc.muD.resize(ncomp);
    hc.muT.resize(ncomp);    
    disp.Zx.resize(ncomp);
    disp.mu.resize(ncomp);
    disp.muD.resize(ncomp);
    disp.muT.resize(ncomp);
    ion.Zx.resize(ncomp);
    ion.mu.resize(ncomp);
    ion.muD.resize(ncomp);
    ion.muT.resize(ncomp);        

    // Variables for sigma as a function of T

    sigma0.resize(ncomp); sigmaNew.resize(ncomp); sigmaNewT.resize(ncomp); sigmaNewTT.resize(ncomp);
    sigma_ijT.resize(ncomp*ncomp); sigma_ijTT.resize(ncomp*ncomp);

    // Variables for kij as a function of T
    kijT.resize(ncomp*ncomp); kijTT.resize(ncomp*ncomp);

    // Variables for ionic term
    kappa_ionDxj.resize(ncomp); dielecConstDxj.resize(ncomp); q_ionic.resize(ncomp);
    kai.resize(ncomp);kaiPlus1.resize(ncomp); auxChi.resize(ncomp); auxChiD.resize(ncomp); auxChiDD.resize(ncomp);
    auxChiDDD.resize(ncomp); auxChixj.resize(ncomp*ncomp); auxChiT.resize(ncomp); auxChiTT.resize(ncomp);
    Chi.resize(ncomp);ChiD.resize(ncomp);ChiDD.resize(ncomp);ChiDDD.resize(ncomp);Chixj.resize(ncomp*ncomp);ChiT.resize(ncomp);ChiTT.resize(ncomp);
    Sigmai.resize(ncomp);SigmaiD.resize(ncomp);SigmaiDD.resize(ncomp);SigmaiDDD.resize(ncomp);Sigmaixj.resize(ncomp*ncomp);SigmaiT.resize(ncomp);SigmaiTT.resize(ncomp);
    dfxj.resize(ncomp);

    // test variables
    //Results.testVec.resize(1);
    //Results.testVecDeriv.resize(ncomp);  

    //Results.testVec.resize(Results.ln_fugacity_coefficients.size());
    //Results.testVecDeriv.resize(Results.D_ln_fugacity_coefficients_Dxj.size());  
}

auto calculate_XA_newton(int ncomp, Vec<double> &x,double num_den,Vec<int> &indx) -> void
{
  // Creating and Calculating XA matrix by Newton's method
  auto count = 0;
  auto max_iter_XA = 150; // max nº of iterations for calculating XA, fraction of nonbonded sites 
  auto order = s*ncomp;
  std::fill(XA.begin(),XA.end(),0.5);
  int i,j,k,l,p,q;
  static double sum1,sum2,aux,norm0,norm,tol = tol_new_bissec*tol_new_bissec;

  // lambda function that represents successive substitution iterations
  auto suc_subs_iter = [&](int nssIter) -> void
  { 
    for(p = 0; p < nssIter; p++) 
    { 
      for(i = 0; i < order; i++) XA_old[i] = XA[i];

      for (i = 0; i < ncomp; i++) {
        for (j = 0; j < s; j++) {
          sum1 = 0.;
          for (k = 0; k < ncomp; k++){
            sum2 = 0.;
            for (l = 0; l < s; l++){
              if (j==l) continue;
              sum2 += S(l,k)*XA_old(l,k)*delta(l,k,j,i);
            }
            sum1 += x[k]*sum2;
          }
          XA(j,i) = 1./(1.+num_den*sum1);
        }
      }
    } 
  }; 

  // Initial Successive Substitution iterations
  suc_subs_iter(2);

  // Newton-Raphson Iterations
  do
  { 
    for(i = 0; i < order; i++) XA_old[i] = XA[i];

    // Creating F(X), the objetive function, and Fprime(X), the Jacobian Matrix  
    p = -1;
    q = -1;    
    for (i = 0; i < ncomp; i++) 
    {
      for (j = 0; j < s; j++) 
      {
        ++p;
        sum1 = 0.;
        for (k = 0; k < ncomp; k++)
        { 
          sum2 = 0.;
          for (l = 0; l < s; l++)
          { 
            ++q;
            // Keep Newton consistent with the fixed-point equations by excluding same-site couplings.
            if (j==l)
            {
              Fprime(p,q) = (i==k) ? 1./XA_old(j,i) : 0.;
              continue;
            }

            sum2 += S(l,k)*XA_old(l,k)*delta(l,k,j,i);
            Fprime(p,q) = XA_old(j,i)*num_den*x[k]*S(l,k)*delta(l,k,j,i);       
          }
          sum1 += x[k]*sum2;
        }
        F[p] = 1.-XA_old(j,i)*(1.+num_den*sum1);
        q = -1;
      }
    }     

    // LU decomposition and Back Substitution to solve the linear system:
    // Fprime * deltaXA = -F
    ludcmp(Fprime,order,indx,aux);
    lubksb(Fprime,order,indx,F);

    // Updating X
    p = -1;
    norm = 0.;
    //auto negXA = false;
    for (i = 0; i < ncomp; i++) 
    {
      for (j = 0; j < s; j++)  
      { 
        XA(j,i) = XA_old(j,i) + F[++p];
        //if (XA(j,i) < 0.) negXA = true;
        norm += F[p]*F[p];
      }
    }  

    // Successive Substitution iterations if Newton does not converge 
    // count > 0 in order to not compare initial Succe. Subs. to Newton
    //if ((norm > norm0 || negXA) && (count > 0)) suc_subs_iter(5);
    if ((norm > norm0) && (count > 0)) suc_subs_iter(3);

    norm0 = norm;
    count++;

  } while ((count < max_iter_XA) && (norm > tol));


  if (count == max_iter_XA) 
    std::cout << "XA calculation did not converge, nIter = " << count << std::endl;    

}  

auto calculate_XA_suc_subs(int ncomp, Vec<double> &x,double num_den) -> void
{
  // Creating and Calculating XA matrix by successive substitution
  auto count = 0;
  auto max_iter_XA = 10000; // max nº of iterations for calculation XA, fraction of nonbonded sites 
  auto order = s*ncomp;
  std::fill(XA.begin(),XA.end(),0.5);
  std::fill(dif.begin(),dif.end(),1.);
  int idx,i,j,k,l;
  while ((count < max_iter_XA) && (*std::max_element(dif.begin(),dif.end()) > tol_new_bissec)) 
  { 
    count++;
    for(i = 0; i < order; i++) XA_old[i] = XA[i];
    idx = -1;
    for (i = 0; i < ncomp; i++) {
      for (j = 0; j < s; j++) {
        auto sum1 = 0.;
        for (k = 0; k < ncomp; k++){
          auto sum2 = 0.;
          for (l = 0; l < s; l++){
            if (j==l) continue;
            sum2 += S(l,k)*XA_old(l,k)*delta(l,k,j,i);
          }
          sum1 += x[k]*sum2;
        }
        XA(j,i) = 1./(1.+num_den*sum1);
        dif[++idx] = abs((XA(j,i)-XA_old(j,i))/XA(j,i));
      }
    }
  }

  if (count == max_iter_XA) 
    std::cout << "XA calculation did not converge" << std::endl;    
}  

auto test_derivatives(int i,int order,Vec<double> &P,Vec<double> &ZD, Vec<double> &ZDD, Vec<double> &ZDDD, 
  Vec<double> &ZT, Vec<double> &ZTT, Vec<double> &PD, Vec<double> &PDD, Vec<double> &PDDD, 
  Vec<double> &PT, Vec<double> &PTT,Vec<double> &AresT, Vec<double> &AresTT, 
  Vec<double> &X_AD,Vec<double> &X_ADD,Vec<double> &X_ADDD,Vec<double> &X_AT,Vec<double> &X_ATT,
  Vec<double> &DlnFugCoeffDrho, Vec<double> &DlnFugCoeffDT, double T,
  double rho, Vec<double> &x, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  // Uses five-point method for the derivatives (five-point stencil in 
  // one dimension) (O⁴)
  
  auto ncomp = parameters.m.size();
  static pcsaftProp props; 
  
  pcsaft_T_rho(props,T,rho,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  P[i] = props.P;
  static double h_P = 0.003;//P[i]*dbl_epsilon;
  static double h_T = 0.003;//T*dbl_epsilon;

  // indices 
  int j;

  // Analytic derivatives
  PD[3*i] = props.PD; // Pressure wrt density
  PDD[3*i] = props.PDD; // Pressure wrt density wrt density
  PDDD[3*i] = props.PDDD; // Pressure wrt density wrt density wrt density  
  ZD[3*i] = props.ZD; // Z wrt density
  ZDD[3*i] = props.ZDD; // Z wrt density wrt density
  ZDDD[3*i] = props.ZDDD; // Z wrt density wrt density wrt density   
  PT[3*i] = props.PT;  // Pressure wrt temperature
  PTT[3*i] = props.PTT; // Pressure wrt temperature wrt temperature
  ZT[3*i] = props.ZT;  // Pressure wrt temperature
  ZTT[3*i] = props.ZTT; // Pressure wrt temperature wrt temperature
  AresT[3*i] = props.AresT;  // Ares wrt temperature
  AresTT[3*i] = props.AresTT; // Ares wrt temperature wrt temperature
  for (j = 0; j < ncomp; j++) 
  {
    DlnFugCoeffDrho[j+3*i*ncomp] = props.D_ln_fugacity_coefficients_Drho[j]; // lnFugCoeff wrt density
    DlnFugCoeffDT[j+3*i*ncomp] = props.D_ln_fugacity_coefficients_DT[j]; // lnFugCoeff wrt temperature
  }  
  for (j = 0; j < order; j++) 
  {
    X_AD[j+3*i*order] = XAD[j]*n_av/1.e30; // XA wrt density
    X_ADD[j+3*i*order] = XADD[j]*n_av/1.e30; // XAD wrt density
    X_ADDD[j+3*i*order] = XADDD[j]*n_av/1.e30; // XAD wrt density
    X_AT[j+3*i*order] = XAT[j]; // XA wrt temperature
    X_ATT[j+3*i*order] = XATT[j]; // XAT wrt temperature
  }

  // Numeric Derivatives wrt density
  pcsaft_T_rho(props,T,rho+2.*h_P,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  PD[3*i+1] = - props.P;
  PDD[3*i+1] = - props.PD;
  PDDD[3*i+1] = - props.PDD;  
  ZD[3*i+1] = - props.Z;
  ZDD[3*i+1] = - props.ZD; 
  ZDDD[3*i+1] = - props.ZDD; 
  for (j = 0; j < ncomp; j++)
  {
    DlnFugCoeffDrho[j+(3*i+1)*ncomp] = -props.ln_fugacity_coefficients[j];
  }     
  for (j = 0; j < order; j++)
  {
    X_AD[j+(3*i+1)*order] = -XA[j];
    X_ADD[j+(3*i+1)*order] = -XAD[j];
    X_ADDD[j+(3*i+1)*order] = -XADD[j];
  }
  pcsaft_T_rho(props,T,rho+h_P,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components); 
  PD[3*i+1] += 8.*props.P;
  PDD[3*i+1] += 8.*props.PD;
  PDDD[3*i+1] += 8.*props.PDD;  
  ZD[3*i+1] += 8.*props.Z;
  ZDD[3*i+1] += 8.*props.ZD; 
  ZDDD[3*i+1] += 8.*props.ZDD;  
  for (j = 0; j < ncomp; j++) 
  { 
    DlnFugCoeffDrho[j+(3*i+1)*ncomp] += 8.*props.ln_fugacity_coefficients[j];
  }   
  for (j = 0; j < order; j++) 
  {
    X_AD[j+(3*i+1)*order] += 8.*XA[j];
    X_ADD[j+(3*i+1)*order] += 8.*XAD[j];
    X_ADDD[j+(3*i+1)*order] += 8.*XADD[j];  
  }
  pcsaft_T_rho(props,T,rho-h_P,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components); 
  PD[3*i+1] -= 8.*props.P;
  PDD[3*i+1] -= 8.*props.PD;
  PDDD[3*i+1] -= 8.*props.PDD;  
  ZD[3*i+1] -= 8.*props.Z;
  ZDD[3*i+1] -= 8.*props.ZD;
  ZDDD[3*i+1] -= 8.*props.ZDD;  
  for (j = 0; j < ncomp; j++)
  {
    DlnFugCoeffDrho[j+(3*i+1)*ncomp] -= 8.*props.ln_fugacity_coefficients[j]; 
  }   
  for (j = 0; j < order; j++)
  {
    X_AD[j+(3*i+1)*order] -= 8.*XA[j];
    X_ADD[j+(3*i+1)*order] -= 8.*XAD[j];
    X_ADDD[j+(3*i+1)*order] -= 8.*XADD[j]; 
  }
  pcsaft_T_rho(props,T,rho-2.*h_P,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components); 
  PD[3*i+1] = (PD[3*i+1] + props.P)/12./h_P;
  PDD[3*i+1] = (PDD[3*i+1] + props.PD)/12./h_P;
  PDDD[3*i+1] = (PDDD[3*i+1] + props.PDD)/12./h_P;  
  ZD[3*i+1] = (ZD[3*i+1] + props.Z)/12./h_P;
  ZDD[3*i+1] = (ZDD[3*i+1] + props.ZD)/12./h_P; 
  ZDDD[3*i+1] = (ZDDD[3*i+1] + props.ZDD)/12./h_P;   
  for (j = 0; j < ncomp; j++) 
  {  
    DlnFugCoeffDrho[j+(3*i+1)*ncomp] = (DlnFugCoeffDrho[j+(3*i+1)*ncomp] + props.ln_fugacity_coefficients[j])/12./h_P;
    if (abs(DlnFugCoeffDrho[j+3*i*ncomp]) < 1.e-25) {DlnFugCoeffDrho[j+(3*i+2)*ncomp] = 0.; continue; }
    DlnFugCoeffDrho[j+(3*i+2)*ncomp] = abs((DlnFugCoeffDrho[j+3*i*ncomp] - DlnFugCoeffDrho[j+(3*i+1)*ncomp])/DlnFugCoeffDrho[j+3*i*ncomp]);   
  }  
  for (j = 0; j < order; j++) 
  {
    X_AD[j+(3*i+1)*order] = (X_AD[j+(3*i+1)*order] + XA[j])/12./h_P;
    if (abs(X_AD[j+3*i*order]) < 1.e-25) {X_AD[j+(3*i+2)*order] = 0.; continue; }
    X_AD[j+(3*i+2)*order] = abs((X_AD[j+3*i*order] - X_AD[j+(3*i+1)*order])/X_AD[j+3*i*order]);
  }
  for (j = 0; j < order; j++) 
  {  
    X_ADD[j+(3*i+1)*order] = (X_ADD[j+(3*i+1)*order] + XAD[j])/12./h_P;
    if (abs(X_ADD[j+3*i*order]) < 1.e-25) {X_ADD[j+(3*i+2)*order] = 0.; continue; }
    X_ADD[j+(3*i+2)*order] = abs((X_ADD[j+3*i*order] - X_ADD[j+(3*i+1)*order])/X_ADD[j+3*i*order]);
  }
  for (j = 0; j < order; j++) 
  {  
    X_ADDD[j+(3*i+1)*order] = (X_ADDD[j+(3*i+1)*order] + XADD[j])/12./h_P;
    if (abs(X_ADDD[j+3*i*order]) < 1.e-25) {X_ADDD[j+(3*i+2)*order] = 0.; continue; }
    X_ADDD[j+(3*i+2)*order] = abs((X_ADDD[j+3*i*order] - X_ADDD[j+(3*i+1)*order])/X_ADDD[j+3*i*order]);  
  }
  PD[3*i+2] = abs((PD[3*i+1] - PD[3*i]) / PD[3*i]); 
  PDD[3*i+2] = abs((PDD[3*i+1] - PDD[3*i]) / PDD[3*i]);
  PDDD[3*i+2] = abs((PDDD[3*i+1] - PDDD[3*i]) / PDDD[3*i]);   
  ZD[3*i+2] = abs((ZD[3*i+1] - ZD[3*i]) / ZD[3*i]);
  ZDD[3*i+2] = abs((ZDD[3*i+1] - ZDD[3*i]) / ZDD[3*i]);
  ZDDD[3*i+2] = abs((ZDDD[3*i+1] - ZDDD[3*i]) / ZDDD[3*i]);     

  // Numeric Derivatives wrt temperature
  pcsaft_T_rho(props,T+2.*h_T,rho,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  PT[3*i+1] = - props.P;
  PTT[3*i+1] = - props.PT;
  AresT[3*i+1] = - props.Ares;
  AresTT[3*i+1] = - props.AresT; 
  ZT[3*i+1] = - props.Z;
  ZTT[3*i+1] = - props.ZT;  
  for (j = 0; j < ncomp; j++)
  {
    DlnFugCoeffDT[j+(3*i+1)*ncomp] = -props.ln_fugacity_coefficients[j];
  }      
  for (j = 0; j < order; j++)
  {
    X_AT[j+(3*i+1)*order] = -XA[j];
    X_ATT[j+(3*i+1)*order] = -XAT[j];
  }   
  pcsaft_T_rho(props,T+h_T,rho,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components); 
  PT[3*i+1] += 8.*props.P;
  PTT[3*i+1] += 8.*props.PT;
  AresT[3*i+1] += 8.*props.Ares;
  AresTT[3*i+1] += 8.*props.AresT; 
  ZT[3*i+1] += 8.*props.Z;
  ZTT[3*i+1] += 8.*props.ZT; 
  for (j = 0; j < ncomp; j++)
  {
    DlnFugCoeffDT[j+(3*i+1)*ncomp] += 8.*props.ln_fugacity_coefficients[j];
  }       
  for (j = 0; j < order; j++)
  {
    X_AT[j+(3*i+1)*order] += 8.*XA[j];
    X_ATT[j+(3*i+1)*order] += 8.*XAT[j];
  }  
  pcsaft_T_rho(props,T-h_T,rho,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components); 
  PT[3*i+1] -= 8.*props.P;
  PTT[3*i+1] -= 8.*props.PT;
  AresT[3*i+1] -= 8.*props.Ares;
  AresTT[3*i+1] -= 8.*props.AresT; 
  ZT[3*i+1] -= 8.*props.Z;
  ZTT[3*i+1] -= 8.*props.ZT; 
  for (j = 0; j < ncomp; j++)
  {
    DlnFugCoeffDT[j+(3*i+1)*ncomp] -= 8.*props.ln_fugacity_coefficients[j];
  }        
  for (j = 0; j < order; j++)
  {
    X_AT[j+(3*i+1)*order] -= 8.*XA[j];
    X_ATT[j+(3*i+1)*order] -= 8.*XAT[j];
  }   
  pcsaft_T_rho(props,T-2.*h_T,rho,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components); 
  PT[3*i+1] = (PT[3*i+1] + props.P)/12./h_T;
  PTT[3*i+1] = (PTT[3*i+1] + props.PT)/12./h_T;
  AresT[3*i+1] = (AresT[3*i+1] + props.Ares)/12./h_T;
  AresTT[3*i+1] = (AresTT[3*i+1] + props.AresT)/12./h_T;
  ZT[3*i+1] = (ZT[3*i+1] + props.Z)/12./h_T;
  ZTT[3*i+1] = (ZTT[3*i+1] + props.ZT)/12./h_T;
  for (j = 0; j < ncomp; j++) 
  {  
    DlnFugCoeffDT[j+(3*i+1)*ncomp] = (DlnFugCoeffDT[j+(3*i+1)*ncomp] + props.ln_fugacity_coefficients[j])/12./h_T;
    if (abs(DlnFugCoeffDT[j+3*i*ncomp]) < 1.e-25) {DlnFugCoeffDT[j+(3*i+2)*ncomp] = 0.; continue; }
    DlnFugCoeffDT[j+(3*i+2)*ncomp] = abs((DlnFugCoeffDT[j+3*i*ncomp] - DlnFugCoeffDT[j+(3*i+1)*ncomp])/DlnFugCoeffDT[j+3*i*ncomp]);   
  }    
  for (j = 0; j < order; j++) 
  {
    X_AT[j+(3*i+1)*order] = (X_AT[j+(3*i+1)*order] + XA[j])/12./h_T;
    if (abs(X_AT[j+3*i*order]) < 1.e-25) {X_AT[j+(3*i+2)*order] = 0.; continue; }
    X_AT[j+(3*i+2)*order] = abs((X_AT[j+3*i*order] - X_AT[j+(3*i+1)*order])/X_AT[j+3*i*order]);

    X_ATT[j+(3*i+1)*order] = (X_ATT[j+(3*i+1)*order] + XAT[j])/12./h_T;
    if (abs(X_ATT[j+3*i*order]) < 1.e-25) {X_ATT[j+(3*i+2)*order] = 0.; continue; }
    X_ATT[j+(3*i+2)*order] = abs((X_ATT[j+3*i*order] - X_ATT[j+(3*i+1)*order])/X_ATT[j+3*i*order]);
  }  
  PT[3*i+2] = abs((PT[3*i+1] - PT[3*i]) / PT[3*i]);
  PTT[3*i+2] = abs((PTT[3*i+1] - PTT[3*i]) / PTT[3*i]);
  AresT[3*i+2] = abs((AresT[3*i+1] - AresT[3*i]) / AresT[3*i]);
  AresTT[3*i+2] = abs((AresTT[3*i+1] - AresTT[3*i]) / AresTT[3*i]);
  ZT[3*i+2] = abs((ZT[3*i+1] - ZT[3*i]) / ZT[3*i]);
  ZTT[3*i+2] = abs((ZTT[3*i+1] - ZTT[3*i]) / ZTT[3*i]);
}

auto b_PCSAFT(double &b, Vec<double> &z, param &parameters, int ncomp) -> void
{
  b = 0.;
  for (auto i = 0; i < ncomp; i++) b += z[i]*parameters.m[i]*
    parameters.sigma[i]*parameters.sigma[i]*parameters.sigma[i]; 
  b *= pi/6.*n_av*1.e-30; // in m³/mol
}
