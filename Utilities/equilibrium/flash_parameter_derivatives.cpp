#include "flash_parameter_derivatives.hpp"

#include "../../PCSAFT/fugacity_parameter_derivatives.hpp"
#include "../../PCSAFT/pressure_parameter_derivatives.hpp"

namespace
{
// Keep the flash beta safely inside the physically admissible interval during Newton updates.
constexpr double flash_beta_min = 0.0;
constexpr double flash_beta_max = 1.0;

// Store phase-specific TP derivatives needed by the flash implicit chain.
struct PhaseTPDerivatives
{
  bool valid = false;
  String status;
  double rho = std::numeric_limits<double>::quiet_NaN();
  double PD = std::numeric_limits<double>::quiet_NaN();
  Vec<double> Pxj;
  Vec<double> dlnphi_dx;
  Vec<double> dlnphi_dm;
  Vec<double> dlnphi_dsigma;
  Vec<double> dlnphi_depsilon;
  Vec<double> dlnphi_dkij;
  Vec<double> dP_dm;
  Vec<double> dP_dsigma;
  Vec<double> dP_depsilon;
  Vec<double> dP_dkij;
};

// Clamp beta so denominators remain positive and finite.
inline auto clamp_flash_beta(double beta) noexcept -> double
{
  if (!std::isfinite(beta))
    return 0.5;
  return std::clamp(beta, flash_beta_min, flash_beta_max);
}

// Build x and y from lnK and beta following the frozen flash TP formulation.
auto build_flash_xy_from_state(const Vec<double> &lnK, const Vec<double> &z,
  double beta, Vec<double> &out_x, Vec<double> &out_y,
  Vec<double> &out_K, Vec<double> &out_den) -> bool
{
  const auto ncomp = z.size();
  out_x.assign(ncomp, 0.0);
  out_y.assign(ncomp, 0.0);
  out_K.assign(ncomp, 0.0);
  out_den.assign(ncomp, 0.0);

  for (std::size_t i = 0; i < ncomp; ++i)
  {
    if (!(z[i] > 0.0) || !std::isfinite(z[i]))
      return false;
    const auto K_i = std::exp(lnK[i]);
    const auto den_i = 1.0 + beta * (K_i - 1.0);
    if (!(K_i > 0.0) || !std::isfinite(K_i) || !(den_i > 0.0) || !std::isfinite(den_i))
      return false;

    out_K[i] = K_i;
    out_den[i] = den_i;
    out_x[i] = z[i] / den_i;
    out_y[i] = K_i * out_x[i];
  }
  return true;
}

// Normalize one phase composition vector and its derivative columns preserving sum(dxi)=0.
auto normalize_composition_and_derivatives(Vec<double> &io_x,
  Vec<double> &io_dx_dtheta, std::size_t ncomp, std::size_t ntheta) -> void
{
  const auto sum_x = std::accumulate(io_x.begin(), io_x.end(), 0.0);
  if (!(sum_x > 0.0) || !std::isfinite(sum_x))
    return;

  const auto inv_sum_x = 1.0 / sum_x;
  Vec<double> x_raw = io_x;
  for (std::size_t i = 0; i < ncomp; ++i)
    io_x[i] *= inv_sum_x;

  for (std::size_t col = 0; col < ntheta; ++col)
  {
    double dsum = 0.0;
    for (std::size_t i = 0; i < ncomp; ++i)
      dsum += io_dx_dtheta[i * ntheta + col];

    for (std::size_t i = 0; i < ncomp; ++i)
    {
      const auto raw = io_dx_dtheta[i * ntheta + col];
      io_dx_dtheta[i * ntheta + col] =
        (raw * sum_x - x_raw[i] * dsum) * inv_sum_x * inv_sum_x;
    }
  }
}

// Solve one TP phase snapshot with analytical parameter derivatives at fixed composition.
auto build_phase_tp_derivatives(PhaseTPDerivatives &out_phase, int phase_flag,
  double T, double P, const Vec<double> &composition, const param &parameters,
  bool compute_parameter_derivatives,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> bool
{
  out_phase = PhaseTPDerivatives{};
  const auto ncomp = composition.size();
  auto composition_local = composition;
  auto parameters_local = parameters;

  // Resolve phase density root at fixed (T,P,w).
  result_T_P propsTP;
  pcsaft_T_P(propsTP, T, P, composition_local, parameters_local, sigma_function_of_T,
    SigmaComponents, kij_function_of_T, components);
  if (propsTP.rho.empty())
  {
    out_phase.status = "density_roots_empty";
    return false;
  }

  const auto rho_it = (phase_flag == 0) ?
    std::max_element(propsTP.rho.begin(), propsTP.rho.end()) :
    std::min_element(propsTP.rho.begin(), propsTP.rho.end());
  const auto rho = *rho_it;
  if (!(rho > 0.0) || !std::isfinite(rho))
  {
    out_phase.status = "density_root_invalid";
    return false;
  }

  // Evaluate TP-composition derivatives from PC-SAFT at the selected root.
  pcsaftProp propsTrho;
  pcsaft_T_rho(propsTrho, T, rho, composition_local, parameters_local,
    sigma_function_of_T, SigmaComponents, kij_function_of_T, components);
  if (!std::isfinite(propsTrho.PD) || (std::abs(propsTrho.PD) <= 1.0e-20))
  {
    out_phase.status = "invalid_PD";
    return false;
  }

  PressureParameterDerivativesResult pressure_result;
  FugacityParameterDerivativesResult fugacity_result;
  if (!evaluate_pressure_parameter_derivatives_analytic(pressure_result, T, rho,
        composition_local, parameters_local) || !pressure_result.valid)
  {
    out_phase.status = "pressure_derivatives_unavailable";
    return false;
  }
  if (!evaluate_fugacity_parameter_derivatives_analytic(fugacity_result, T, rho,
        composition_local, parameters_local) || !fugacity_result.valid)
  {
    out_phase.status = "fugacity_derivatives_unavailable";
    return false;
  }

  out_phase.Pxj = propsTrho.Pxj;
  out_phase.dlnphi_dx.assign(ncomp * ncomp, 0.0);
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    for (std::size_t j = 0; j < ncomp; ++j)
    {
      const auto drho_dxj_tp = -propsTrho.Pxj[j] / propsTrho.PD;
      out_phase.dlnphi_dx[i * ncomp + j] =
        propsTrho.D_ln_fugacity_coefficients_Dxj[i * ncomp + j] +
        propsTrho.D_ln_fugacity_coefficients_Drho[i] * drho_dxj_tp;
    }
  }

  if (!compute_parameter_derivatives)
  {
    out_phase.valid = true;
    out_phase.status = "ok";
    out_phase.rho = rho;
    out_phase.PD = propsTrho.PD;
    return true;
  }

  out_phase.dlnphi_dm.assign(ncomp * ncomp, 0.0);
  out_phase.dlnphi_dsigma.assign(ncomp * ncomp, 0.0);
  out_phase.dlnphi_depsilon.assign(ncomp * ncomp, 0.0);
  out_phase.dlnphi_dkij.assign(ncomp * ncomp * ncomp, 0.0);
  out_phase.dP_dm = pressure_result.dP_dm;
  out_phase.dP_dsigma = pressure_result.dP_dsigma;
  out_phase.dP_depsilon = pressure_result.dP_depsilon;
  out_phase.dP_dkij = pressure_result.dP_dkij;

  // Promote lnphi derivatives from fixed-rho to fixed-(T,P,w).
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    for (std::size_t j = 0; j < ncomp; ++j)
    {
      const auto drho_dm = -pressure_result.dP_dm[j] / propsTrho.PD;
      const auto drho_dsigma = -pressure_result.dP_dsigma[j] / propsTrho.PD;
      const auto drho_depsilon = -pressure_result.dP_depsilon[j] / propsTrho.PD;
      out_phase.dlnphi_dm[i * ncomp + j] = fugacity_result.dlnphi_dm[i * ncomp + j] +
        propsTrho.D_ln_fugacity_coefficients_Drho[i] * drho_dm;
      out_phase.dlnphi_dsigma[i * ncomp + j] = fugacity_result.dlnphi_dsigma[i * ncomp + j] +
        propsTrho.D_ln_fugacity_coefficients_Drho[i] * drho_dsigma;
      out_phase.dlnphi_depsilon[i * ncomp + j] = fugacity_result.dlnphi_depsilon[i * ncomp + j] +
        propsTrho.D_ln_fugacity_coefficients_Drho[i] * drho_depsilon;
    }
    // Carry fixed-pressure density sensitivity into each explicit kij-pair derivative.
    for (std::size_t flat = 0; flat < ncomp * ncomp; ++flat)
    {
      const auto drho_dkij = -pressure_result.dP_dkij[flat] / propsTrho.PD;
      out_phase.dlnphi_dkij[i * (ncomp * ncomp) + flat] =
        fugacity_result.dlnphi_dkij[i * (ncomp * ncomp) + flat] +
        propsTrho.D_ln_fugacity_coefficients_Drho[i] * drho_dkij;
    }
  }

  out_phase.valid = true;
  out_phase.status = "ok";
  out_phase.rho = rho;
  out_phase.PD = propsTrho.PD;
  return true;
}

// Solve a dense linear system A*x=b using the existing LU kernels.
auto solve_linear_system_lu(const Vec<double> &A, const Vec<double> &b, int order,
  Vec<double> &out_x) -> bool
{
  if ((order <= 0) || (A.size() != static_cast<std::size_t>(order * order)) ||
      (b.size() != static_cast<std::size_t>(order)))
    return false;

  out_x = b;
  auto A_lu = A;
  Vec<int> idx_lu(static_cast<std::size_t>(order), 0);
  double aux = 0.0;
  ludcmp(A_lu, order, idx_lu, aux);
  lubksb(A_lu, order, idx_lu, out_x);
  return true;
}
}

auto evaluate_flash_tp_parameter_derivatives_analytic(
  FlashTPParameterDerivativesResult &out_result, double T, double P,
  const Vec<double> &z, const Vec<double> &y_vap_guess, double beta_guess,
  const param &parameters, const FlashOpts &flash_opts, bool compute_derivatives,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> bool
{
  out_result = FlashTPParameterDerivativesResult{};

  if (!(T > 0.0) || !std::isfinite(T) || !(P > 0.0) || !std::isfinite(P) || z.empty())
  {
    out_result.status = "invalid_input";
    return false;
  }

  const auto ncomp = static_cast<int>(z.size());
  const auto nvar = ncomp + 1; // lnK_1..lnK_n, beta

  // Build initial lnK and beta guesses.
  Vec<double> lnK(static_cast<std::size_t>(ncomp), 0.0);
  for (int i = 0; i < ncomp; ++i)
  {
    const auto z_i = z[static_cast<std::size_t>(i)];
    const auto y_i = (y_vap_guess.size() == static_cast<std::size_t>(ncomp)) ?
      y_vap_guess[static_cast<std::size_t>(i)] : z_i;
    if (!(z_i > 0.0) || !(y_i > 0.0) || !std::isfinite(z_i) || !std::isfinite(y_i))
    {
      out_result.status = "invalid_composition_guess";
      return false;
    }
    lnK[static_cast<std::size_t>(i)] = std::log(y_i / z_i);
  }
  auto beta = clamp_flash_beta(beta_guess);
  auto parameters_local = parameters;

  // Reuse the legacy flash solve once to seed lnK/beta near the production root.
  {
    auto legacy_x = z;
    auto legacy_y = (y_vap_guess.size() == static_cast<std::size_t>(ncomp)) ?
      y_vap_guess : z;
    auto legacy_z = z;
    auto legacy_lnK = lnK;
    auto legacy_beta = beta;
    int legacy_iter = 0;
    auto legacy_opts = flash_opts;
    flashAtConst_T_and_P_finding_beta(legacy_lnK, T, P, legacy_x, legacy_y, legacy_z,
      legacy_beta, parameters_local, legacy_opts, legacy_iter, sigma_function_of_T,
      SigmaComponents, kij_function_of_T, components);
    if (std::isfinite(legacy_beta))
    {
      lnK = legacy_lnK;
      beta = clamp_flash_beta(legacy_beta);
    }
  }

  Vec<double> F(static_cast<std::size_t>(nvar), 0.0);
  Vec<double> J(static_cast<std::size_t>(nvar * nvar), 0.0);
  Vec<double> rhs(static_cast<std::size_t>(nvar), 0.0);
  Vec<double> newton_step(static_cast<std::size_t>(nvar), 0.0);

  const auto base_iter = std::max(3, flash_opts.MaxNewtonIter);
  const auto max_iter = std::max(8, base_iter);
  const auto tol = std::max(1.0e-12, flash_opts.NewtonTol);

  Vec<double> x_raw, y_raw, K, den;
  PhaseTPDerivatives liquid_phase;
  PhaseTPDerivatives vapor_phase;

  // Newton solve for the frozen implicit flash TP system in X=[lnK,beta].
  bool converged = false;
  for (int iter = 0; iter < max_iter; ++iter)
  {
    if (!build_flash_xy_from_state(lnK, z, beta, x_raw, y_raw, K, den))
    {
      out_result.status = "invalid_state_during_newton";
      return false;
    }

    if (!build_phase_tp_derivatives(liquid_phase, 0, T, P, x_raw, parameters_local,
          false,
          sigma_function_of_T, SigmaComponents, kij_function_of_T, components))
    {
      out_result.status = "liquid_phase_" + liquid_phase.status;
      return false;
    }
    if (!build_phase_tp_derivatives(vapor_phase, 1, T, P, y_raw, parameters_local,
          false,
          sigma_function_of_T, SigmaComponents, kij_function_of_T, components))
    {
      out_result.status = "vapor_phase_" + vapor_phase.status;
      return false;
    }

    // Assemble residual and Jacobian.
    std::fill(F.begin(), F.end(), 0.0);
    std::fill(J.begin(), J.end(), 0.0);

    for (int i = 0; i < ncomp; ++i)
      F[static_cast<std::size_t>(i)] = lnK[static_cast<std::size_t>(i)];

    // Recompute lnphi with production API to keep residual value aligned to legacy formula.
    Vec<double> lnphi_liq(static_cast<std::size_t>(ncomp), 0.0), dlnFugDP(static_cast<std::size_t>(ncomp), 0.0),
      dlnFugDT(static_cast<std::size_t>(ncomp), 0.0), dlnFugDx_dummy(static_cast<std::size_t>(ncomp * ncomp), 0.0);
    bool converge_density = true;
    getlnFugAndDerivfromTP(0, lnphi_liq, dlnFugDP, dlnFugDT, dlnFugDx_dummy, T, P,
      x_raw, parameters_local, true, false, converge_density, sigma_function_of_T,
      SigmaComponents, kij_function_of_T, components);
    if (!converge_density)
    {
      out_result.status = "liquid_lnphi_failure";
      return false;
    }
    Vec<double> lnphi_vap(static_cast<std::size_t>(ncomp), 0.0);
    getlnFugAndDerivfromTP(1, lnphi_vap, dlnFugDP, dlnFugDT, dlnFugDx_dummy, T, P,
      y_raw, parameters_local, true, false, converge_density, sigma_function_of_T,
      SigmaComponents, kij_function_of_T, components);
    if (!converge_density)
    {
      out_result.status = "vapor_lnphi_failure";
      return false;
    }

    for (int i = 0; i < ncomp; ++i)
      F[static_cast<std::size_t>(i)] += lnphi_vap[static_cast<std::size_t>(i)] -
        lnphi_liq[static_cast<std::size_t>(i)];

    double rr = 0.0;
    for (int i = 0; i < ncomp; ++i)
      rr += z[static_cast<std::size_t>(i)] * (K[static_cast<std::size_t>(i)] - 1.0) /
        den[static_cast<std::size_t>(i)];
    F[static_cast<std::size_t>(ncomp)] = rr;

    for (int i = 0; i < ncomp; ++i)
    {
      for (int j = 0; j < ncomp; ++j)
      {
        const auto K_j = K[static_cast<std::size_t>(j)];
        const auto den_j = den[static_cast<std::size_t>(j)];
        const auto z_j = z[static_cast<std::size_t>(j)];
        const auto x_j = x_raw[static_cast<std::size_t>(j)];
        const auto y_j = y_raw[static_cast<std::size_t>(j)];
        const auto dx_dlnK_j = -beta * z_j * K_j / (den_j * den_j);
        const auto dy_dlnK_j = K_j * (x_j + dx_dlnK_j);
        const auto delta_ij = (i == j) ? 1.0 : 0.0;

        J[static_cast<std::size_t>(j + nvar * i)] = delta_ij +
          vapor_phase.dlnphi_dx[static_cast<std::size_t>(j + ncomp * i)] * dy_dlnK_j -
          liquid_phase.dlnphi_dx[static_cast<std::size_t>(j + ncomp * i)] * dx_dlnK_j;
      }

      double dFi_dbeta = 0.0;
      for (int m = 0; m < ncomp; ++m)
      {
        const auto K_m = K[static_cast<std::size_t>(m)];
        const auto den_m = den[static_cast<std::size_t>(m)];
        const auto z_m = z[static_cast<std::size_t>(m)];
        const auto dx_dbeta_m = -z_m * (K_m - 1.0) / (den_m * den_m);
        const auto dy_dbeta_m = K_m * dx_dbeta_m;
        dFi_dbeta += vapor_phase.dlnphi_dx[static_cast<std::size_t>(m + ncomp * i)] * dy_dbeta_m -
          liquid_phase.dlnphi_dx[static_cast<std::size_t>(m + ncomp * i)] * dx_dbeta_m;
      }
      J[static_cast<std::size_t>(ncomp + nvar * i)] = dFi_dbeta;
    }

    for (int j = 0; j < ncomp; ++j)
    {
      const auto K_j = K[static_cast<std::size_t>(j)];
      const auto den_j = den[static_cast<std::size_t>(j)];
      const auto z_j = z[static_cast<std::size_t>(j)];
      J[static_cast<std::size_t>(j + nvar * ncomp)] =
        z_j * K_j / den_j - z_j * beta * (K_j - 1.0) * K_j / (den_j * den_j);
    }

    double dRR_dbeta = 0.0;
    for (int i = 0; i < ncomp; ++i)
    {
      const auto K_i = K[static_cast<std::size_t>(i)];
      const auto den_i = den[static_cast<std::size_t>(i)];
      const auto z_i = z[static_cast<std::size_t>(i)];
      dRR_dbeta -= z_i * (K_i - 1.0) * (K_i - 1.0) / (den_i * den_i);
    }
    J[static_cast<std::size_t>(ncomp + nvar * ncomp)] = dRR_dbeta;

    if (!solve_linear_system_lu(J, F, nvar, newton_step))
    {
      out_result.status = "newton_linear_solve_failed";
      return false;
    }

    double max_step = 0.0;
    double max_res = 0.0;
    for (int i = 0; i < ncomp; ++i)
    {
      lnK[static_cast<std::size_t>(i)] -= newton_step[static_cast<std::size_t>(i)];
      max_step = std::max(max_step, std::abs(newton_step[static_cast<std::size_t>(i)]));
      max_res = std::max(max_res, std::abs(F[static_cast<std::size_t>(i)]));
    }
    beta = clamp_flash_beta(beta - newton_step[static_cast<std::size_t>(ncomp)]);
    max_step = std::max(max_step, std::abs(newton_step[static_cast<std::size_t>(ncomp)]));
    max_res = std::max(max_res, std::abs(F[static_cast<std::size_t>(ncomp)]));

    if ((max_step <= tol) && (max_res <= tol))
    {
      converged = true;
      break;
    }
  }

  if (!converged)
  {
    out_result.status = "newton_not_converged";
    return false;
  }

  if (!build_flash_xy_from_state(lnK, z, beta, x_raw, y_raw, K, den))
  {
    out_result.status = "invalid_final_state";
    return false;
  }

  // Keep exported phase compositions normalized to match the legacy flash contract.
  auto x_norm = x_raw;
  auto y_norm = y_raw;
  const auto sum_x = std::accumulate(x_norm.begin(), x_norm.end(), 0.0);
  const auto sum_y = std::accumulate(y_norm.begin(), y_norm.end(), 0.0);
  if (!(sum_x > 0.0) || !(sum_y > 0.0) || !std::isfinite(sum_x) || !std::isfinite(sum_y))
  {
    out_result.status = "invalid_normalization";
    return false;
  }
  for (auto &x_i : x_norm)
    x_i /= sum_x;
  for (auto &y_i : y_norm)
    y_i /= sum_y;

  // Resolve liquid and vapor densities from normalized exported compositions.
  pcsaftProp props_liq, props_vap;
  Vec<double> roots_liq, roots_vap;
  int n_roots_liq = 0;
  int n_roots_vap = 0;
  auto x_density = x_norm;
  auto y_density = y_norm;
  calculating_density_zbrak(props_liq, roots_liq, n_roots_liq, T, P, x_density,
    parameters_local);
  calculating_density_zbrak(props_vap, roots_vap, n_roots_vap, T, P, y_density,
    parameters_local);
  if ((n_roots_liq <= 0) || roots_liq.empty() || (n_roots_vap <= 0) || roots_vap.empty())
  {
    out_result.status = "density_reconstruction_failed";
    return false;
  }

  out_result.valid = true;
  out_result.status = "ok_value_only";
  out_result.beta = beta;
  out_result.lnK = lnK;
  out_result.x_liq = x_norm;
  out_result.y_vap = y_norm;
  out_result.rho_liq_mol_m3 = roots_liq.back();
  out_result.rho_vap_mol_m3 = roots_vap.front();

  if (!compute_derivatives)
    return true;

  // Rebuild phase derivatives at the converged implicit state for dF/dtheta.
  if (!build_phase_tp_derivatives(liquid_phase, 0, T, P, x_raw, parameters_local,
        true,
        sigma_function_of_T, SigmaComponents, kij_function_of_T, components) ||
      !build_phase_tp_derivatives(vapor_phase, 1, T, P, y_raw, parameters_local,
        true,
        sigma_function_of_T, SigmaComponents, kij_function_of_T, components))
  {
    out_result.status = "phase_derivatives_unavailable";
    return false;
  }

  // Rebuild the implicit Jacobian at the final flash state before solving dX/dtheta.
  std::fill(J.begin(), J.end(), 0.0);
  for (int i = 0; i < ncomp; ++i)
  {
    for (int j = 0; j < ncomp; ++j)
    {
      const auto K_j = K[static_cast<std::size_t>(j)];
      const auto den_j = den[static_cast<std::size_t>(j)];
      const auto z_j = z[static_cast<std::size_t>(j)];
      const auto x_j = x_raw[static_cast<std::size_t>(j)];
      const auto y_j = y_raw[static_cast<std::size_t>(j)];
      const auto dx_dlnK_j = -beta * z_j * K_j / (den_j * den_j);
      const auto dy_dlnK_j = K_j * (x_j + dx_dlnK_j);
      const auto delta_ij = (i == j) ? 1.0 : 0.0;

      J[static_cast<std::size_t>(j + nvar * i)] = delta_ij +
        vapor_phase.dlnphi_dx[static_cast<std::size_t>(j + ncomp * i)] * dy_dlnK_j -
        liquid_phase.dlnphi_dx[static_cast<std::size_t>(j + ncomp * i)] * dx_dlnK_j;
    }

    double dFi_dbeta = 0.0;
    for (int m = 0; m < ncomp; ++m)
    {
      const auto K_m = K[static_cast<std::size_t>(m)];
      const auto den_m = den[static_cast<std::size_t>(m)];
      const auto z_m = z[static_cast<std::size_t>(m)];
      const auto dx_dbeta_m = -z_m * (K_m - 1.0) / (den_m * den_m);
      const auto dy_dbeta_m = K_m * dx_dbeta_m;
      dFi_dbeta += vapor_phase.dlnphi_dx[static_cast<std::size_t>(m + ncomp * i)] * dy_dbeta_m -
        liquid_phase.dlnphi_dx[static_cast<std::size_t>(m + ncomp * i)] * dx_dbeta_m;
    }
    J[static_cast<std::size_t>(ncomp + nvar * i)] = dFi_dbeta;
  }
  for (int j = 0; j < ncomp; ++j)
  {
    const auto K_j = K[static_cast<std::size_t>(j)];
    const auto den_j = den[static_cast<std::size_t>(j)];
    const auto z_j = z[static_cast<std::size_t>(j)];
    J[static_cast<std::size_t>(j + nvar * ncomp)] =
      z_j * K_j / den_j - z_j * beta * (K_j - 1.0) * K_j / (den_j * den_j);
  }
  double dRR_dbeta = 0.0;
  for (int i = 0; i < ncomp; ++i)
  {
    const auto K_i = K[static_cast<std::size_t>(i)];
    const auto den_i = den[static_cast<std::size_t>(i)];
    const auto z_i = z[static_cast<std::size_t>(i)];
    dRR_dbeta -= z_i * (K_i - 1.0) * (K_i - 1.0) / (den_i * den_i);
  }
  J[static_cast<std::size_t>(ncomp + nvar * ncomp)] = dRR_dbeta;

  out_result.dbeta_dm.assign(static_cast<std::size_t>(ncomp), 0.0);
  out_result.dbeta_dsigma.assign(static_cast<std::size_t>(ncomp), 0.0);
  out_result.dbeta_depsilon.assign(static_cast<std::size_t>(ncomp), 0.0);
  out_result.dbeta_dkij.assign(static_cast<std::size_t>(ncomp * ncomp), 0.0);
  out_result.dx_liq_dm.assign(static_cast<std::size_t>(ncomp * ncomp), 0.0);
  out_result.dx_liq_dsigma.assign(static_cast<std::size_t>(ncomp * ncomp), 0.0);
  out_result.dx_liq_depsilon.assign(static_cast<std::size_t>(ncomp * ncomp), 0.0);
  out_result.dx_liq_dkij.assign(static_cast<std::size_t>(ncomp * ncomp * ncomp), 0.0);
  out_result.dy_vap_dm.assign(static_cast<std::size_t>(ncomp * ncomp), 0.0);
  out_result.dy_vap_dsigma.assign(static_cast<std::size_t>(ncomp * ncomp), 0.0);
  out_result.dy_vap_depsilon.assign(static_cast<std::size_t>(ncomp * ncomp), 0.0);
  out_result.dy_vap_dkij.assign(static_cast<std::size_t>(ncomp * ncomp * ncomp), 0.0);
  out_result.drho_liq_dm.assign(static_cast<std::size_t>(ncomp), 0.0);
  out_result.drho_liq_dsigma.assign(static_cast<std::size_t>(ncomp), 0.0);
  out_result.drho_liq_depsilon.assign(static_cast<std::size_t>(ncomp), 0.0);
  out_result.drho_liq_dkij.assign(static_cast<std::size_t>(ncomp * ncomp), 0.0);
  out_result.drho_vap_dm.assign(static_cast<std::size_t>(ncomp), 0.0);
  out_result.drho_vap_dsigma.assign(static_cast<std::size_t>(ncomp), 0.0);
  out_result.drho_vap_depsilon.assign(static_cast<std::size_t>(ncomp), 0.0);
  out_result.drho_vap_dkij.assign(static_cast<std::size_t>(ncomp * ncomp), 0.0);

  auto assemble_and_solve_family = [&](const Vec<double> &dlnphi_v,
                                       const Vec<double> &dlnphi_l,
                                       Vec<double> &out_dbeta,
                                       Vec<double> &out_dx,
                                       Vec<double> &out_dy,
                                       Vec<double> &out_drho_liq,
                                       Vec<double> &out_drho_vap,
                                       const Vec<double> &dP_liq,
                                       const Vec<double> &dP_vap) -> bool
  {
    const auto ntheta = out_dbeta.size();
    Vec<double> dx_raw(static_cast<std::size_t>(ncomp) * ntheta, 0.0);
    Vec<double> dy_raw(static_cast<std::size_t>(ncomp) * ntheta, 0.0);

    for (std::size_t p = 0; p < ntheta; ++p)
    {
      std::fill(rhs.begin(), rhs.end(), 0.0);
      for (int i = 0; i < ncomp; ++i)
      {
        rhs[static_cast<std::size_t>(i)] =
          -(dlnphi_v[static_cast<std::size_t>(i) * ntheta + p] -
            dlnphi_l[static_cast<std::size_t>(i) * ntheta + p]);
      }

      if (!solve_linear_system_lu(J, rhs, nvar, newton_step))
        return false;

      const auto dbeta = newton_step[static_cast<std::size_t>(ncomp)];
      out_dbeta[p] = dbeta;

      for (int i = 0; i < ncomp; ++i)
      {
        const auto K_i = K[static_cast<std::size_t>(i)];
        const auto den_i = den[static_cast<std::size_t>(i)];
        const auto z_i = z[static_cast<std::size_t>(i)];
        const auto x_i = x_raw[static_cast<std::size_t>(i)];
        const auto dx_dlnK = -beta * z_i * K_i / (den_i * den_i);
        const auto dx_dbeta = -z_i * (K_i - 1.0) / (den_i * den_i);
        const auto dy_dlnK = K_i * (x_i + dx_dlnK);
        const auto dy_dbeta = K_i * dx_dbeta;
        const auto dlnK = newton_step[static_cast<std::size_t>(i)];

        dx_raw[static_cast<std::size_t>(i) * ntheta + p] = dx_dlnK * dlnK + dx_dbeta * dbeta;
        dy_raw[static_cast<std::size_t>(i) * ntheta + p] = dy_dlnK * dlnK + dy_dbeta * dbeta;
      }

      out_drho_liq[p] = -dP_liq[p] / liquid_phase.PD;
      out_drho_vap[p] = -dP_vap[p] / vapor_phase.PD;
    }

    auto x_norm_local = x_raw;
    auto y_norm_local = y_raw;
    auto dx_norm = dx_raw;
    auto dy_norm = dy_raw;
    normalize_composition_and_derivatives(x_norm_local, dx_norm,
      static_cast<std::size_t>(ncomp), ntheta);
    normalize_composition_and_derivatives(y_norm_local, dy_norm,
      static_cast<std::size_t>(ncomp), ntheta);

    out_dx = dx_norm;
    out_dy = dy_norm;

    // Add composition-chain contribution to density derivatives for normalized exported phases.
    for (std::size_t p = 0; p < ntheta; ++p)
    {
      for (int j = 0; j < ncomp; ++j)
      {
        out_drho_liq[p] +=
          -liquid_phase.Pxj[static_cast<std::size_t>(j)] / liquid_phase.PD *
          dx_norm[static_cast<std::size_t>(j) * ntheta + p];
        out_drho_vap[p] +=
          -vapor_phase.Pxj[static_cast<std::size_t>(j)] / vapor_phase.PD *
          dy_norm[static_cast<std::size_t>(j) * ntheta + p];
      }
    }

    return true;
  };

  if (!assemble_and_solve_family(vapor_phase.dlnphi_dm, liquid_phase.dlnphi_dm,
        out_result.dbeta_dm, out_result.dx_liq_dm, out_result.dy_vap_dm,
        out_result.drho_liq_dm, out_result.drho_vap_dm,
        liquid_phase.dP_dm, vapor_phase.dP_dm))
  {
    out_result.status = "family_dm_failed";
    return false;
  }

  if (!assemble_and_solve_family(vapor_phase.dlnphi_dsigma,
        liquid_phase.dlnphi_dsigma,
        out_result.dbeta_dsigma, out_result.dx_liq_dsigma,
        out_result.dy_vap_dsigma, out_result.drho_liq_dsigma,
        out_result.drho_vap_dsigma, liquid_phase.dP_dsigma,
        vapor_phase.dP_dsigma))
  {
    out_result.status = "family_dsigma_failed";
    return false;
  }

  if (!assemble_and_solve_family(vapor_phase.dlnphi_depsilon,
        liquid_phase.dlnphi_depsilon,
        out_result.dbeta_depsilon, out_result.dx_liq_depsilon,
        out_result.dy_vap_depsilon, out_result.drho_liq_depsilon,
        out_result.drho_vap_depsilon, liquid_phase.dP_depsilon,
        vapor_phase.dP_depsilon))
  {
    out_result.status = "family_depsilon_failed";
    return false;
  }

  // Reuse the same implicit flash system for the explicit kij-pair derivative family.
  if (!assemble_and_solve_family(vapor_phase.dlnphi_dkij,
        liquid_phase.dlnphi_dkij,
        out_result.dbeta_dkij, out_result.dx_liq_dkij,
        out_result.dy_vap_dkij, out_result.drho_liq_dkij,
        out_result.drho_vap_dkij, liquid_phase.dP_dkij,
        vapor_phase.dP_dkij))
  {
    out_result.status = "family_dkij_failed";
    return false;
  }

  out_result.status = "ok";
  return true;
}
