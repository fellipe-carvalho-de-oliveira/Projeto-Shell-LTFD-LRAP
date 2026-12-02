#include "bubble_parameter_derivatives.hpp"

#include "../../PCSAFT/pressure_parameter_derivatives.hpp"
#include "../../PCSAFT/fugacity_parameter_derivatives.hpp"

namespace
{
// Keep one compact phase descriptor for liquid/vapor property snapshots used in the implicit chain.
struct PhaseTPDerivatives
{
  bool valid = false;
  String status;
  double rho = std::numeric_limits<double>::quiet_NaN();
  Vec<double> dlnphi_dm;
  Vec<double> dlnphi_dsigma;
  Vec<double> dlnphi_depsilon;
  Vec<double> dlnphi_dkij;
};

// Build x and y from the Michelsen unknown vector while preserving the frozen bubble convention (beta=0).
auto reconstruct_phase_compositions_from_state(const Vec<double> &X, const Vec<double> &z,
  double beta, Vec<double> &out_x, Vec<double> &out_y) -> bool
{
  const auto ncomp = z.size();
  out_x.assign(ncomp, 0.0);
  out_y.assign(ncomp, 0.0);

  for (std::size_t i = 0; i < ncomp; ++i)
  {
    if (!(z[i] > 0.0) || !std::isfinite(z[i]))
      return false;
    const auto K_i = std::exp(X[i]);
    if (!(K_i > 0.0) || !std::isfinite(K_i))
      return false;
    const auto denom = 1.0 - beta + beta * K_i;
    if (!(denom > 0.0) || !std::isfinite(denom))
      return false;
    out_x[i] = z[i] / denom;
    out_y[i] = K_i * out_x[i];
  }

  return true;
}

// Pick the physical density root for one phase at fixed (T,P,x) and evaluate chained dlnphi/d(theta)|TPx.
auto build_phase_tp_derivatives(PhaseTPDerivatives &out_phase, int phase_flag,
  double T, double P, const Vec<double> &composition, const param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> bool
{
  out_phase = PhaseTPDerivatives{};
  const auto ncomp = composition.size();
  auto composition_local = composition;
  auto parameters_local = parameters;

  // Resolve the density root for the selected phase at fixed T,P,x.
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

  // Evaluate PC-SAFT scalar and derivative properties at fixed T,rho,x for chain-rule closure.
  pcsaftProp propsTrho;
  pcsaft_T_rho(propsTrho, T, rho, composition_local, parameters_local, sigma_function_of_T,
    SigmaComponents, kij_function_of_T, components);
  if (!std::isfinite(propsTrho.PD) || (std::abs(propsTrho.PD) <= 1.0e-20))
  {
    out_phase.status = "invalid_PD";
    return false;
  }

  // Reuse the frozen stage-06 and stage-07 analytical helpers as the base derivatives at fixed rho.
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

  out_phase.dlnphi_dm.assign(ncomp * ncomp, 0.0);
  out_phase.dlnphi_dsigma.assign(ncomp * ncomp, 0.0);
  out_phase.dlnphi_depsilon.assign(ncomp * ncomp, 0.0);
  out_phase.dlnphi_dkij.assign(ncomp * ncomp * ncomp, 0.0);

  // Promote fixed-rho derivatives to fixed-(T,P,x) via drho/dtheta = -(dP/dtheta)/PD.
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    for (std::size_t j = 0; j < ncomp; ++j)
    {
      const auto drho_dm = -pressure_result.dP_dm[j] / propsTrho.PD;
      const auto drho_dsigma = -pressure_result.dP_dsigma[j] / propsTrho.PD;
      const auto drho_depsilon = -pressure_result.dP_depsilon[j] / propsTrho.PD;

      out_phase.dlnphi_dm[i * ncomp + j] =
        fugacity_result.dlnphi_dm[i * ncomp + j] +
        propsTrho.D_ln_fugacity_coefficients_Drho[i] * drho_dm;
      out_phase.dlnphi_dsigma[i * ncomp + j] =
        fugacity_result.dlnphi_dsigma[i * ncomp + j] +
        propsTrho.D_ln_fugacity_coefficients_Drho[i] * drho_dsigma;
      out_phase.dlnphi_depsilon[i * ncomp + j] =
        fugacity_result.dlnphi_depsilon[i * ncomp + j] +
        propsTrho.D_ln_fugacity_coefficients_Drho[i] * drho_depsilon;
    }

    for (std::size_t flat = 0; flat < (ncomp * ncomp); ++flat)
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
  return true;
}

// Solve one linear system A*x=b using the same LU kernels already used in equilibrium routines.
auto solve_linear_system_lu(const Vec<double> &A, const Vec<double> &b,
  int order, Vec<double> &out_x) -> bool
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

auto evaluate_bubble_pressure_parameter_derivatives_michelsen(
  BubblePressureParameterDerivativesResult &out_result, double T,
  const Vec<double> &z, const Vec<double> &y_vap_guess, double pressure_guess_pa,
  const param &parameters, const FlashOpts &bubble_opts,
  bool compute_derivatives, bool compute_kij_derivatives,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> bool
{
  out_result = BubblePressureParameterDerivativesResult{};

  if (!(T > 0.0) || !std::isfinite(T) || z.empty() ||
      !(pressure_guess_pa > 0.0) || !std::isfinite(pressure_guess_pa))
  {
    out_result.status = "invalid_input";
    return false;
  }

  const auto ncomp = static_cast<int>(z.size());
  const auto nvar = ncomp + 2;
  const auto beta = 0.0;
  const auto idx_spec = ncomp;

  // Build the Michelsen initial unknown vector X=[lnK,lnT,lnP] from frozen bubble guesses.
  Vec<double> X(static_cast<std::size_t>(nvar), 0.0);
  for (int i = 0; i < ncomp; ++i)
  {
    const auto z_i = z[static_cast<std::size_t>(i)];
    const auto y_i = (!y_vap_guess.empty() &&
      y_vap_guess.size() == static_cast<std::size_t>(ncomp)) ?
      y_vap_guess[static_cast<std::size_t>(i)] : z_i;
    if (!(z_i > 0.0) || !(y_i > 0.0) || !std::isfinite(z_i) || !std::isfinite(y_i))
    {
      out_result.status = "invalid_composition_guess";
      return false;
    }
    X[static_cast<std::size_t>(i)] = std::log(y_i / z_i);
  }
  X[static_cast<std::size_t>(ncomp)] = std::log(T);
  X[static_cast<std::size_t>(ncomp + 1)] = std::log(pressure_guess_pa);

  // Run the Michelsen Newton solve at fixed temperature using the analytical Jacobian path.
  const auto SS = X[static_cast<std::size_t>(idx_spec)];
  Vec<double> dXdS(static_cast<std::size_t>(nvar), 0.0);
  auto parameters_local = parameters;
  auto z_local = z;
  auto opts_local = bubble_opts;
  int k = 0;
  int iter_number = 0;
  double mix_err = 0.0;
  bool converge_density = false;
  ResolveNewtonMichelsenAlgorithm(X, dXdS, k, mix_err, SS, parameters_local, nvar,
    opts_local, ncomp, beta, z_local, idx_spec, iter_number, converge_density,
    sigma_function_of_T, SigmaComponents, kij_function_of_T, components);

  if (!converge_density)
  {
    out_result.status = "michelsen_density_failure";
    return false;
  }

  const auto P_solution = std::exp(X[static_cast<std::size_t>(ncomp + 1)]);
  if (!(P_solution > 0.0) || !std::isfinite(P_solution))
  {
    out_result.status = "michelsen_invalid_pressure";
    return false;
  }

  // Reconstruct converged phase compositions to preserve value/derivative route consistency.
  Vec<double> x_liq, y_vap;
  if (!reconstruct_phase_compositions_from_state(X, z, beta, x_liq, y_vap))
  {
    out_result.status = "phase_composition_reconstruction_failed";
    return false;
  }

  // Return early when only the paired Michelsen value route is needed (FD perturbation path).
  if (!compute_derivatives)
  {
    out_result.valid = true;
    out_result.status = "ok_value_only";
    out_result.bubble_pressure_pa = P_solution;
    out_result.lnK.assign(X.begin(), X.begin() + static_cast<std::size_t>(ncomp));
    out_result.x_liq = x_liq;
    out_result.y_vap = y_vap;
    return true;
  }

  // Evaluate the final residual Jacobian dF/dX at the converged Michelsen state.
  Vec<double> FF(static_cast<std::size_t>(nvar), 0.0);
  Vec<double> dFdX(static_cast<std::size_t>(nvar * nvar), 0.0);
  Vec<double> dFdS(static_cast<std::size_t>(nvar), 0.0);
  IsocurveEquations(FF, dFdX, dFdS, X, beta, z_local, SS, idx_spec, parameters_local,
    true, ncomp, converge_density, sigma_function_of_T, SigmaComponents,
    kij_function_of_T, components);
  if (!converge_density)
  {
    out_result.status = "jacobian_density_failure";
    return false;
  }

  // Assemble phase derivatives dlnphi/d(theta)|TPx for liquid and vapor branches.
  PhaseTPDerivatives liquid_phase;
  PhaseTPDerivatives vapor_phase;
  if (!build_phase_tp_derivatives(liquid_phase, 0, T, P_solution, x_liq,
        parameters_local, sigma_function_of_T, SigmaComponents, kij_function_of_T,
        components))
  {
    out_result.status = "liquid_phase_derivatives_" + liquid_phase.status;
    return false;
  }
  if (!build_phase_tp_derivatives(vapor_phase, 1, T, P_solution, y_vap,
        parameters_local, sigma_function_of_T, SigmaComponents, kij_function_of_T,
        components))
  {
    out_result.status = "vapor_phase_derivatives_" + vapor_phase.status;
    return false;
  }

  out_result.dPb_dm.assign(static_cast<std::size_t>(ncomp), 0.0);
  out_result.dPb_dsigma.assign(static_cast<std::size_t>(ncomp), 0.0);
  out_result.dPb_depsilon.assign(static_cast<std::size_t>(ncomp), 0.0);
  if (compute_kij_derivatives)
    out_result.dPb_dkij.assign(static_cast<std::size_t>(ncomp * ncomp), 0.0);

  Vec<double> rhs(static_cast<std::size_t>(nvar), 0.0);
  Vec<double> solution(static_cast<std::size_t>(nvar), 0.0);

  // Differentiate F(X,theta)=0 for each m_j family entry and extract dP/dtheta from dlnP/dtheta.
  for (int j = 0; j < ncomp; ++j)
  {
    std::fill(rhs.begin(), rhs.end(), 0.0);
    for (int i = 0; i < ncomp; ++i)
    {
      rhs[static_cast<std::size_t>(i)] =
        -(vapor_phase.dlnphi_dm[static_cast<std::size_t>(i * ncomp + j)] -
          liquid_phase.dlnphi_dm[static_cast<std::size_t>(i * ncomp + j)]);
    }
    if (!solve_linear_system_lu(dFdX, rhs, nvar, solution))
    {
      out_result.status = "lu_solve_failed_dm";
      return false;
    }
    out_result.dPb_dm[static_cast<std::size_t>(j)] =
      solution[static_cast<std::size_t>(ncomp + 1)] * P_solution;
  }

  // Differentiate F(X,theta)=0 for each sigma_j family entry.
  for (int j = 0; j < ncomp; ++j)
  {
    std::fill(rhs.begin(), rhs.end(), 0.0);
    for (int i = 0; i < ncomp; ++i)
    {
      rhs[static_cast<std::size_t>(i)] =
        -(vapor_phase.dlnphi_dsigma[static_cast<std::size_t>(i * ncomp + j)] -
          liquid_phase.dlnphi_dsigma[static_cast<std::size_t>(i * ncomp + j)]);
    }
    if (!solve_linear_system_lu(dFdX, rhs, nvar, solution))
    {
      out_result.status = "lu_solve_failed_dsigma";
      return false;
    }
    out_result.dPb_dsigma[static_cast<std::size_t>(j)] =
      solution[static_cast<std::size_t>(ncomp + 1)] * P_solution;
  }

  // Differentiate F(X,theta)=0 for each epsilon_j family entry.
  for (int j = 0; j < ncomp; ++j)
  {
    std::fill(rhs.begin(), rhs.end(), 0.0);
    for (int i = 0; i < ncomp; ++i)
    {
      rhs[static_cast<std::size_t>(i)] =
        -(vapor_phase.dlnphi_depsilon[static_cast<std::size_t>(i * ncomp + j)] -
          liquid_phase.dlnphi_depsilon[static_cast<std::size_t>(i * ncomp + j)]);
    }
    if (!solve_linear_system_lu(dFdX, rhs, nvar, solution))
    {
      out_result.status = "lu_solve_failed_depsilon";
      return false;
    }
    out_result.dPb_depsilon[static_cast<std::size_t>(j)] =
      solution[static_cast<std::size_t>(ncomp + 1)] * P_solution;
  }

  // Differentiate F(X,theta)=0 for each kij_{ab} entry only when requested by the caller.
  for (int flat = 0; compute_kij_derivatives && (flat < (ncomp * ncomp)); ++flat)
  {
    std::fill(rhs.begin(), rhs.end(), 0.0);
    for (int i = 0; i < ncomp; ++i)
    {
      rhs[static_cast<std::size_t>(i)] =
        -(vapor_phase.dlnphi_dkij[static_cast<std::size_t>(i * ncomp * ncomp + flat)] -
          liquid_phase.dlnphi_dkij[static_cast<std::size_t>(i * ncomp * ncomp + flat)]);
    }
    if (!solve_linear_system_lu(dFdX, rhs, nvar, solution))
    {
      out_result.status = "lu_solve_failed_dkij";
      return false;
    }
    out_result.dPb_dkij[static_cast<std::size_t>(flat)] =
      solution[static_cast<std::size_t>(ncomp + 1)] * P_solution;
  }

  // Publish the converged Michelsen state and parameter derivatives.
  out_result.valid = true;
  out_result.status = "ok";
  out_result.bubble_pressure_pa = P_solution;
  out_result.lnK.assign(X.begin(), X.begin() + static_cast<std::size_t>(ncomp));
  out_result.x_liq = x_liq;
  out_result.y_vap = y_vap;
  return true;
}
