#include "equilibrium.hpp"

#include <numeric>

namespace
{
constexpr double phase_equilibrium_min_moles = 1e-20;

struct PositiveLogFiniteDifferencePoint
{
  double plus_value{0.0};
  double minus_value{0.0};
  double denominator{0.0};
};

inline auto make_positive_log_centered_difference_point(
  double value,
  double floor_value = phase_equilibrium_min_moles,
  double log_step = 1e-4) noexcept -> PositiveLogFiniteDifferencePoint
{
  const double safe_value = std::max(value, floor_value);
  PositiveLogFiniteDifferencePoint point;

  if (safe_value <= floor_value * std::exp(2.0 * log_step))
  {
    point.plus_value = safe_value * std::exp(log_step);
    point.minus_value = safe_value;
    point.denominator = log_step;
  }
  else
  {
    point.plus_value = safe_value * std::exp(log_step);
    point.minus_value = safe_value * std::exp(-log_step);
    point.denominator = 2.0 * log_step;
  }

  if (!(point.plus_value > 0.0) || !std::isfinite(point.plus_value) ||
      !(point.minus_value > 0.0) || !std::isfinite(point.minus_value) ||
      !(point.denominator > 0.0) || !std::isfinite(point.denominator))
  {
    point.plus_value = safe_value * std::exp(1e-4);
    point.minus_value = safe_value;
    point.denominator = 1e-4;
  }

  return point;
}

inline auto positive_solver_coordinate_scale(double value,
                                             double floor_value = phase_equilibrium_min_moles) noexcept
  -> double
{
  const double safe_value = std::max(value, floor_value);
  return std::isfinite(safe_value) ? safe_value : floor_value;
}
}

// inicio funções novas a partir de 1/12/2025

auto compute_liquid_activities(
  Vec<double> &activities,
  Vec<double> &DactivitiesDn,  
  const Vec<String> &components_Liq,
  const Vec<double> &n_liq,
  bool calculate_derivatives,
  double lnphi_pure_water,
  const Vec<double> &infinite_dilution_ln_fugacity,
  int co2_index,
  int water_index,
  double T,
  double P,
  param &parameters_Liq,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents_Liq,
  kij_as_func_of_T kij_function_of_T) -> void
{
  const auto ncomp_liq = n_liq.size();
  if (activities.size() != ncomp_liq) activities.resize(ncomp_liq, 1.0);
  if (DactivitiesDn.size() != ncomp_liq * ncomp_liq)
  {
    DactivitiesDn.assign(ncomp_liq * ncomp_liq, 0.0);
  }
  Vec<double> x(ncomp_liq, 0.0);
  Vec<double> ln_fug_coeff(ncomp_liq, 0.0);
  Vec<double> dummy_dt(ncomp_liq, 0.0);
  Vec<double> dummy_dp(ncomp_liq, 0.0);
  Vec<double> dummy_dx(ncomp_liq * ncomp_liq, 0.0);
  Vec<double> DlnFugCoeffDn(ncomp_liq * ncomp_liq, 0.0);

  auto flagPhase = 0; // liquid
  calculate_fugCoeff_from_moles(flagPhase, calculate_derivatives, n_liq, T, P,
    ln_fug_coeff, dummy_dt, dummy_dp, dummy_dx, DlnFugCoeffDn,
    parameters_Liq, sigma_function_of_T, SigmaComponents_Liq, kij_function_of_T,
    components_Liq);

  // cálculo das frações molares  
  auto n_total = 0.;
  for (const auto &ni : n_liq) n_total += ni;
  if (n_total <= 0.0)
  {
    throw std::runtime_error("Total de moles na fase líquida não pode ser nulo ou negativo em compute_liquid_activities.");
  }

  for (auto i = 0; i < ncomp_liq; ++i) x[i] = n_liq[i] / n_total;

  const auto inv_n_total = 1.0 / n_total;
  constexpr double water_molar_mass = 0.01801528; // kg/mol
  const double water_mass_kg = n_liq[water_index] * water_molar_mass;
  if (water_mass_kg <= 0.0)
  {
    throw std::runtime_error("Massa de água não positiva ao calcular atividades na fase líquida.");
  }
  const double safe_x_water = std::max(x[water_index], 1e-30);
  const double inv_safe_x_water = 1.0 / safe_x_water;
  const double inv_water_mass_kg = 1.0 / water_mass_kg;
  const double inv_n_water = 1.0 / n_liq[water_index];

  for (auto i = 0; i < ncomp_liq; ++i)
  {
    auto is_water = (i == water_index);

    if (is_water)
    {
      const double lnphi_ref = lnphi_pure_water;
      const double ln_gamma = ln_fug_coeff[i] - lnphi_ref;
      activities[i] = std::exp(ln_gamma) * x[i];
    }
    else 
    {
      const double lnphi_ref = infinite_dilution_ln_fugacity[i];
      const double ln_gamma = (ln_fug_coeff[i] - lnphi_ref) + std::log(safe_x_water);
      const double molality = n_liq[i] * inv_water_mass_kg; // mol/kg
      activities[i] = std::exp(ln_gamma) * molality / 1.0; // molality_ref = 1.0
    }

    for (auto j = 0; j < ncomp_liq; ++j)
    {
      if (!calculate_derivatives)
      {
        DactivitiesDn[j + i * ncomp_liq] = 0.0;
        continue;
      }

      auto dln_gamma_dn = DlnFugCoeffDn[j + i * ncomp_liq];
      if (!std::isfinite(dln_gamma_dn)) dln_gamma_dn = 0.0;

      if (is_water)
      {
        const double dxi_dnj = ((j == i ? 1.0 : 0.0) - x[i]) * inv_n_total;
        const double dln_xi_dn = x[i] > 0.0 ? dxi_dnj / x[i] : 0.0;
        const double dln_activity_dn = dln_gamma_dn + dln_xi_dn;
        const double derivative = activities[i] * dln_activity_dn;
        DactivitiesDn[j + i * ncomp_liq] = std::isfinite(derivative) ? derivative : 0.0;
      }
      else
      {
        const double dx_water_dnj = ((j == water_index ? 1.0 : 0.0) - x[water_index]) * inv_n_total;
        dln_gamma_dn += dx_water_dnj * inv_safe_x_water;

        const double dmolality_dnj = (j == i ? inv_water_mass_kg : 0.0)
          - (j == water_index ? (n_liq[i] * inv_water_mass_kg * inv_n_water) : 0.0);

        const double molality = n_liq[i] * inv_water_mass_kg;
        const double dln_molality_dn = molality > 0.0 ? dmolality_dnj / molality : 0.0;
        const double dln_activity_dn = dln_gamma_dn + dln_molality_dn;
        const double derivative = activities[i] * dln_activity_dn;
        DactivitiesDn[j + i * ncomp_liq] = std::isfinite(derivative) ? derivative : 0.0;
      }
    }
  }
}

// Convert fugacity derivatives with either caller-owned or one-shot composition storage.
static auto fugacity_from_moles(
  int flagPhase,
  bool calculate_derivatives,
  const Vec<double> &n,
  double T,
  double P,
  Vec<double> &lnFugCoeff,
  Vec<double> &DlnFugCoeffDT,
  Vec<double> &DlnFugCoeffDP,
  Vec<double> &DlnFugCoeffDx,
  Vec<double> &DlnFugCoeffDn,
  param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components, Vec<double> &out_x, bool log_density_failures) -> const char*
{
  const auto ncomp = n.size();
  if (out_x.size() != ncomp) out_x.resize(ncomp);
  if (lnFugCoeff.size() != ncomp) lnFugCoeff.resize(ncomp, 0.0);
  if (DlnFugCoeffDT.size() != ncomp) DlnFugCoeffDT.resize(ncomp, 0.0);
  if (DlnFugCoeffDP.size() != ncomp) DlnFugCoeffDP.resize(ncomp, 0.0);
  if (DlnFugCoeffDx.size() != ncomp * ncomp) DlnFugCoeffDx.resize(ncomp * ncomp, 0.0);
  if (DlnFugCoeffDn.size() != ncomp * ncomp) DlnFugCoeffDn.resize(ncomp * ncomp, 0.0);

  double n_total = 0.0;
  for (const auto &ni : n) n_total += ni;
  if (n_total <= 0.0)
  {
    return "Total de moles deve ser positivo em calculate_fugCoeff_from_moles.";
  }
  const double inv_n_total = 1.0 / n_total;
  for (std::size_t i = 0; i < ncomp; ++i) out_x[i] = n[i] * inv_n_total;

  bool convergeDensity = true;
  evaluate_phase_fugacity(flagPhase, lnFugCoeff, DlnFugCoeffDP, DlnFugCoeffDT, DlnFugCoeffDx,
    T, P, out_x, parameters, true, calculate_derivatives, convergeDensity,
    sigma_function_of_T, SigmaComponents, kij_function_of_T, components, nullptr, {.log_density_failures = log_density_failures});

  const char* const phase_name = flagPhase == 0 ? "liquid" : "vapor";
  auto* const debug_monitor = get_equilibrium_debug_monitor();

  if (!convergeDensity) 
  {
    if (debug_monitor != nullptr && debug_monitor->on_pcsaft_fallback != nullptr)
    {
      debug_monitor->on_pcsaft_fallback(
        phase_name, "density_failure", T, P, &out_x, debug_monitor->user_data);
    }
    return "Density did not converge in calculate_fugCoeff_from_moles.";
  }

  const auto has_non_finite = [](const Vec<double>& values) -> bool
  {
    return std::any_of(values.begin(), values.end(),
      [](double v){ return !std::isfinite(v); });
  };

  if (has_non_finite(lnFugCoeff) ||
      (calculate_derivatives && (has_non_finite(DlnFugCoeffDx) ||
                                 has_non_finite(DlnFugCoeffDP) ||
                                 has_non_finite(DlnFugCoeffDT))))
  {
    if (debug_monitor != nullptr && debug_monitor->on_pcsaft_fallback != nullptr)
    {
      debug_monitor->on_pcsaft_fallback(
        phase_name, "non_finite_fugacity", T, P, &out_x, debug_monitor->user_data);
    }
    return "Non-finite fugacity data in calculate_fugCoeff_from_moles.";
  }

  if (!calculate_derivatives) return nullptr;

  std::fill(DlnFugCoeffDn.begin(), DlnFugCoeffDn.end(), 0.0);
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    for (std::size_t j = 0; j < ncomp; ++j)
    {
      double derivative = 0.0;
      for (std::size_t k = 0; k < ncomp; ++k)
      {
        const double dxdnj = ((k == j ? 1.0 : 0.0) - out_x[k]) * inv_n_total;
        derivative += DlnFugCoeffDx[k + i * ncomp] * dxdnj;
      }
      DlnFugCoeffDn[j + i * ncomp] = derivative;
    }
  }
  return nullptr;
}

// Retain the existing entry point and its error diagnostics for one-shot evaluations.
auto calculate_fugCoeff_from_moles(
  int flagPhase,
  bool calculate_derivatives,
  const Vec<double> &n,
  double T,
  double P,
  Vec<double> &lnFugCoeff,
  Vec<double> &DlnFugCoeffDT,
  Vec<double> &DlnFugCoeffDP,
  Vec<double> &DlnFugCoeffDx,
  Vec<double> &DlnFugCoeffDn,
  param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  Vec<double> x(n.size());
  const auto* error = fugacity_from_moles(flagPhase, calculate_derivatives, n, T, P,
    lnFugCoeff, DlnFugCoeffDT, DlnFugCoeffDP, DlnFugCoeffDx, DlnFugCoeffDn,
    parameters, sigma_function_of_T, SigmaComponents, kij_function_of_T, components, x, true);
  if (error) throw std::runtime_error(error);
}

// Reuse caller-owned buffers and return EOS failure to the optimizer without throwing.
auto try_calculate_fugCoeff_from_moles(
  int flagPhase,
  const Vec<double> &n,
  double T,
  double P,
  Vec<double> &lnFugCoeff,
  Vec<double> &DlnFugCoeffDT,
  Vec<double> &DlnFugCoeffDP,
  Vec<double> &DlnFugCoeffDx,
  Vec<double> &DlnFugCoeffDn,
  param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components, Vec<double> &out_x) -> bool
{
  return fugacity_from_moles(flagPhase, true, n, T, P, lnFugCoeff, DlnFugCoeffDT,
    DlnFugCoeffDP, DlnFugCoeffDx, DlnFugCoeffDn, parameters, sigma_function_of_T,
    SigmaComponents, kij_function_of_T, components, out_x, false) == nullptr;
}

auto calculate_pH(double &pH, double T, double P, const DVec &n, int HplusIdx, int WaterIdx,
  const DVec &infinite_dilution_ln_fugacities,
  param &parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  const auto flagPhase = 0; // líquido
  Vec<double> lnFugCoeff, DlnFugCoeffDT, DlnFugCoeffDP, DlnFugCoeffDx, DlnFugCoeffDn;
  constexpr bool calculate_derivatives = false;

  // Obter coeficientes de fugacidade
  calculate_fugCoeff_from_moles(flagPhase, calculate_derivatives, n, T, P, lnFugCoeff, DlnFugCoeffDT, DlnFugCoeffDP,
    DlnFugCoeffDx, DlnFugCoeffDn, parameters, sigma_function_of_T, SigmaComponents, kij_function_of_T, components);  
  
  // Calcular fração molar da água
  double n_total = 0.0;
  for (auto i = 0; i < n.size(); ++i) n_total += n[i];
  if (n_total <= 0.0)
  {
    throw std::runtime_error("Total de moles deve ser positivo em calculate_pH.");
  }
  const auto x_water = n[WaterIdx] / n_total;

  // Calcular molalidade do H+
  const auto mass_solvent_kg = n[WaterIdx] * 0.01801528; // kg
  if (mass_solvent_kg <= 0.0)
  {
    throw std::runtime_error("Massa de agua deve ser positiva em calculate_pH.");
  }
  const auto molality_hplus = n[HplusIdx] / mass_solvent_kg;
  
  const auto gamma_x_hplus = std::exp(lnFugCoeff[HplusIdx] - infinite_dilution_ln_fugacities[HplusIdx]);
  const auto gamma_m_hplus = gamma_x_hplus * x_water;
  
  // Calcular atividade do H+
  const auto HplusActivity = molality_hplus * gamma_m_hplus / 1.0 /*molality_Ref = 1.0*/;
  if (!(HplusActivity > 0.0) || !std::isfinite(HplusActivity))
  {
    throw std::runtime_error("Atividade de H+ invalida em calculate_pH.");
  }
  
  pH = -std::log10(HplusActivity);

}

namespace {
auto canonical_solver_species_name(const String& name) -> String
{
  auto pos = name.find('(');
  return (pos == String::npos) ? name : name.substr(0, pos);
}

auto find_species_index_in_solver_order(const Vec<String>& species_names, const String& target) -> int
{
  for (std::size_t i = 0; i < species_names.size(); ++i)
  {
    if (canonical_solver_species_name(species_names[i]) == target)
      return static_cast<int>(i);
  }
  return -1;
}

auto solver_species_charge(const String& species_name) -> int
{
  const auto canonical_name = canonical_solver_species_name(species_name);
  const auto sign_pos = canonical_name.find_last_of("+-");
  if (sign_pos == String::npos) return 0;

  if (sign_pos + 1 < canonical_name.size())
  {
    for (std::size_t i = sign_pos + 1; i < canonical_name.size(); ++i)
    {
      if (!std::isdigit(static_cast<unsigned char>(canonical_name[i]))) return 0;
    }
  }

  auto magnitude = 1;
  if (sign_pos + 1 < canonical_name.size())
  {
    magnitude = std::stoi(canonical_name.substr(sign_pos + 1));
  }

  return canonical_name[sign_pos] == '+' ? magnitude : -magnitude;
}

auto charge_of_species_in_solver_order(const Vec<String>& species_names, const Vec<double>& n_liq) -> double
{
  double charge = 0.0;
  const auto ncomp = std::min(species_names.size(), n_liq.size());
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    charge += static_cast<double>(solver_species_charge(species_names[i])) * n_liq[i];
  }
  return charge;
}

struct PhaseChemicalEquilibriumIndices
{
  int vapor_water_index{-1};
  int vapor_co2_index{-1};
  int electroneutrality_index{-1};
};

inline auto update_phase_mole_fractions(const Vec<double>& n, Vec<double>& x) -> void
{
  double total = 0.0;
  for (double ni : n) total += ni;

  if (x.size() != n.size()) x.assign(n.size(), 0.0);

  if (total <= 0.0)
  {
    std::fill(x.begin(), x.end(), 0.0);
    return;
  }

  for (std::size_t i = 0; i < n.size(); ++i) x[i] = n[i] / total;
}

inline auto solve_dense_linear_system(Vec<Vec<double>> A, Vec<double> b) -> Vec<double>
{
  const std::size_t n = b.size();
  for (std::size_t k = 0; k < n; ++k)
  {
    std::size_t pivot = k;
    double max_val = std::abs(A[k][k]);
    for (std::size_t i = k + 1; i < n; ++i)
    {
      const double val = std::abs(A[i][k]);
      if (val > max_val)
      {
        max_val = val;
        pivot = i;
      }
    }

    if (max_val < 1e-20)
    {
      pivot = k;
      A[k][k] = (A[k][k] >= 0.0 ? 1e-12 : -1e-12);
    }

    if (pivot != k)
    {
      std::swap(A[pivot], A[k]);
      std::swap(b[pivot], b[k]);
    }

    const double diag = A[k][k];
    for (std::size_t j = k; j < n; ++j) A[k][j] /= diag;
    b[k] /= diag;

    for (std::size_t i = k + 1; i < n; ++i)
    {
      const double factor = A[i][k];
      for (std::size_t j = k; j < n; ++j) A[i][j] -= factor * A[k][j];
      b[i] -= factor * b[k];
    }
  }

  Vec<double> x(n, 0.0);
  for (int i = static_cast<int>(n) - 1; i >= 0; --i)
  {
    x[i] = b[i];
    for (std::size_t j = i + 1; j < n; ++j) x[i] -= A[i][j] * x[j];
  }
  return x;
}

inline auto validate_phase_chemical_equilibrium_problem(
  const Vec<double>& reaction_coordinates,
  const Vec<double>& lnK,
  const Vec<Vec<double>>& stoich_matrix,
  const Vec<String>& components_Liq,
  const Vec<String>& components_Vap,
  int water_index,
  int co2_index,
  std::size_t n_liq_vars,
  std::size_t n_vap_vars) -> PhaseChemicalEquilibriumIndices
{
  const std::size_t n_rxn = lnK.size();
  if (reaction_coordinates.size() != n_rxn)
  {
    throw std::invalid_argument("Dimensões incoerentes das variáveis independentes para o solver H2O/CO2.");
  }

  if (water_index < 0 || static_cast<std::size_t>(water_index) >= n_liq_vars)
  {
    throw std::invalid_argument("Indice de H2O na fase liquida invalido.");
  }
  if (co2_index < 0 || static_cast<std::size_t>(co2_index) >= n_liq_vars)
  {
    throw std::invalid_argument("Indice de CO2 na fase liquida invalido.");
  }

  PhaseChemicalEquilibriumIndices indices;
  indices.vapor_water_index = find_species_index_in_solver_order(components_Vap, "H2O");
  indices.vapor_co2_index = find_species_index_in_solver_order(components_Vap, "CO2");
  if (indices.vapor_water_index < 0 || static_cast<std::size_t>(indices.vapor_water_index) >= n_vap_vars)
  {
    throw std::invalid_argument("Nao foi possivel localizar H2O na fase vapor.");
  }
  if (indices.vapor_co2_index < 0 || static_cast<std::size_t>(indices.vapor_co2_index) >= n_vap_vars)
  {
    throw std::invalid_argument("Nao foi possivel localizar CO2 na fase vapor.");
  }

  if (stoich_matrix.size() != n_rxn)
  {
    throw std::invalid_argument("Dimensões incoerentes de constantes de equilíbrio ou matriz estequiométrica.");
  }
  for (const auto& nu_row : stoich_matrix)
  {
    if (nu_row.size() != n_liq_vars)
    {
      throw std::invalid_argument("Matriz estequiométrica incompatível com o número de espécies líquidas.");
    }
  }

  indices.electroneutrality_index = [&]() -> int
  {
    const int idx_hplus = find_species_index_in_solver_order(components_Liq, "H+");
    if (idx_hplus >= 0) return idx_hplus;
    const int idx_oh = find_species_index_in_solver_order(components_Liq, "OH-");
    if (idx_oh >= 0) return idx_oh;
    throw std::runtime_error("Nao foi possivel selecionar uma equacao ionica para substituir por eletroneutralidade.");
  }();

  return indices;
}

struct PhaseChemicalStateProperties
{
  Vec<double> activities;
  Vec<double> DactivitiesDn;
  Vec<double> ln_fug_liq;
  Vec<double> ln_fug_vap;
  Vec<double> DlnFugDn_liq;
  Vec<double> DlnFugDn_vap;
  double liquid_charge{0.0};
};

struct PhaseChemicalEquilibriumEvaluator
{
  double T;
  double P;
  const Vec<double>& lnK;
  const Vec<Vec<double>>& stoich_matrix;
  Vec<double>& x_liq;
  Vec<double>& y_vap;
  const Vec<double>& total_species;
  param& parameters_Liq;
  param& parameters_Vap;
  const Vec<Pair<String, int>>& SigmaComponents_Liq;
  const Vec<Pair<String, int>>& SigmaComponents_Vap;
  pcsaft_par_as_func_of_T sigma_function_of_T;
  kij_as_func_of_T kij_function_of_T;
  const Vec<String>& components_Liq;
  const Vec<String>& components_Vap;
  const Vec<double>& infinite_dilution_ln_fugacity;
  double lnphi_pure_water;
  int co2_index;
  int water_index;
  std::ostream& os;
  PhaseChemicalEquilibriumIndices indices;
  std::size_t n_liq_vars;
  std::size_t n_vap_vars;
  std::size_t n_rxn;
  std::size_t n_total_vars;
  Vec<double> dummy_dt_liq, dummy_dp_liq, dummy_dx_liq;
  Vec<double> dummy_dt_vap, dummy_dp_vap, dummy_dx_vap;
  static constexpr double analytic_activity_floor = 1e-30;

  auto log_composition(const char* label, const Vec<double>& n, const Vec<String>& names) -> void
  {
    os << label << ':';
    for (std::size_t i = 0; i < n.size(); ++i) os << ' ' << names[i] << '=' << std::scientific << n[i];
    os << '\n';
  }

  auto log_state_snapshot(const char* label, const Vec<double>& n, const Vec<String>& names) -> void
  {
    double total = 0.0;
    for (double value : n) total += value;
    os << label << ": total=" << std::scientific << total << ", n=[";
    for (std::size_t i = 0; i < n.size(); ++i)
    {
      if (i > 0) os << ", ";
      os << names[i] << '=' << n[i];
    }
    os << "], z=[";
    for (std::size_t i = 0; i < n.size(); ++i)
    {
      if (i > 0) os << ", ";
      const double zi = total > 0.0 ? n[i] / total : 0.0;
      os << names[i] << '=' << zi;
    }
    os << "]\n";
  }

  auto variable_label(std::size_t idx) const -> String
  {
    if (idx < n_liq_vars) return "n_liq(" + components_Liq[idx] + ")";
    if (idx < n_liq_vars + n_vap_vars) return "n_vap(" + components_Vap[idx - n_liq_vars] + ")";
    return "extent(" + std::to_string(idx - n_liq_vars - n_vap_vars + 1) + ")";
  }

  auto solver_coordinate_label(std::size_t idx) const -> String
  {
    if (idx < n_liq_vars) return "dln(n_liq(" + components_Liq[idx] + "))";
    if (idx < n_liq_vars + n_vap_vars) return "dln(n_vap(" + components_Vap[idx - n_liq_vars] + "))";
    return "d" + variable_label(idx);
  }

  auto equation_label(std::size_t idx) const -> String
  {
    if (idx < n_liq_vars)
    {
      if (static_cast<int>(idx) == indices.electroneutrality_index) return "electroneutrality";
      return "species_balance(" + components_Liq[idx] + ")";
    }
    if (idx == n_liq_vars + 0) return "phase_eq(" + components_Vap[indices.vapor_water_index] + ")";
    if (idx == n_liq_vars + 1) return "phase_eq(" + components_Vap[indices.vapor_co2_index] + ")";
    return "reaction_eq(" + std::to_string(idx - n_liq_vars - n_vap_vars + 1) + ")";
  }

  template <class Labeler>
  auto log_top_entries(const Vec<double>& values, const Labeler& labeler, const char* prefix, std::size_t top_k) -> void
  {
    Vec<std::size_t> indices_by_value(values.size(), 0);
    for (std::size_t i = 0; i < values.size(); ++i) indices_by_value[i] = i;
    std::partial_sort(indices_by_value.begin(),
      indices_by_value.begin() + std::min(top_k, indices_by_value.size()),
      indices_by_value.end(),
      [&](std::size_t a, std::size_t b) { return std::abs(values[a]) > std::abs(values[b]); });

    const auto count = std::min(top_k, indices_by_value.size());
    os << prefix;
    for (std::size_t rank = 0; rank < count; ++rank)
    {
      const auto idx = indices_by_value[rank];
      os << (rank == 0 ? " " : "; ") << labeler(idx) << "=" << std::scientific << values[idx];
    }
    os << '\n';
  }

  auto evaluate_state_properties(const Vec<double>& nL, const Vec<double>& nV,
    bool need_derivatives, PhaseChemicalStateProperties& props, bool log_if_error) -> void
  {
    props.activities.assign(n_liq_vars, 0.0);
    props.DactivitiesDn.assign(n_liq_vars * n_liq_vars, 0.0);
    props.ln_fug_liq.assign(n_liq_vars, 0.0);
    props.ln_fug_vap.assign(n_vap_vars, 0.0);
    props.DlnFugDn_liq.assign(n_liq_vars * n_liq_vars, 0.0);
    props.DlnFugDn_vap.assign(n_vap_vars * n_vap_vars, 0.0);

    try
    {
      calculate_fugCoeff_from_moles(0, need_derivatives, nL, T, P, props.ln_fug_liq,
        dummy_dt_liq, dummy_dp_liq, dummy_dx_liq, props.DlnFugDn_liq,
        parameters_Liq, sigma_function_of_T, SigmaComponents_Liq, kij_function_of_T, components_Liq);
    }
    catch (const std::exception& e)
    {
      if (log_if_error)
      {
        os << "[Equilibrio] Falha ao calcular fugacidades na fase liquida: " << e.what() << '\n';
        log_composition("[Equilibrio] Estado liquido", nL, components_Liq);
        os.flush();
      }
      throw;
    }

    try
    {
      calculate_fugCoeff_from_moles(1, need_derivatives, nV, T, P, props.ln_fug_vap,
        dummy_dt_vap, dummy_dp_vap, dummy_dx_vap, props.DlnFugDn_vap,
        parameters_Vap, sigma_function_of_T, SigmaComponents_Vap, kij_function_of_T, components_Vap);
    }
    catch (const std::exception& e)
    {
      if (log_if_error)
      {
        os << "[Equilibrio] Falha ao calcular fugacidades na fase vapor: " << e.what() << '\n';
        log_composition("[Equilibrio] Estado vapor", nV, components_Vap);
        os.flush();
      }
      throw;
    }

    try
    {
      compute_liquid_activities(props.activities, props.DactivitiesDn, components_Liq, nL, need_derivatives,
        lnphi_pure_water, infinite_dilution_ln_fugacity, co2_index, water_index, T, P,
        parameters_Liq, sigma_function_of_T, SigmaComponents_Liq, kij_function_of_T);
    }
    catch (const std::exception& e)
    {
      if (log_if_error)
      {
        os << "[Equilibrio] Falha ao calcular atividades liquidas: " << e.what() << '\n';
        log_composition("[Equilibrio] Estado liquido", nL, components_Liq);
        os.flush();
      }
      throw;
    }

    props.liquid_charge = charge_of_species_in_solver_order(components_Liq, nL);
  }

  auto build_residuals(const Vec<double>& current, Vec<double>& res, bool log_if_error) -> void
  {
    Vec<double> nL(n_liq_vars, 0.0), nV(n_vap_vars, 0.0);
    for (std::size_t i = 0; i < n_liq_vars; ++i) nL[i] = current[i];
    for (std::size_t i = 0; i < n_vap_vars; ++i) nV[i] = current[n_liq_vars + i];

    PhaseChemicalStateProperties props;
    evaluate_state_properties(nL, nV, false, props, log_if_error);

    for (std::size_t sp = 0; sp < n_liq_vars; ++sp)
    {
      if (static_cast<int>(sp) == indices.electroneutrality_index)
      {
        res[sp] = props.liquid_charge;
        continue;
      }

      double produced = total_species[sp];
      for (std::size_t rxn = 0; rxn < n_rxn; ++rxn) produced += stoich_matrix[rxn][sp] * current[n_liq_vars + n_vap_vars + rxn];

      double consumption = nL[sp];
      if (sp < n_vap_vars) consumption += nV[sp];
      res[sp] = produced - consumption;
    }

    update_phase_mole_fractions(nL, x_liq);
    update_phase_mole_fractions(nV, y_vap);

    const auto safe_log = [](double v){ return std::log(std::max(v, 1e-30)); };
    res[n_liq_vars + 0] = safe_log(x_liq[water_index]) + props.ln_fug_liq[water_index]
      - (safe_log(y_vap[indices.vapor_water_index]) + props.ln_fug_vap[indices.vapor_water_index]);
    res[n_liq_vars + 1] = safe_log(x_liq[co2_index]) + props.ln_fug_liq[co2_index]
      - (safe_log(y_vap[indices.vapor_co2_index]) + props.ln_fug_vap[indices.vapor_co2_index]);

    for (std::size_t rxn = 0; rxn < n_rxn; ++rxn)
    {
      double sum_nu_ln_a = 0.0;
      for (std::size_t sp = 0; sp < n_liq_vars; ++sp) sum_nu_ln_a += stoich_matrix[rxn][sp] * safe_log(props.activities[sp]);
      res[n_liq_vars + n_vap_vars + rxn] = lnK[rxn] - sum_nu_ln_a;
    }
  }

  auto build_numerical_jacobian(const Vec<double>& current, Vec<Vec<double>>& J) -> void
  {
    Vec<double> res_plus(n_total_vars, 0.0), res_minus(n_total_vars, 0.0);
    J.assign(n_total_vars, Vec<double>(n_total_vars, 0.0));
    for (std::size_t j = 0; j < n_total_vars; ++j)
    {
      Vec<double> pert_state_plus = current;
      Vec<double> pert_state_minus = current;
      double denominator = 0.0;
      if (j < n_liq_vars + n_vap_vars)
      {
        const auto point = make_positive_log_centered_difference_point(current[j]);
        pert_state_plus[j] = point.plus_value;
        pert_state_minus[j] = point.minus_value;
        denominator = point.denominator;
      }
      else
      {
        const double step = std::max(1e-8, std::abs(current[j]) * 1e-6);
        pert_state_plus[j] += step;
        pert_state_minus[j] -= step;
        denominator = pert_state_plus[j] - pert_state_minus[j];
      }
      if (!(denominator > 0.0) || !std::isfinite(denominator))
      {
        throw std::runtime_error("Passo invalido ao construir jacobiano numerico.");
      }
      build_residuals(pert_state_plus, res_plus, false);
      build_residuals(pert_state_minus, res_minus, false);
      for (std::size_t i = 0; i < n_total_vars; ++i) J[i][j] = (res_plus[i] - res_minus[i]) / denominator;
    }
  }

  auto build_analytic_jacobian(const Vec<double>& current, Vec<Vec<double>>& J) -> void
  {
    Vec<double> nL(n_liq_vars, 0.0), nV(n_vap_vars, 0.0);
    for (std::size_t i = 0; i < n_liq_vars; ++i) nL[i] = current[i];
    for (std::size_t i = 0; i < n_vap_vars; ++i) nV[i] = current[n_liq_vars + i];

    PhaseChemicalStateProperties props;
    evaluate_state_properties(nL, nV, true, props, true);
    J.assign(n_total_vars, Vec<double>(n_total_vars, 0.0));

    const double n_tot_liq = std::accumulate(nL.begin(), nL.end(), 0.0);
    const double n_tot_vap = std::accumulate(nV.begin(), nV.end(), 0.0);
    for (std::size_t sp = 0; sp < n_liq_vars; ++sp)
    {
      if (static_cast<int>(sp) == indices.electroneutrality_index)
      {
        for (std::size_t j = 0; j < n_liq_vars; ++j)
        {
          J[sp][j] = static_cast<double>(solver_species_charge(components_Liq[j]));
        }
        continue;
      }
      J[sp][sp] = -1.0;
      if (sp < n_vap_vars) J[sp][n_liq_vars + sp] = -1.0;
      for (std::size_t rxn = 0; rxn < n_rxn; ++rxn) J[sp][n_liq_vars + n_vap_vars + rxn] = stoich_matrix[rxn][sp];
    }

    const auto finite_or_zero = [](double value) -> double { return std::isfinite(value) ? value : 0.0; };
    const auto ln_x_derivative = [&](std::size_t k, std::size_t j, double n_tot)
    {
      const double xk = n_tot > 0.0 ? nL[k] / n_tot : 0.0;
      if (xk <= analytic_activity_floor) return 0.0;
      return (k == j ? 1.0 / std::max(nL[k], 1e-30) : 0.0) - 1.0 / std::max(n_tot, 1e-30);
    };
    const auto ln_y_derivative = [&](std::size_t k, std::size_t j, double n_tot)
    {
      const double yk = n_tot > 0.0 ? nV[k] / n_tot : 0.0;
      if (yk <= analytic_activity_floor) return 0.0;
      return (k == j ? 1.0 / std::max(nV[k], 1e-30) : 0.0) - 1.0 / std::max(n_tot, 1e-30);
    };

    const std::size_t eq_water = n_liq_vars + 0;
    for (std::size_t j = 0; j < n_liq_vars; ++j) J[eq_water][j] = ln_x_derivative(water_index, j, n_tot_liq)
      + finite_or_zero(props.DlnFugDn_liq[j + water_index * n_liq_vars]);
    for (std::size_t j = 0; j < n_vap_vars; ++j) J[eq_water][n_liq_vars + j] = -(ln_y_derivative(indices.vapor_water_index, j, n_tot_vap)
      + finite_or_zero(props.DlnFugDn_vap[j + indices.vapor_water_index * n_vap_vars]));

    const std::size_t eq_co2 = n_liq_vars + 1;
    for (std::size_t j = 0; j < n_liq_vars; ++j) J[eq_co2][j] = ln_x_derivative(co2_index, j, n_tot_liq)
      + finite_or_zero(props.DlnFugDn_liq[j + co2_index * n_liq_vars]);
    for (std::size_t j = 0; j < n_vap_vars; ++j) J[eq_co2][n_liq_vars + j] = -(ln_y_derivative(indices.vapor_co2_index, j, n_tot_vap)
      + finite_or_zero(props.DlnFugDn_vap[j + indices.vapor_co2_index * n_vap_vars]));

    for (std::size_t j = 0; j < n_liq_vars; ++j)
    {
      for (std::size_t rxn = 0; rxn < n_rxn; ++rxn)
      {
        for (std::size_t sp = 0; sp < n_liq_vars; ++sp)
        {
          double dln_activity_dn = 0.0;
          if (props.activities[sp] > analytic_activity_floor)
          {
            dln_activity_dn = finite_or_zero(props.DactivitiesDn[j + sp * n_liq_vars]) / props.activities[sp];
          }
          J[n_liq_vars + n_vap_vars + rxn][j] -= stoich_matrix[rxn][sp] * dln_activity_dn;
        }
      }
    }

    for (std::size_t j = 0; j < n_liq_vars + n_vap_vars; ++j)
    {
      const double column_scale = positive_solver_coordinate_scale(current[j]);
      for (std::size_t i = 0; i < n_total_vars; ++i) J[i][j] *= column_scale;
    }

    for (std::size_t i = 0; i < n_total_vars; ++i)
    {
      for (std::size_t j = 0; j < n_total_vars; ++j) J[i][j] = finite_or_zero(J[i][j]);
    }
  }

  auto log_reaction_diagnostics(const Vec<double>& activities, const Vec<double>& residuals, std::size_t top_k) -> void
  {
    Vec<std::size_t> reaction_indices(n_rxn, 0);
    for (std::size_t rxn = 0; rxn < n_rxn; ++rxn) reaction_indices[rxn] = rxn;
    std::partial_sort(reaction_indices.begin(),
      reaction_indices.begin() + std::min(top_k, reaction_indices.size()),
      reaction_indices.end(),
      [&](std::size_t a, std::size_t b)
      {
        return std::abs(residuals[n_liq_vars + n_vap_vars + a]) > std::abs(residuals[n_liq_vars + n_vap_vars + b]);
      });

    const auto count = std::min(top_k, reaction_indices.size());
    for (std::size_t rank = 0; rank < count; ++rank)
    {
      const auto rxn = reaction_indices[rank];
      const auto eq_idx = n_liq_vars + n_vap_vars + rxn;
      double sum_nu_ln_a = 0.0;
      os << "[Equilibrio] reaction_diag(" << rxn + 1 << "): lnK=" << std::scientific
         << lnK[rxn] << ", residual=" << residuals[eq_idx] << ", terms=";
      bool first = true;
      for (std::size_t sp = 0; sp < n_liq_vars; ++sp)
      {
        const auto nu = stoich_matrix[rxn][sp];
        if (std::abs(nu) < 1e-18) continue;
        const auto act = std::max(activities[sp], 1e-30);
        const auto ln_act = std::log(act);
        sum_nu_ln_a += nu * ln_act;
        os << (first ? " " : "; ") << components_Liq[sp] << ":nu=" << nu
           << ",a=" << act << ",ln(a)=" << ln_act << ",nu*ln(a)=" << nu * ln_act;
        first = false;
      }
      os << ", sum_nu_ln_a=" << sum_nu_ln_a << '\n';
    }
  }
};
}

auto solve_water_co2_phase_chemical_equilibrium(
  double T,
  double P,
  const Vec<double>& lnK,
  const Vec<Vec<double>>& stoich_matrix,
  Vec<double>& n_liq,
  Vec<double>& n_vap,
  Vec<double>& x_liq,
  Vec<double>& y_vap,  
  Vec<double>& reaction_coordinates,
  const Vec<double>& total_species,
  Vec<double>& equation_residuals,
  Vec<double>& variable_residuals,
  param& parameters_Liq,
  param& parameters_Vap,
  const Vec<Pair<String, int>>& SigmaComponents_Liq,
  const Vec<Pair<String, int>>& SigmaComponents_Vap,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String>& components_Liq,
  const Vec<String>& components_Vap,
  const Vec<double>& infinite_dilution_ln_fugacity,
  double lnphi_pure_water,
  int co2_index,
  int water_index,
  int max_outer_iterations,
  int max_inner_iterations,
  double tolerance,
  std::ostream& os,
  const PhaseChemicalEquilibriumOptions& options) -> PhaseChemicalEquilibriumResult
{
  PhaseChemicalEquilibriumResult result{};
  const std::size_t n_liq_vars = n_liq.size();
  const std::size_t n_vap_vars = n_vap.size();
  const std::size_t n_rxn = lnK.size();
  const std::size_t n_total_vars = n_liq_vars + n_vap_vars + n_rxn;
  const std::size_t n_positive_vars = n_liq_vars + n_vap_vars;

  const auto indices = validate_phase_chemical_equilibrium_problem(
    reaction_coordinates, lnK, stoich_matrix, components_Liq, components_Vap,
    water_index, co2_index, n_liq_vars, n_vap_vars);
  equation_residuals.assign(n_total_vars, 0.0);
  variable_residuals.assign(n_total_vars, 0.0);
  PhaseChemicalEquilibriumEvaluator evaluator{
    T, P, lnK, stoich_matrix, x_liq, y_vap, total_species,
    parameters_Liq, parameters_Vap, SigmaComponents_Liq, SigmaComponents_Vap,
    sigma_function_of_T, kij_function_of_T, components_Liq, components_Vap,
    infinite_dilution_ln_fugacity, lnphi_pure_water, co2_index, water_index, os,
    indices, n_liq_vars, n_vap_vars, n_rxn, n_total_vars
  };
  Vec<double> dummy_dt_liq, dummy_dp_liq, dummy_dx_liq;
  Vec<double> dummy_dt_vap, dummy_dp_vap, dummy_dx_vap;
  auto log_composition = [&](const char* label, const Vec<double>& n, const Vec<String>& names) -> void
  {
    evaluator.log_composition(label, n, names);
  };
  auto log_state_snapshot = [&](const char* label, const Vec<double>& n, const Vec<String>& names) -> void
  {
    evaluator.log_state_snapshot(label, n, names);
  };

  auto state = Vec<double>(n_total_vars, 0.0);
  for (std::size_t i = 0; i < n_liq_vars; ++i) state[i] = n_liq[i];
  for (std::size_t i = 0; i < n_vap_vars; ++i) state[n_liq_vars + i] = n_vap[i];
  for (std::size_t i = 0; i < n_rxn; ++i) state[n_liq_vars + n_vap_vars + i] = reaction_coordinates[i];

  Vec<double> prev_state = state;

  // Electroneutrality test used by the convergence criteria. It mirrors the tolerance applied by the
  // example reports (max(1e-10, 1e-8 * sum|q_i| n_i)), so a state is never declared converged by the
  // equation norm alone while violating the charge check (case 23 of water_co2_NaHCO3 ended at 1.3x tol).
  auto liquid_charge_is_neutral = [&](const Vec<double>& current) -> bool
  {
    Vec<double> nL(n_liq_vars, 0.0);
    for (std::size_t i = 0; i < n_liq_vars; ++i) nL[i] = current[i];
    double charge_scale = 0.0;
    for (std::size_t i = 0; i < n_liq_vars; ++i)
      charge_scale += std::abs(static_cast<double>(solver_species_charge(components_Liq[i]))) * nL[i];
    const auto charge = charge_of_species_in_solver_order(components_Liq, nL);
    return std::abs(charge) <= std::max(1.e-10, 1.e-8 * charge_scale);
  };

  // resolução do sistema de equações não lineares usando fugacidades congeladas e jacobiano numérico
  for (auto outer = 0; outer < max_outer_iterations; ++outer)
  {
    os << "[Equilibrio] Inicio iteracao externa " << outer + 1
       << " de " << max_outer_iterations << '\n';
    os.flush();

    // Iterador de Newton interno (fugacidades/atividades fixas)
    auto count_inner_iterations = 0;
    for (auto inner = 0; inner < max_inner_iterations; ++inner)
    {
      ++count_inner_iterations;
      evaluator.build_residuals(state, equation_residuals, true);
      auto norm_eq = norm(equation_residuals,2);
      os << "[Equilibrio] outer=" << outer + 1
         << ", inner=" << inner + 1
         << ", norm_eq_pre_jac=" << std::scientific << norm_eq << '\n';
      evaluator.log_top_entries(equation_residuals,
        [&](std::size_t idx){ return evaluator.equation_label(idx); },
        "[Equilibrio] top_residuals_pre_jac:", 3);
      {
        Vec<double> nL_diag(n_liq_vars, 0.0), nV_diag(n_vap_vars, 0.0);
        for (std::size_t i = 0; i < n_liq_vars; ++i) nL_diag[i] = state[i];
        for (std::size_t i = 0; i < n_vap_vars; ++i) nV_diag[i] = state[n_liq_vars + i];
        PhaseChemicalStateProperties props_diag;
        evaluator.evaluate_state_properties(nL_diag, nV_diag, false, props_diag, true);
        evaluator.log_reaction_diagnostics(props_diag.activities, equation_residuals, 2);
      }
      os.flush();
      // Stop only when the equations are satisfied and the liquid is electroneutral.
      if (norm_eq < tolerance && liquid_charge_is_neutral(state)) break;

      // Jacobiana numérica
      Vec<Vec<double>> J(n_total_vars, Vec<double>(n_total_vars, 0.0));
      Vec<Vec<double>> J_numerical, J_analytic;

      if (options.use_numerical_jacobian)
      {
        evaluator.build_numerical_jacobian(state, J);
        if (options.compare_jacobians)
        {
          evaluator.build_analytic_jacobian(state, J_analytic);
          J_numerical = J;
        }
      }
      else
      {
        evaluator.build_analytic_jacobian(state, J);
        if (options.compare_jacobians)
        {
          J_analytic = J;
          evaluator.build_numerical_jacobian(state, J_numerical);
        }
      }

      const bool compare_jacobians_now = options.compare_jacobians && outer == 0 && inner == 0;
      if (compare_jacobians_now)
      {
        const auto& J_ref = J_numerical;
        const auto& J_cmp = J_analytic;
        constexpr double jacobian_relative_floor = 1e-10;
        double max_abs_diff = 0.0;
        double max_rel_diff = 0.0;
        std::size_t max_abs_i = 0;
        std::size_t max_abs_j = 0;
        std::size_t max_rel_i = 0;
        std::size_t max_rel_j = 0;
        bool has_relative_entry = false;
        std::size_t non_finite_ref = 0;
        std::size_t non_finite_cmp = 0;
        std::size_t tiny_entry_count = 0;
        const auto symmetric_relative_diff = [&](double analytical_value, double numerical_value,
                                                 bool& used_for_relative_metric) -> double
        {
          const double scale = std::max(std::abs(analytical_value), std::abs(numerical_value));
          if (!(scale >= jacobian_relative_floor))
          {
            used_for_relative_metric = false;
            return 0.0;
          }

          used_for_relative_metric = true;
          return std::abs(analytical_value - numerical_value) / scale;
        };
        for (std::size_t i = 0; i < n_total_vars; ++i)
        {
          for (std::size_t j = 0; j < n_total_vars; ++j)
          {
            if (!std::isfinite(J_ref[i][j])) ++non_finite_ref;
            if (!std::isfinite(J_cmp[i][j])) ++non_finite_cmp;
            const double abs_diff = std::abs(J_cmp[i][j] - J_ref[i][j]);
            bool used_for_relative_metric = false;
            const double rel_diff = symmetric_relative_diff(
              J_cmp[i][j], J_ref[i][j], used_for_relative_metric);
            if (abs_diff >= max_abs_diff)
            {
              max_abs_diff = abs_diff;
              max_abs_i = i;
              max_abs_j = j;
            }
            if (!used_for_relative_metric)
            {
              ++tiny_entry_count;
              continue;
            }
            if (rel_diff >= max_rel_diff)
            {
              has_relative_entry = true;
              max_rel_diff = rel_diff;
              max_rel_i = i;
              max_rel_j = j;
            }
          }
        }
        if (!std::isfinite(result.jacobian_max_abs_diff)) result.jacobian_max_abs_diff = max_abs_diff;
        else result.jacobian_max_abs_diff = std::max(result.jacobian_max_abs_diff, max_abs_diff);
        if (!std::isfinite(result.jacobian_max_rel_diff)) result.jacobian_max_rel_diff = max_rel_diff;
        else result.jacobian_max_rel_diff = std::max(result.jacobian_max_rel_diff, max_rel_diff);
        result.jacobian_max_abs_row = max_abs_i;
        result.jacobian_max_abs_col = max_abs_j;
        result.jacobian_tiny_entries_ignored_for_rel = tiny_entry_count;
        result.jacobian_max_abs_analytic = J_cmp[max_abs_i][max_abs_j];
        result.jacobian_max_abs_numerical = J_ref[max_abs_i][max_abs_j];
        result.jacobian_max_abs_equation_label = evaluator.equation_label(max_abs_i);
        result.jacobian_max_abs_variable_label = evaluator.variable_label(max_abs_j);
        if (has_relative_entry)
        {
          result.jacobian_max_rel_row = max_rel_i;
          result.jacobian_max_rel_col = max_rel_j;
          result.jacobian_max_rel_analytic = J_cmp[max_rel_i][max_rel_j];
          result.jacobian_max_rel_numerical = J_ref[max_rel_i][max_rel_j];
          result.jacobian_max_rel_equation_label = evaluator.equation_label(max_rel_i);
          result.jacobian_max_rel_variable_label = evaluator.variable_label(max_rel_j);
        }
        if (options.log_jacobian_comparison)
        {
          Vec<double> rhs_debug(n_total_vars, 0.0);
          for (std::size_t i = 0; i < n_total_vars; ++i) rhs_debug[i] = -equation_residuals[i];
          auto delta_numerical = solve_dense_linear_system(J_ref, rhs_debug);
          auto delta_analytic = solve_dense_linear_system(J_cmp, rhs_debug);
          double max_abs_delta_diff = 0.0;
          double max_rel_delta_diff = 0.0;
          std::size_t max_delta_idx = 0;
          for (std::size_t i = 0; i < n_total_vars; ++i)
          {
            const double abs_diff = std::abs(delta_analytic[i] - delta_numerical[i]);
            const double rel_scale = std::max(std::abs(delta_analytic[i]), std::abs(delta_numerical[i]));
            const double rel_diff = rel_scale >= jacobian_relative_floor ? abs_diff / rel_scale : 0.0;
            if (abs_diff >= max_abs_delta_diff)
            {
              max_abs_delta_diff = abs_diff;
              max_rel_delta_diff = rel_diff;
              max_delta_idx = i;
            }
          }
          os << "[Jacobian] outer=" << outer + 1 << ", inner=" << inner + 1
             << ", max_abs_diff=" << max_abs_diff
             << ", max_rel_diff=" << max_rel_diff
             << ", non_finite_analytic=" << non_finite_cmp
             << ", non_finite_numerical=" << non_finite_ref
             << ", tiny_entries_ignored_for_rel=" << tiny_entry_count
             << ", max_abs_row=" << max_abs_i
             << ", max_abs_col=" << max_abs_j
             << ", J_analytic_abs=" << J_cmp[max_abs_i][max_abs_j]
             << ", J_numerical_abs=" << J_ref[max_abs_i][max_abs_j]
             << ", max_rel_row=" << max_rel_i
             << ", max_rel_col=" << max_rel_j
             << ", J_analytic_rel=" << J_cmp[max_rel_i][max_rel_j]
             << ", J_numerical_rel=" << J_ref[max_rel_i][max_rel_j]
             << ", delta_idx=" << max_delta_idx
             << ", delta_analytic=" << delta_analytic[max_delta_idx]
             << ", delta_numerical=" << delta_numerical[max_delta_idx]
             << ", delta_abs_diff=" << max_abs_delta_diff
             << ", delta_rel_diff=" << max_rel_delta_diff << '\n';

          const std::size_t debug_rxn_row = n_liq_vars + n_vap_vars + std::min<std::size_t>(2, n_rxn - 1);
          const std::size_t debug_col = std::min<std::size_t>(3, n_liq_vars - 1);
          if (debug_rxn_row < n_total_vars && debug_col < n_liq_vars)
          {
            Vec<double> debug_nL(n_liq_vars, 0.0), debug_nV(n_vap_vars, 0.0);
            for (std::size_t idx = 0; idx < n_liq_vars; ++idx) debug_nL[idx] = state[idx];
            for (std::size_t idx = 0; idx < n_vap_vars; ++idx) debug_nV[idx] = state[n_liq_vars + idx];
            PhaseChemicalStateProperties debug_props;
            evaluator.evaluate_state_properties(debug_nL, debug_nV, true, debug_props, true);
            os << "[JacobianDebug] row=" << debug_rxn_row
               << " (" << (debug_rxn_row - n_liq_vars - n_vap_vars + 1) << "a reacao)"
               << ", col=" << debug_col
               << " (" << components_Liq[debug_col] << ")"
               << ", J_analytic=" << J_cmp[debug_rxn_row][debug_col]
               << ", J_numerical=" << J_ref[debug_rxn_row][debug_col] << '\n';

            for (std::size_t sp = 0; sp < n_liq_vars; ++sp)
            {
              const double activity = debug_props.activities[sp];
              const double dact_dn = debug_props.DactivitiesDn[debug_col + sp * n_liq_vars];
              const double dlnact_dn = (activity > PhaseChemicalEquilibriumEvaluator::analytic_activity_floor && std::isfinite(dact_dn))
                ? dact_dn / activity : 0.0;
              os << "[JacobianDebug] sp=" << components_Liq[sp]
                 << ", nu=" << stoich_matrix[debug_rxn_row - n_liq_vars - n_vap_vars][sp]
                 << ", a=" << activity
                 << ", dadt=" << dact_dn
                 << ", dlnadt=" << dlnact_dn << '\n';
            }
          }
        }
        if (options.diagnose_initial_jacobian_only)
        {
          result.converged = false;
          result.outer_iterations = 0;
          result.inner_iterations = 0;
          result.variable_norm = std::numeric_limits<double>::quiet_NaN();
          result.equation_norm = norm_eq;
          Vec<double> current_nliq(n_liq_vars, 0.0);
          for (std::size_t idx = 0; idx < n_liq_vars; ++idx) current_nliq[idx] = state[idx];
          result.liquid_charge = charge_of_species_in_solver_order(components_Liq, current_nliq);
          os << "[Jacobian] Diagnostico encerrado apos a primeira comparacao.\n";
          return result;
        }
      }

      Vec<double> rhs(n_total_vars, 0.0);
      for (std::size_t i = 0; i < n_total_vars; ++i) rhs[i] = -equation_residuals[i];

      Vec<double> delta = solve_dense_linear_system(std::move(J), std::move(rhs));
      evaluator.log_top_entries(delta,
        [&](std::size_t idx){ return evaluator.solver_coordinate_label(idx); },
        "[Equilibrio] top_newton_delta:", 3);
      const double max_state = 1e6;
      Vec<double> trial_state(state.size());
      Vec<double> trial_residuals(n_total_vars, 0.0);
      double step_scale = 1.0;
      double max_mole_log_change = 0.0;
      double max_aux_rel_change = 0.0;
      for (std::size_t i = 0; i < n_total_vars; ++i)
      {
        if (i < n_positive_vars)
        {
          max_mole_log_change = std::max(max_mole_log_change, std::abs(delta[i]));
          continue;
        }
        const double denom = std::max(std::abs(state[i]), 1.0);
        max_aux_rel_change = std::max(max_aux_rel_change, std::abs(delta[i]) / denom);
      }
      if (max_mole_log_change > 1.0)
      {
        step_scale = std::min(step_scale, 1.0 / max_mole_log_change);
      }
      if (max_aux_rel_change > 1.0)
      {
        step_scale = std::min(step_scale, 0.5 / max_aux_rel_change);
      }
      if (!options.use_numerical_jacobian && max_mole_log_change > 0.5)
      {
        step_scale = std::min(step_scale, 0.5 / max_mole_log_change);
      }
      if (!options.use_numerical_jacobian && max_aux_rel_change > 0.25)
      {
        // O modo analítico está mais sensível a sair da região física;
        // usamos um trust-region mais conservador.
        step_scale = std::min(step_scale, 0.10 / max_aux_rel_change);
      }
      step_scale = std::max(step_scale, 1e-12);

      auto apply_step_with_clipping = [&](double scale, Vec<double>& dest)
      {
        dest = state;
        constexpr double max_log_step = 50.0;
        for (std::size_t i = 0; i < n_total_vars; ++i)
        {
          if (i < n_positive_vars)
          {
            const double safe_state = positive_solver_coordinate_scale(state[i]);
            const double scaled_delta = std::clamp(scale * delta[i], -max_log_step, max_log_step);
            dest[i] = std::clamp(safe_state * std::exp(scaled_delta),
              phase_equilibrium_min_moles, max_state);
            continue;
          }

          dest[i] += scale * delta[i];
        }
      };

      const double current_norm_eq = norm_eq;
      bool accepted_step = false;
      double applied_scale = step_scale;
      Vec<double> previous_state = state;
      double best_norm = std::numeric_limits<double>::infinity();
      Vec<double> best_state = state;
      int attempted_line_search_iterations = 0;
      const double best_state_improvement_tol = std::max(1e-12, current_norm_eq * 1e-6);

      for (int ls_iter = 0; ls_iter < 32; ++ls_iter)
      {
        attempted_line_search_iterations = ls_iter + 1;
        apply_step_with_clipping(applied_scale, trial_state);

        auto invalid_state = std::any_of(trial_state.begin(), trial_state.end(),
          [&](double v){return !std::isfinite(v) || std::abs(v) > max_state;});
        if (invalid_state)
        {
          applied_scale *= 0.5;
          continue;
        }

        try
        {
          evaluator.build_residuals(trial_state, trial_residuals, false);
        }
        catch (const std::exception& e)
        {
          if (get_equilibrium_debug_monitor() != nullptr)
          {
            Vec<double> trial_nliq(n_liq_vars, 0.0);
            Vec<double> trial_nvap(n_vap_vars, 0.0);
            for (std::size_t idx = 0; idx < n_liq_vars; ++idx) trial_nliq[idx] = trial_state[idx];
            for (std::size_t idx = 0; idx < n_vap_vars; ++idx) trial_nvap[idx] = trial_state[n_liq_vars + idx];
            os << "[Equilibrio][Debug] Falha termodinamica no line-search: outer="
               << outer + 1 << ", inner=" << inner + 1
               << ", ls_iter=" << ls_iter + 1
               << ", step_scale=" << applied_scale
               << ", reason=" << e.what() << '\n';
            evaluator.log_state_snapshot("[Equilibrio][Debug] Estado liquido candidato", trial_nliq, components_Liq);
            evaluator.log_state_snapshot("[Equilibrio][Debug] Estado vapor candidato", trial_nvap, components_Vap);
          }
          applied_scale *= 0.5;
          continue;
        }

        const double trial_norm = norm(trial_residuals,2);
        if (trial_norm < best_norm)
        {
          best_norm = trial_norm;
          best_state = trial_state;
        }
        const double sufficient_reduction_factor = options.use_numerical_jacobian ? 0.9 : 0.999;
        const double min_scale = options.use_numerical_jacobian ? 1e-6 : 1e-12;
        if (trial_norm <= current_norm_eq * sufficient_reduction_factor)
        {
          accepted_step = true;
          break;
        }
        if (applied_scale < min_scale) break;

        applied_scale *= 0.5;
      }

      if (!accepted_step)
      {
        const bool best_state_is_meaningful =
          std::isfinite(best_norm) && best_norm + best_state_improvement_tol < current_norm_eq;
        if (!best_state_is_meaningful)
        {
	          os << "[Equilibrio] Abortando iteracao: nao foi possivel encontrar passo viavel para Newton (outer="
	             << outer + 1 << ", inner=" << inner + 1 << ").\n";
            Vec<double> current_nliq(n_liq_vars, 0.0);
            for (std::size_t idx = 0; idx < n_liq_vars; ++idx) current_nliq[idx] = state[idx];
            result.liquid_charge = charge_of_species_in_solver_order(components_Liq, current_nliq);
	          result.outer_iterations = outer + 1;
	          result.inner_iterations = count_inner_iterations;
	          result.variable_norm = std::numeric_limits<double>::quiet_NaN();
          result.equation_norm = std::numeric_limits<double>::quiet_NaN();
          return result;
        }

        state = best_state;
      }
      else
      {
        state = trial_state;
      }
      for (std::size_t i = 0; i < n_total_vars; ++i)
      {
        variable_residuals[i] = std::abs(state[i] - previous_state[i]);
      }

      // Reavalia os resíduos com o novo estado. O critério de parada
      // agora exige que tanto a norma das variáveis quanto a das equações
      // estejam dentro da tolerância, evitando terminar a iteração interna
      // apenas porque o passo de Newton foi pequeno.
      evaluator.build_residuals(state, equation_residuals, true);
      const double inner_var_norm = norm(variable_residuals, 2);
      const double inner_eq_norm = norm(equation_residuals, 2);
      
      // Prossegue na iteração interna enquanto as equações não estiverem
      // suficientemente satisfeitas. Só permitimos encerrar cedo quando:
      //   (a) o resíduo das equações já está dentro da tolerância; ou
      //   (b) após pelo menos duas iterações, o passo ficou pequeno E o
      //       resíduo caiu de forma relevante em relação ao início da
      //       iteração atual.
      const bool equations_converged = inner_eq_norm < tolerance && liquid_charge_is_neutral(state);
      const bool step_is_small = inner_var_norm < tolerance;
      const bool equations_improved = inner_eq_norm < current_norm_eq * 0.5;
      os << "[Equilibrio] outer=" << outer + 1
         << ", inner=" << inner + 1
         << ", ls_iters=" << attempted_line_search_iterations
         << ", accepted_step=" << (accepted_step ? 1 : 0)
         << ", applied_scale=" << applied_scale
         << ", norm_var_post=" << inner_var_norm
         << ", norm_eq_post=" << inner_eq_norm << '\n';
      evaluator.log_top_entries(equation_residuals,
        [&](std::size_t idx){ return evaluator.equation_label(idx); },
        "[Equilibrio] top_residuals_post_step:", 3);
      os.flush();
      if (equations_converged || (count_inner_iterations > 1 && step_is_small && equations_improved))
      {
        break;
      }

    }

    // Atualiza variáveis para o próximo loop externo
    for (auto i = 0; i < n_liq_vars; ++i) n_liq[i] = state[i];
    for (auto i = 0; i < n_vap_vars; ++i) n_vap[i] = state[n_liq_vars + i];
    for (auto i = 0; i < n_rxn; ++i) reaction_coordinates[i] = state[n_liq_vars + n_vap_vars + i];

    update_phase_mole_fractions(n_liq, x_liq);
    update_phase_mole_fractions(n_vap, y_vap);

    double norm_vars = 0.0;
    Vec<double> diff_state(n_total_vars, 0.0);
    for (auto i = 0; i < n_total_vars; ++i)
    {
      diff_state[i] = state[i] - prev_state[i];
    }
    norm_vars = norm(diff_state,2);
	    auto norm_eq = norm(equation_residuals,2);
      result.liquid_charge = charge_of_species_in_solver_order(components_Liq, n_liq);

	    std::cout << "IterExt " << outer + 1 << ", Nº iterInt: " << count_inner_iterations
	              << ": Norm(vars) = " << std::scientific << norm_vars
	              << ", Norm(eqs) = " << std::scientific << norm_eq << '\n';
      os << "[Equilibrio] resumo outer=" << outer + 1
         << ", inner_count=" << count_inner_iterations
         << ", norm_vars=" << std::scientific << norm_vars
         << ", norm_eq=" << norm_eq
         << ", liquid_charge=" << result.liquid_charge << '\n';
      os.flush();

    prev_state = state;

	    if (norm_vars < tolerance && norm_eq < tolerance && liquid_charge_is_neutral(state))
	    {
	      os << "[Equilibrio] Convergencia atingida em " << outer + 1 << " iteracoes externas.\n";
	      result.converged = true;
      result.outer_iterations = outer + 1;
      result.inner_iterations = count_inner_iterations;
      result.variable_norm = norm_vars;
      result.equation_norm = norm_eq;
	      return result;
	    }
  }

  os << "[Equilibrio] Nao convergiu apos " << max_outer_iterations << " iteracoes externas.\n";
  result.converged = false;
  result.outer_iterations = max_outer_iterations;
  result.inner_iterations = max_inner_iterations;
  result.variable_norm = norm(variable_residuals,2);
  result.equation_norm = norm(equation_residuals,2);
  result.liquid_charge = charge_of_species_in_solver_order(components_Liq, n_liq);
  return result;
}

// fim funções novas a partir de 1/12/2025

auto copy_component_parameters(const param &source, int source_index, param &destination, int destination_index) -> void
{
  copy_parameter_value(destination.m, destination_index, source.m, source_index);
  copy_parameter_value(destination.sigma, destination_index, source.sigma, source_index);
  copy_parameter_value(destination.epsilon, destination_index, source.epsilon, source_index);
  copy_parameter_value(destination.eassoc, destination_index, source.eassoc, source_index);
  copy_parameter_value(destination.kappa, destination_index, source.kappa, source_index);
  copy_parameter_value(destination.n_donor_sites, destination_index, source.n_donor_sites, source_index);
  copy_parameter_value(destination.n_accep_sites, destination_index, source.n_accep_sites, source_index);
  copy_parameter_value(destination.charge, destination_index, source.charge, source_index);
  copy_parameter_value(destination.dielec_const, destination_index, source.dielec_const, source_index);
}

auto read_kij_value(const param &parameters, int i, int j, int ncomp) -> double
{
  if (ncomp <= 0) return 0.0;
  auto expected_size = ncomp * ncomp;
  if (static_cast<int>(parameters.kij.size()) != expected_size) return 0.0;
  auto index = j + i * ncomp;
  if (index < 0 || index >= expected_size) return 0.0;
  return parameters.kij[index];
}

auto write_kij_value(param &parameters, int i, int j, int ncomp, double value) -> void
{
  if (ncomp <= 0) return;
  auto expected_size = ncomp * ncomp;
  if (static_cast<int>(parameters.kij.size()) != expected_size) return;
  auto index = j + i * ncomp;
  if (index < 0 || index >= expected_size) return;
  parameters.kij[index] = value;
}

auto has_temperature_dependent_sigma(const Vec<Pair<String, int>> &SigmaComponents, const String &name) -> bool
{
  for (const auto &component : SigmaComponents)
  {
    if (component.first == name) return true;
  }
  return false;
}  

auto has_temperature_dependent_sigma(const Vec<Pair<String, int>> &SigmaComponents) -> bool
{
  return !SigmaComponents.empty();
}


namespace {
EquilibriumDebugMonitor* g_equilibrium_debug_monitor = nullptr;
}

auto set_equilibrium_debug_monitor(EquilibriumDebugMonitor* monitor) -> void
{
  g_equilibrium_debug_monitor = monitor;
}

auto get_equilibrium_debug_monitor() -> EquilibriumDebugMonitor*
{
  return g_equilibrium_debug_monitor;
}

String strip_phase_suffix(const String &key)
{
  auto pos = key.find('(');
  return (pos == String::npos) ? key : key.substr(0, pos);
}

int find_component_index(const Vec<String> &components, const String &base_name)
{
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    if (strip_phase_suffix(components[i]) == base_name)
      return static_cast<int>(i);
  }
  return -1;
}

auto thermodynamic_consistency_check(
  double T,
  double P,
  const Vec<double>& lnK,
  const Vec<Vec<double>>& stoich_matrix,
  const Vec<double>& n_liq,
  const Vec<double>& n_vap,
  param& parameters_Liq,
  param& parameters_Vap,
  const Vec<Pair<String, int>>& SigmaComponents_Liq,
  const Vec<Pair<String, int>>& SigmaComponents_Vap,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String>& components_Liq,
  const Vec<String>& components_Vap,
  const Vec<double>& infinite_dilution_ln_fugacity,
  double lnphi_pure_water,
  int co2_index,
  int water_index) -> ThermodynamicConsistencyResult
{
  ThermodynamicConsistencyResult result{};
  result.lnQ_minus_lnK.assign(lnK.size(), 0.0);

  Vec<double> activities(n_liq.size(), 0.0);
  Vec<double> DactivitiesDn(n_liq.size() * n_liq.size(), 0.0);

  compute_liquid_activities(
    activities, DactivitiesDn, components_Liq, n_liq, false,
    lnphi_pure_water, infinite_dilution_ln_fugacity, co2_index, water_index,
    T, P, parameters_Liq, sigma_function_of_T, SigmaComponents_Liq,
    kij_function_of_T);

  auto safe_log = [](double value)
  {
    return std::log(std::max(value, 1e-30));
  };

  for (std::size_t rxn = 0; rxn < lnK.size() && rxn < stoich_matrix.size(); ++rxn)
  {
    double lnQ = 0.0;
    const auto& stoich_row = stoich_matrix[rxn];
    for (std::size_t sp = 0; sp < stoich_row.size() && sp < activities.size(); ++sp)
    {
      lnQ += stoich_row[sp] * safe_log(activities[sp]);
    }
    result.lnQ_minus_lnK[rxn] = lnQ - lnK[rxn];
  }

  Vec<double> ln_fug_liq(n_liq.size(), 0.0), ln_fug_vap(n_vap.size(), 0.0);
  Vec<double> dummy_dt, dummy_dp, dummy_dx, dummy_dn;

  calculate_fugCoeff_from_moles(
    /*flagPhase*/ 0, /*calculate_derivatives*/ false, n_liq, T, P,
    ln_fug_liq, dummy_dt, dummy_dp, dummy_dx, dummy_dn,
    parameters_Liq, sigma_function_of_T, SigmaComponents_Liq,
    kij_function_of_T, components_Liq);

  calculate_fugCoeff_from_moles(
    /*flagPhase*/ 1, /*calculate_derivatives*/ false, n_vap, T, P,
    ln_fug_vap, dummy_dt, dummy_dp, dummy_dx, dummy_dn,
    parameters_Vap, sigma_function_of_T, SigmaComponents_Vap,
    kij_function_of_T, components_Vap);

  auto compute_fraction = [](const Vec<double>& n, std::size_t idx)
  {
    double total = 0.0;
    for (double value : n) total += value;
    if (total <= 0.0 || idx >= n.size()) return 0.0;
    return n[idx] / total;
  };

  const int vap_water_idx = find_component_index(components_Vap, "H2O");
  const int vap_co2_idx = find_component_index(components_Vap, "CO2");

  auto make_ratio = [&](int liq_idx, int vap_idx) -> double
  {
    if (liq_idx < 0 || vap_idx < 0) return std::numeric_limits<double>::quiet_NaN();
    if (liq_idx >= static_cast<int>(n_liq.size()) || vap_idx >= static_cast<int>(n_vap.size()))
      return std::numeric_limits<double>::quiet_NaN();

    const double x_liq = compute_fraction(n_liq, static_cast<std::size_t>(liq_idx));
    const double y_vap = compute_fraction(n_vap, static_cast<std::size_t>(vap_idx));

    return safe_log(x_liq) + ln_fug_liq[liq_idx]
      - (safe_log(y_vap) + ln_fug_vap[vap_idx]);
  };

  result.water_ln_fugacity_ratio = make_ratio(water_index, vap_water_idx);
  result.co2_ln_fugacity_ratio = make_ratio(co2_index, vap_co2_idx);

  return result;
}

auto compute_pure_water_ln_fugacity(
  const Vec<String> &species_names_Liq,
  const param &parameters_Liq,
  double T,
  double P,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents_Liq,
  kij_as_func_of_T kij_function_of_T) -> double
{
  static const Vec<Pair<String, int>> empty_sigma_components{};

  if (species_names_Liq.empty())
    return std::numeric_limits<double>::quiet_NaN();

  auto water_index = find_component_index(species_names_Liq, "H2O");
  if (water_index < 0)
    return std::numeric_limits<double>::quiet_NaN();

  auto source_ncomp = static_cast<int>(parameters_Liq.m.size());
  if (source_ncomp == 0 || water_index >= source_ncomp)
    return std::numeric_limits<double>::quiet_NaN();

  param water_parameters;
  water_parameters.set_elements_size_assoc(1);
  copy_component_parameters(parameters_Liq, water_index, water_parameters, 0);

  auto destination_ncomp = static_cast<int>(water_parameters.m.size());
  auto kij_value = read_kij_value(parameters_Liq, water_index, water_index, source_ncomp);
  write_kij_value(water_parameters, 0, 0, destination_ncomp, kij_value);

  Vec<double> x{1.0};
  Vec<double> lnFug(1, 0.0);
  Vec<double> dlnFugDP(1, 0.0);
  Vec<double> dlnFugDT(1, 0.0);
  Vec<double> dlnFugDx(1, 0.0);

  Vec<String> components(1);
  components[0] = species_names_Liq[water_index];

  Vec<Pair<String, int>> sigma_components(1);
  bool use_sigma_components = sigma_function_of_T && has_temperature_dependent_sigma(SigmaComponents_Liq, components[0]);
  if (use_sigma_components)
    sigma_components[0] = {components[0], 0};

  const auto *sigma_reference = use_sigma_components ? &sigma_components : &empty_sigma_components;

  bool converge_density = true;
  getlnFugAndDerivfromTP(0, lnFug, dlnFugDP, dlnFugDT, dlnFugDx,
    T, P, x, water_parameters, true, false, converge_density,
    sigma_function_of_T, *sigma_reference, kij_function_of_T, components);

  if (!converge_density)
    return std::numeric_limits<double>::quiet_NaN();

  return lnFug[0];
}

auto compute_infinite_dilution_ln_fugacities(
  const Vec<String> &species_names_Liq,
  const param &parameters_Liq,
  double T,
  double P,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents_Liq,
  kij_as_func_of_T kij_function_of_T) -> Vec<double>
{
  static const Vec<Pair<String, int>> empty_sigma_components{};

  auto ncomp = static_cast<int>(species_names_Liq.size());
  Vec<double> ln_fugacity(ncomp, std::numeric_limits<double>::quiet_NaN());

  if (ncomp == 0)
    return ln_fugacity;

  auto water_index = find_component_index(species_names_Liq, "H2O");
  if (water_index < 0)
    return ln_fugacity;

  auto source_ncomp = static_cast<int>(parameters_Liq.m.size());
  if (source_ncomp == 0 || water_index >= source_ncomp)
    return ln_fugacity;

  param binary_parameters;
  binary_parameters.set_elements_size_ion(2);
  // Preserve the ionic model from the parent liquid package so that
  // infinite-dilution references are evaluated with the same electrolyte physics.
  binary_parameters.ionic_model = parameters_Liq.ionic_model;
  copy_component_parameters(parameters_Liq, water_index, binary_parameters, 0);

  auto destination_ncomp = static_cast<int>(binary_parameters.m.size());
  auto kij_water_water = read_kij_value(parameters_Liq, water_index, water_index, source_ncomp);
  write_kij_value(binary_parameters, 0, 0, destination_ncomp, kij_water_water);

  Vec<double> x(2);
  constexpr double x_solute = 1e-12;
  x[1] = x_solute;
  x[0] = 1.0 - x_solute;

  Vec<double> lnFug(2, 0.0);
  Vec<double> dlnFugDP(2, 0.0);
  Vec<double> dlnFugDT(2, 0.0);
  Vec<double> dlnFugDx(4, 0.0);

  Vec<String> components(2);
  components[0] = species_names_Liq[water_index];

  for (int idx = 0; idx < ncomp; ++idx)
  {
    if (idx == water_index) continue;

    copy_component_parameters(parameters_Liq, idx, binary_parameters, 1);

    auto kij_solute_solute = read_kij_value(parameters_Liq, idx, idx, source_ncomp);
    auto kij_water_solute = read_kij_value(parameters_Liq, water_index, idx, source_ncomp);
    auto kij_solute_water = read_kij_value(parameters_Liq, idx, water_index, source_ncomp);

    write_kij_value(binary_parameters, 1, 1, destination_ncomp, kij_solute_solute);
    write_kij_value(binary_parameters, 0, 1, destination_ncomp, kij_water_solute);
    write_kij_value(binary_parameters, 1, 0, destination_ncomp, kij_solute_water);

    components[1] = species_names_Liq[idx];

    Vec<Pair<String, int>> sigma_components_active;
    sigma_components_active.reserve(2);
    if (sigma_function_of_T && has_temperature_dependent_sigma(SigmaComponents_Liq, components[0]))
      sigma_components_active.push_back({components[0], 0});
    if (sigma_function_of_T && has_temperature_dependent_sigma(SigmaComponents_Liq, components[1]))
      sigma_components_active.push_back({components[1], 1});

    const auto *sigma_reference = (sigma_function_of_T && !sigma_components_active.empty()) ?
      &sigma_components_active : &empty_sigma_components;

    bool converge_density = true;
    getlnFugAndDerivfromTP(0, lnFug, dlnFugDP, dlnFugDT, dlnFugDx,
      T, P, x, binary_parameters, true, false, converge_density,
      sigma_function_of_T, *sigma_reference, kij_function_of_T, components);

    if (converge_density)
      ln_fugacity[idx] = lnFug[1];
  }

  return ln_fugacity;
}

// Restrições de igualdade: conservação de massa
void equality_constraints(unsigned m, double *result, unsigned n, const double *n_in,
  double *grad, void *data) 
{
  // m é o número de restrições, n é o número de variáveis
  auto *min_data = static_cast<MinimizationData*>(data);
  auto nEquiComp = min_data->species_names_Vap.size(); // Número de componentes em equilíbrio, ou seja, número de restrições de balanço de massa
  auto nIonicSpecies = min_data->species_names_Liq.size() - nEquiComp; // Número de espécies iônicas  
  auto nConstIons = 0;

  static const double waterMolarMass = 18.01528/1000.; // kg/mol

  // Balanço de massa água e co2 nas fases líquida e vapor
  auto idxResult = 0; // índice para o vetor de resultados
  for(auto i = 0; i < nEquiComp; i++)
  {
    result[idxResult++] = n_in[i] + n_in[i + nEquiComp] - min_data->n_total[i]
      - min_data->n_total[i + nEquiComp + nIonicSpecies];
  }

  // Restrições de quantidade de matéria para espécies iônicas
  if (min_data->has_electrolytes)
  {
    auto nmolWater = n_in[min_data->WaterIndex];
    nConstIons = (min_data->EsteqCoeff_ions[0] == min_data->EsteqCoeff_ions[1]) ? 1 : 2;
    for (auto i = 0; i < nConstIons; ++i)
    {
      auto nIon = min_data->EsteqCoeff_ions[i] * min_data->molality * nmolWater * waterMolarMass;
      result[idxResult++] = nIon - min_data->n_total[nEquiComp + i];
    }
  }


  // imprimir array results
  /*std::cout << "equality_constraints results: ";
  for (auto i = 0; i < m; ++i) std::cout << result[i] << " ";
  std::cout << std::endl;*/

  // Não preciso fazer balanço de cargas, pois os íons de mantém apenas na fase líquida

  // Calcular gradiente das restrições, se solicitado
  if(grad)
  {
    // Zerar matriz gradiente
    std::fill(grad, grad + m*n, 0.0);

    // d(ri)/d(n_liq_i) = 1 ; d(ri)/d(n_vap_i) = 1
    // variáveis => [0..nEquiComp-1]=liq ; [nEquiComp..2*nEquiComp-1]=vap
    for (auto i = 0; i < nEquiComp; ++i) 
    {
      grad[i*n + i]                 = 1.0;              // col n_liq_i
      grad[i*n + (i + nEquiComp)]   = 1.0;              // col n_vap_i
    }    

    // Derivadas das restrições iônicas em relação ao número de mols de água na fase líquida, com relação às outras variáveis independentes a derivada é nula
    for (auto i = 0; i < nConstIons; ++i)
    {
      grad[(nEquiComp + i)*n + min_data->WaterIndex] =
        min_data->EsteqCoeff_ions[i] * min_data->molality * waterMolarMass;
    }


    // imprimir matriz gradiente
    /*std::cout << "\nequality_constraints gradient:\n";
    for (auto i = 0; i < m; ++i) {
      for (auto j = 0; j < n; ++j) {
        std::cout << grad[i*n + j] << " ";
      }
      std::cout << std::endl;
    }*/

  }

}

// Função objetivo com gradiente analítico
double gibbs_objective(const Vec<double> &n, Vec<double> &grad, void *data) {
  auto *min_data = static_cast<MinimizationData*>(data);
  auto ncompLiq = min_data->ncomp_Liq; // Número de componentes na fase líquida
  auto ncompVap = min_data->ncomp_Vap; // Número de componentes na fase vapor
  auto ncompEqui = ncompVap;
  auto nIonicSpecies = min_data->species_names_Liq.size() - ncompEqui; // Número de espécies iônicas
  auto molality = min_data->molality; // Molalidade do sistema

  // n contém os números de moles dos componentes em equilíbrio

  static std::vector<double> rho_m;
  if (rho_m.size() != ncompEqui) rho_m.assign(ncompEqui, 1.e0);

  // Separar número de moles das fases líquida e vapor
  static Vec<double> n_liq, n_vap, x_liq, x_vap, mu_liq, mu_vap, dmu_i_liq_dnj, dmu_i_vap_dnj;
  static int nc0_Liq, nc0_Vap;
  if (nc0_Liq != ncompLiq)
  {
    nc0_Liq = ncompLiq; n_liq.resize(nc0_Liq); x_liq.resize(nc0_Liq); mu_liq.resize(nc0_Liq);
    dmu_i_liq_dnj.resize(nc0_Liq*nc0_Liq); 
  }
  if (nc0_Vap != ncompVap)
  {
    nc0_Vap = ncompVap; n_vap.resize(nc0_Vap); x_vap.resize(nc0_Vap); mu_vap.resize(nc0_Vap);
    dmu_i_vap_dnj.resize(nc0_Vap*nc0_Vap);
  }

  static double sum_liq, sum_vap;
  sum_liq = 0.0;
  sum_vap = 0.0;
  
  // Cálculo dos números de moles para fases líquida e vapor e a soma total do numero de moles destas fases
  std::fill(n_liq.begin(), n_liq.end(), 0.0);
  std::fill(n_vap.begin(), n_vap.end(), 0.0);
  for(auto i = 0; i < ncompEqui; i++)
  {
    n_liq[i] = n[i]; 
    sum_liq += n_liq[i];
    n_vap[i] = n[i + ncompEqui];
    sum_vap += n_vap[i];    
  }

  auto nmolWater = n[min_data->WaterIndex]; 
  static double waterMolarMass = 18.01528/1000.; // kg/mol  

  if (min_data->has_electrolytes) 
  {
    // componentes iônicos na fase líquida
    for(auto i = 0; i < nIonicSpecies; i++)
    {
      //n_liq[i + ncompEqui] = min_data->n_total[i + ncompEqui];
      n_liq[i + ncompEqui] = min_data->EsteqCoeff_ions[i] * molality * nmolWater * waterMolarMass;
      sum_liq += n_liq[i + ncompEqui];
    }
  }  

  // Cálculo das frações molares fase líquida e vapor
  for(auto i = 0; i < ncompLiq; i++) x_liq[i] = n_liq[i]/sum_liq;
  for(auto i = 0; i < ncompVap; i++) x_vap[i] = n_vap[i]/sum_vap;

  // The binary Gibbs–Duhem contraction vanishes on any mole basis. Use the fixed
  // liquid feed basis for both binary phases to preserve the SLSQP rounding path.
  double derivative_total_liq = sum_liq;
  double derivative_total_vap = sum_vap;
  if (!min_data->has_electrolytes && min_data->n_total.size() >= static_cast<std::size_t>(ncompEqui))
  {
    const double feed_liq_total = std::accumulate(min_data->n_total.begin(),
      min_data->n_total.begin() + ncompEqui, 0.0);
    if (std::isfinite(feed_liq_total) && feed_liq_total > 0.0)
      derivative_total_liq = derivative_total_vap = feed_liq_total;
  }

  // Calcular potenciais químicos absolutos para fase líquida e suas derivadas com relação
  // a número de mols
  calculate_absolute_chemical_potentials
  (
    mu_liq,
    dmu_i_liq_dnj,
    derivative_total_liq,
    0, // flag para fase líquida
    min_data->G_std_Liq,
    x_liq,
    ncompLiq,
    min_data->parameters_Liq,
    min_data->T,
    min_data->P,
    min_data->Pr,
    min_data->sigma_function_of_T,
    min_data->SigmaComponents_Liq,
    min_data->kij_function_of_T,
    min_data->species_names_Liq
  );

  // Calcular potenciais químicos absolutos para fase vapor e suas derivadas com relação
  // a número de mols
  calculate_absolute_chemical_potentials
  (
    mu_vap,
    dmu_i_vap_dnj,
    derivative_total_vap,
    1, // flag para fase vapor
    min_data->G_std_Vap,
    x_vap,
    ncompVap,
    min_data->parameters_Vap,
    min_data->T,
    min_data->P,
    min_data->Pr,
    min_data->sigma_function_of_T,
    min_data->SigmaComponents_Vap,
    min_data->kij_function_of_T,
    min_data->species_names_Vap
  );
  
  /*// início test potencial químico vindo da pcsaft
  result_T_P propsTPLiq, propsTPVap;
  pcsaftProp propsTrhoLiq, propsTrhoVap;
  auto convergeDensity = true;
  
  pcsaft_T_P(propsTPLiq, min_data->T, min_data->P, x_liq, min_data->parameters_Liq,min_data->sigma_function_of_T,min_data->SigmaComponents_Liq,min_data->kij_function_of_T,min_data->species_names_Liq);
  if (propsTPLiq.rho.empty())
  {
    convergeDensity = false;
    return 0.;
  }
  auto idxLiq = std::max_element(propsTPLiq.rho.begin(), propsTPLiq.rho.end()) - propsTPLiq.rho.begin();
  auto rhoLiq = propsTPLiq.rho[idxLiq];
  pcsaft_T_rho(propsTrhoLiq, min_data->T, rhoLiq, x_liq, min_data->parameters_Liq,min_data->sigma_function_of_T,min_data->SigmaComponents_Liq,min_data->kij_function_of_T,min_data->species_names_Liq);
  mu_liq = propsTrhoLiq.mu;

  pcsaft_T_P(propsTPVap, min_data->T, min_data->P, x_vap, min_data->parameters_Vap,min_data->sigma_function_of_T,min_data->SigmaComponents_Vap,min_data->kij_function_of_T,min_data->species_names_Vap);
  if (propsTPVap.rho.empty())
  {
    convergeDensity = false;
    return 0.;
  }
  auto idxVap = std::min_element(propsTPVap.rho.begin(), propsTPVap.rho.end()) - propsTPVap.rho.begin();
  auto rhoVap = propsTPVap.rho[idxVap];
  pcsaft_T_rho(propsTrhoVap, min_data->T, rhoVap, x_vap, min_data->parameters_Vap,min_data->sigma_function_of_T,min_data->SigmaComponents_Vap,min_data->kij_function_of_T,min_data->species_names_Vap);
  mu_vap = propsTrhoVap.mu;
  // fim test potencial químico vindo da pcsaft */


  // Calcular energia livre de Gibbs total
  auto G_total = 0.0;

  // Calcular G_total e gradientes

  /* -----  loop termodinâmico para fase líquida ----- */  
  for(auto i = 0; i < ncompLiq; i++)
  //for(auto i = 0; i < ncompEqui; i++)
    G_total += n_liq[i] * mu_liq[i];

  /* -----  loop termodinâmico para fase vapor ----- */  
  for(auto i = 0; i < ncompVap; i++)
    G_total += n_vap[i] * mu_vap[i];

  // --------- gradiente ----------
  if (!grad.empty()) 
  {
    // garantir tamanho
    assert(grad.size() == 2 * ncompEqui && "Error in gibbs_objective()\ngrad size did not meet the requirement of 2 * ncompEqui!");

    // fase líquida: variáveis voláteis
    for (auto j = 0; j < ncompEqui; ++j) 
    {
      auto dG = mu_liq[j];
      for (auto k = 0; k < ncompLiq; ++k) 
        dG += n_liq[k] * dmu_i_liq_dnj[k*ncompLiq + j]; // row=k, col=j

      // termo de cadeia se j == água (íons dependem de n_agua_liq)
      if (min_data->has_electrolytes && j == min_data->WaterIndex) 
      {
        for (auto q = 0; q < nIonicSpecies; ++q) 
        {
          auto idxIon = ncompEqui + q;
          auto dnIon_dnW = min_data->EsteqCoeff_ions[q] * molality * waterMolarMass;
          auto dGdIon = mu_liq[idxIon];
          //for (auto k = 0; k < ncompLiq; ++k) 
          //  dGdIon += n_liq[k] * dmu_i_liq_dnj[k*ncompLiq + idxIon];
          
          dG += dGdIon * dnIon_dnW;
        }
      }
      grad[j] = dG;
    }

    // fase vapor: variáveis voláteis
    for (auto j = 0; j < ncompVap; ++j) 
    {
      auto dG = mu_vap[j];
      for (auto k = 0; k < ncompVap; ++k) 
        dG += n_vap[k] * dmu_i_vap_dnj[k*ncompVap + j]; // row=k, col=j
      
      grad[j + ncompEqui] = dG;
    }
  }


  auto Gtotal0 = fabs(G_total);
  static Vec<double> r_i(ncompEqui,1.0), r_i0(ncompEqui,1.0);

  if (min_data->penalizeObjFunc) 
  {

    // ---------- penalização de massa por componente ---------- 
    for (auto i = 0; i < ncompEqui; ++i) 
    {
      auto scale = 1.0;
      // feed: [0..ncompLiq-1]=liq incl. íons ; [ncompLiq..ncompLiq+ncompVap-1]=vap
      r_i[i] = (n_liq[i] + n_vap[i] - min_data->n_total[i] - min_data->n_total[i + ncompLiq]) 
        / scale;

      // termo quadrático 
      G_total += rho_m[i] * r_i[i] * r_i[i];

      // gradiente: d/dn_liq = 2ρ r , idem para vapor 
      if (!grad.empty()) 
      {
        auto coeff = 2.0 * rho_m[i] * r_i[i] / scale;
        grad[i]    += coeff;
        grad[i+ncompEqui] += coeff;
      }

      // ajuste adaptativo de ρ_i 
      //if (std::fabs(r_i[i] - r_i0[i]) > 0.0)   rho_m[i] = std::min(rho_m[i] * 1.5, 1.e8);
      //else rho_m[i] = std::max(rho_m[i] * 0.8, 1.e0);
      //r_i0[i] = r_i[i]; 
    }
  }

  if (min_data->print_log) 
  {
    static int iter = 0;
    std::ofstream fout;
    fout << std::scientific << std::setprecision(4); 
    if (iter == 0) 
    {
      min_data->bestFobj = 1.e20; // valor inicial alto para comparação
      min_data->bestIter = -1; // iteração com o melhor valor da função objetivo      
      fout.open("print_log.txt", std::ios::out); // sobrescreve na primeira chamada
      fout << "iter\t";
      for (auto i = 0; i < ncompLiq; ++i) fout << "x_liq[" << i << "]\t";
      for (auto i = 0; i < ncompVap; ++i) fout << "x_vap[" << i << "]\t";
      fout << "obj\t\t\t";

      auto n_constraints = ncompEqui;
      if (min_data->has_electrolytes)
      {
        if (min_data->EsteqCoeff_ions[0] == min_data->EsteqCoeff_ions[1])
          n_constraints += 1; // balanço de massa e molalidade de um dos íons, a do outro é igual
        else
          n_constraints += 2; // balanço de massa e molalidade íons
      }      
      for (auto i = 0; i < n_constraints; ++i) fout << "restri[" << i << "]\t";
      fout << "\n";
      fout << iter << "\t\t";
      auto nvar = n.size();
      for (auto i = 0; i < ncompLiq; ++i) fout << x_liq[i] << "\t";
      for (auto i = 0; i < ncompVap; ++i) fout << x_vap[i] << "\t";

      // Calcule o valor da função objetivo (após o cálculo principal)
      fout << G_total << "\t";

      // Calcule as restrições
      static std::vector<double> restricoes;
      if (n_constraints > 0) {
          restricoes.resize(n_constraints, 0.0);
          equality_constraints(n_constraints, restricoes.data(), nvar, n.data(), nullptr, min_data);
          for (auto i = 0; i < n_constraints; ++i)
              fout << restricoes[i] << "\t";
      }
      fout << "\n";
      ++iter;
    }
    else 
    {
      auto interval_print = 10000 - 1; // frequência de impressão
      if (!(iter % interval_print == 0)) {++iter; return G_total;}

      if (G_total < min_data->bestFobj) 
      {
        min_data->bestFobj = G_total;
        min_data->bestIter = iter;
      }    

      fout.open("print_log.txt", std::ios::app); // anexa nas chamadas subsequentes
      fout << iter << "\t\t";
      auto nvar = n.size();
      for (auto i = 0; i < ncompLiq; ++i) fout << x_liq[i] << "\t";
      for (auto i = 0; i < ncompVap; ++i) fout << x_vap[i] << "\t";

      // Calcule o valor da função objetivo (após o cálculo principal)
      fout << G_total << "\t";

      // Calcule as restrições
      static std::vector<double> restricoes;
      auto n_constraints = ncompEqui;
      if (min_data->has_electrolytes)
      {
        if (min_data->EsteqCoeff_ions[0] == min_data->EsteqCoeff_ions[1])
          n_constraints += 1; // balanço de massa e molalidade de um dos íons, a do outro é igual
        else
          n_constraints += 2; // balanço de massa e molalidade íons
      }       
      if (n_constraints > 0) {
          restricoes.resize(n_constraints, 0.0);
          equality_constraints(n_constraints, restricoes.data(), nvar, n.data(), nullptr, min_data);
          for (auto i = 0; i < n_constraints; ++i)
              fout << restricoes[i] << "\t";
      }
      fout << "\n";
      ++iter;
      fout.close();
    }

  }

  return G_total;
}

auto calculate_absolute_chemical_potentials
(
  Vec<double> &mu_absolute,
  Vec<double> &dmu_i_dnj,
  double nmol, // number of moles in this phase
  int phaseFlag, // 0 for liquid, 1 for vapor
  Vec<double> &G_std, // standard Gibbs energy for each component
  Vec<double> &x,
  int ncomp,
  param &parameters,
  double T,
  double P,
  double Pr, // reference pressure in Pa, usually 1 bar = 1e5 Pa
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T, 
  const Vec<String> &components) -> void
{
  // Convert the composition derivatives using this call's phase total.
  const double N = std::max(nmol, 1e-30);
  bool convergeDensity = false;
  static int ncomp0;
  static Vec<double> lnFugCoeff, DlnFugCoeffDT, DlnFugCoeffDP, DlnFugCoeffDx;
  if (ncomp0 != ncomp)
  {  
    ncomp0 = ncomp;
    lnFugCoeff.resize(ncomp);
    DlnFugCoeffDT.resize(ncomp);
    DlnFugCoeffDP.resize(ncomp);
    DlnFugCoeffDx.resize(ncomp * ncomp);
  }

  getlnFugAndDerivfromTP(phaseFlag, lnFugCoeff, DlnFugCoeffDP, DlnFugCoeffDT, DlnFugCoeffDx, T, P, x, parameters,
    true, true, convergeDensity, sigma_function_of_T, SigmaComponents,
    kij_function_of_T, components);

  for (auto i = 0; i < ncomp; i++) 
  {    
    auto xi = std::max(x[i], 1e-30);
    mu_absolute[i] = std::log(xi) + lnFugCoeff[i];
    for (int j = 0; j < ncomp; ++j) {
      dmu_i_dnj[j + i*ncomp] = ((i==j ? 1.0 : 0.0) - xi) / (N * xi);
      for (int k = 0; k < ncomp; ++k) {
        double xk = std::max(x[k], 1e-30);
        dmu_i_dnj[j + i*ncomp] += (((k==j ? 1.0 : 0.0) - xk) * DlnFugCoeffDx[k + i*ncomp]) / N;
      }
    }
    
  }
    
}


// ---------------------------------------------------------------------------------------------
// Physical stopping policy of the Pabsch flash solvers (docs/pabsch-convergence-policy.md).
// A state is accepted when, with fresh EOS evaluations at that very state: the volatile
// isofugacity residuals are <= 1e-10, normalization/molality/stoichiometry closures are <= 1e-12,
// both density roots reproduce the pressure within 1e-9 and are mechanically stable (dP/drho > 0).
// The legacy composition-step norms are kept as diagnostics only.
// ---------------------------------------------------------------------------------------------
// Root of one phase: found, finite pressure error within tolerance and mechanically stable.
auto phase_root_is_valid(const PhaseRootQuality &root) noexcept -> bool
{
  return root.ok && std::isfinite(root.pressure_error) &&
         std::abs(root.pressure_error) <= phase_root_pressure_tolerance &&
         std::isfinite(root.density) && root.density > 0.0 && std::isfinite(root.pd) && root.pd > 0.0;
}

// Pabsch-specific tolerances for phase equilibrium and closure.
namespace
{
constexpr double pabsch_fugacity_tol = 1.e-10;
constexpr double pabsch_closure_tol = 1.e-12;
constexpr double pabsch_M_H2O = 0.01801528; // kg/mol

// Physical acceptance test of a salted-water + volatile state (x liquid, y vapor, lp/vp ln phi).
auto pabsch_physical_state(const Vec<double> &x, const Vec<double> &y, const Vec<double> &lp, const Vec<double> &vp,
  const PhaseRootQuality &root_liq, const PhaseRootQuality &root_vap, int h, int c, int cat, int an, int vh, int vc,
  double molality, const Vec<double> &nu) -> bool
{
  if (!phase_root_is_valid(root_liq) || !phase_root_is_valid(root_vap)) return false;

  // Fractions in [0,1] and their sums.
  double sum_x = 0.0, sum_y = 0.0;
  for (const auto &value : x)
  {
    if (!std::isfinite(value) || value < 0.0 || value > 1.0) return false;
    sum_x += value;
  }
  for (const auto &value : y)
  {
    if (!std::isfinite(value) || value < 0.0 || value > 1.0) return false;
    sum_y += value;
  }
  if (x[h] <= 0.0 || x[c] <= 0.0 || y[vh] <= 0.0 || y[vc] <= 0.0 || !std::isfinite(molality) || molality < 0.0 ||
      !(nu[0] > 0.0) || !(nu[1] > 0.0))
    return false;

  // Isofugacity of both volatiles at the current state.
  const auto res_h = std::log(x[h]) + lp[h] - std::log(y[vh]) - vp[vh];
  const auto res_c = std::log(x[c]) + lp[c] - std::log(y[vc]) - vp[vc];
  return std::isfinite(res_h) && std::isfinite(res_c) && std::abs(res_h) <= pabsch_fugacity_tol &&
         std::abs(res_c) <= pabsch_fugacity_tol && std::abs(sum_x - 1.0) <= pabsch_closure_tol &&
         std::abs(sum_y - 1.0) <= pabsch_closure_tol && std::abs(nu[1] * x[cat] - nu[0] * x[an]) <= pabsch_closure_tol &&
         std::abs(x[cat] - nu[0] * molality * pabsch_M_H2O * x[h]) <= pabsch_closure_tol &&
         std::abs(x[an] - nu[1] * molality * pabsch_M_H2O * x[h]) <= pabsch_closure_tol;
}

// Diagnostic lines are only produced when the regression checkers request them.
inline auto pabsch_diagnostics_enabled() -> bool
{
  static const bool enabled = std::getenv("PCSAFT_PABSCH_DIAGNOSTICS") != nullptr;
  return enabled;
}

// Re-evaluate the returned state independently of the solver iteration and print the diagnostics
// PABSCH_FUG (residuals) and PABSCH_PHYS (stop status and root quality) for the checkers.
void pabsch_print_final_state(double T, double P, const Vec<double> &x, const Vec<double> &y, param &parameters_Liq,
  param &parameters_Vap, const Vec<Pair<String, int>> &SigmaComponents_Liq, const Vec<String> &components_Liq,
  const Vec<Pair<String, int>> &SigmaComponents_Vap, const Vec<String> &components_Vap,
  pcsaft_par_as_func_of_T sigma_function_of_T, kij_as_func_of_T kij_function_of_T, int h, int c, int cat, int an,
  int vh, int vc, double molality, const Vec<double> &nu, double tol, bool physical_stop, bool legacy_step,
  double count, double max_iter)
{
  auto check_x = x;
  auto check_y = y;
  auto check_pl = parameters_Liq;
  auto check_pv = parameters_Vap;
  Vec<double> lp, vp, ldp, ldt, ldx, vdp, vdt, vdx;
  bool liquid_root = false, vapor_root = false;
  PhaseRootQuality root_liq, root_vap;
  getlnFugAndDerivfromTP(0, lp, ldp, ldt, ldx, T, P, check_x, check_pl, true, false, liquid_root, sigma_function_of_T,
                         SigmaComponents_Liq, kij_function_of_T, components_Liq, &root_liq);
  getlnFugAndDerivfromTP(1, vp, vdp, vdt, vdx, T, P, check_y, check_pv, true, false, vapor_root, sigma_function_of_T,
                         SigmaComponents_Vap, kij_function_of_T, components_Vap, &root_vap);
  double sum_x = 0.0, sum_y = 0.0;
  for (const auto &value : x) sum_x += value;
  for (const auto &value : y) sum_y += value;
  const auto final_pass = pabsch_physical_state(x, y, lp, vp, root_liq, root_vap, h, c, cat, an, vh, vc, molality, nu);
  std::ostringstream line;
  line << std::scientific << std::setprecision(17) << "PABSCH_FUG " << liquid_root << ' ' << vapor_root << ' ' << tol
       << ' ' << std::log(x[h]) + lp[h] - std::log(y[vh]) - vp[vh] << ' '
       << std::log(x[c]) + lp[c] - std::log(y[vc]) - vp[vc] << ' ' << sum_x - 1.0 << ' ' << sum_y - 1.0 << ' '
       << x[cat] - nu[0] * molality * x[h] * pabsch_M_H2O << ' ' << x[an] - nu[1] * molality * x[h] * pabsch_M_H2O
       << '\n'
       << "PABSCH_PHYS " << physical_stop << ' ' << legacy_step << ' ' << final_pass << ' ' << count << ' ' << max_iter
       << ' ' << root_liq.ok << ' ' << root_vap.ok << ' ' << root_liq.pressure_error << ' ' << root_vap.pressure_error
       << ' ' << root_liq.density << ' ' << root_vap.density << ' ' << root_liq.pd << ' ' << root_vap.pd << ' '
       << nu[1] * x[cat] - nu[0] * x[an] << '\n';
  std::cout << line.str();
}
} // namespace

auto equilibrium_H2O_otherVolatileComponent_and_electrolytes3(double T, double P, 
  double molality, int nMaxIter, double tol, Vec<double> &x, Vec<double> &y,
  param &parameters_Liq, param &parameters_Vap, Vec<int> &liq_indx, Vec<int> &vap_indx,
  Vec<double> &ElecEstechiCoeff, 
  const Vec<Pair<String, int>> &SigmaComponents_Liq, 
  const Vec<String> &components_Liq,const int &ncomp_Liq,
  const Vec<Pair<String, int>> &SigmaComponents_Vap,
  const Vec<String> &components_Vap,const int &ncomp_Vap,
  pcsaft_par_as_func_of_T sigma_function_of_T,kij_as_func_of_T kij_function_of_T,
  const bool &verbose) -> void
{
  std::cout << "\nP = " << P/1.e5 << " bar, T = " << T << " K, molality = " << molality << std::endl;

  static bool convergeDensity;  
  static int ncomp_Liq0, ncomp_Vap0;
  static Vec<double> ln_fug_coeff_Liq, DlnFugDT_Liq, DlnFugDP_Liq, DlnFugDx_Liq,
    ln_fug_coeff_Vap, DlnFugDT_Vap, DlnFugDP_Vap, DlnFugDx_Vap;
  if (ncomp_Liq0 != ncomp_Liq)
  {  
    ncomp_Liq0 = ncomp_Liq;
    ln_fug_coeff_Liq.resize(ncomp_Liq);
    DlnFugDT_Liq.resize(ncomp_Liq);
    DlnFugDP_Liq.resize(ncomp_Liq);
    DlnFugDx_Liq.resize(ncomp_Liq * ncomp_Liq);
  }
  if (ncomp_Vap0 != ncomp_Vap)
  {
    ncomp_Vap0 = ncomp_Vap;
    ln_fug_coeff_Vap.resize(ncomp_Vap);
    DlnFugDT_Vap.resize(ncomp_Vap);
    DlnFugDP_Vap.resize(ncomp_Vap);
    DlnFugDx_Vap.resize(ncomp_Vap * ncomp_Vap);
  }

  auto M_H2O = 18.01528/1000.; // kg/mol

  // Vector of independent variables 
  // molar fraction of xCO2,xH2O,x_cation,x_anion,yCO2,yH2O -> In this order
  auto idxCO2_L = liq_indx[0];
  auto idxH2O_L = liq_indx[1];
  auto idxCation_L = liq_indx[2];
  auto idxAnion_L = liq_indx[3];
  auto idxCO2_V = vap_indx[0];
  auto idxH2O_V = vap_indx[1];
  auto xco2 = x[idxCO2_L]; // xCO2
  auto xh2o = x[idxH2O_L]; // xH2O
  auto xcat = x[idxCation_L]; // x_cation
  auto xani = x[idxAnion_L]; // x_anion
  auto yco2 = y[idxCO2_V]; // yCO2
  auto yh2o = y[idxH2O_V]; // yH2O

  auto count = 0.;
  static double ln_xh2o_aux,Kh2o,Kco2,ln_xh2o,aux,F,dKco2dxh2o,dKh2odxh2o,dFdln_xh2o,
    delta;
  ln_xh2o_aux = ln_xh2o = log(xh2o);
  auto xh2o_aux = xh2o;
  auto xco2_aux = xco2;
  auto xcat_aux = xcat;
  auto xani_aux = xani;
  auto yco2_aux = yco2;
  auto yh2o_aux = yh2o;
  static double err2;
  auto tol2 = tol*tol; // tolerance squared
  // Root quality of the last EOS evaluation of each phase, and the physical stop flag.
  PhaseRootQuality root_Liq, root_Vap;
  bool physical_stop = false;
  do
  {
    // Newton displacement
    getlnFugAndDerivfromTP(1, ln_fug_coeff_Vap, DlnFugDP_Vap, DlnFugDT_Vap, DlnFugDx_Vap, T, P, y, parameters_Vap, true, true, convergeDensity,sigma_function_of_T,SigmaComponents_Vap,kij_function_of_T,components_Vap,&root_Vap);
    getlnFugAndDerivfromTP(0, ln_fug_coeff_Liq, DlnFugDP_Liq, DlnFugDT_Liq, DlnFugDx_Liq, T, P, x, parameters_Liq, true, true, convergeDensity,sigma_function_of_T,SigmaComponents_Liq,kij_function_of_T,components_Liq,&root_Liq);

    // Stop on the physical equations evaluated at the current state, not on a small composition change.
    if (count > 0 && pabsch_physical_state(x, y, ln_fug_coeff_Liq, ln_fug_coeff_Vap, root_Liq, root_Vap,
          idxH2O_L, idxCO2_L, idxCation_L, idxAnion_L, idxH2O_V, idxCO2_V, molality, ElecEstechiCoeff))
    {
      physical_stop = true;
      break;
    }

    Kh2o = exp(ln_fug_coeff_Liq[idxH2O_L] - ln_fug_coeff_Vap[idxH2O_V]); // fugacity coefficient of H2O
    Kco2 = exp(ln_fug_coeff_Liq[idxCO2_L] - ln_fug_coeff_Vap[idxCO2_V]); // fugacity coefficient of CO2
    aux = Kco2-Kh2o+Kco2*molality*M_H2O*(ElecEstechiCoeff[0]+ElecEstechiCoeff[1]);
    //F = ln_xh2o + log(aux) - log(Kco2-1.);
    F = xh2o*aux - Kco2 + 1.;
    dKco2dxh2o = Kco2*DlnFugDx_Liq[idxH2O_L + ncomp_Liq * idxCO2_L];
    dKh2odxh2o = Kh2o*DlnFugDx_Liq[idxH2O_L + ncomp_Liq * idxH2O_L];
    //dFdln_xh2o = xh2o*aux+xh2o*xh2o*(dKco2dxh2o*(1.+ElecEstechiCoeff[0]*
    //  molality*M_H2O+ElecEstechiCoeff[1]*molality*M_H2O)-dKh2odxh2o)-
    //  xh2o*dKco2dxh2o;
    auto dFdxh2o = aux+xh2o*(dKco2dxh2o*(1.+ElecEstechiCoeff[0]*
      molality*M_H2O+ElecEstechiCoeff[1]*molality*M_H2O)-dKh2odxh2o)-dKco2dxh2o;    
    //delta = F / dFdln_xh2o;  
    //ln_xh2o = ln_xh2o_aux - delta;
    delta = F / dFdxh2o;  
    xh2o = xh2o_aux - delta;

    // updating molar fractions 
    //xh2o = x[idxH2O_L] = exp(ln_xh2o);
    x[idxH2O_L] = xh2o;
    xcat = x[idxCation_L] = ElecEstechiCoeff[0]*molality*xh2o*M_H2O;
    xani = x[idxAnion_L] = ElecEstechiCoeff[1]*molality*xh2o*M_H2O;
    yh2o = y[idxH2O_V] = Kh2o*xh2o;
    xco2 = x[idxCO2_L] = (1.-yh2o)/Kco2;
    yco2 = y[idxCO2_V] = Kco2*xco2; 

    err2 = (xh2o - xh2o_aux)*(xh2o - xh2o_aux) + (xco2 - xco2_aux)*(xco2 - xco2_aux) + 
      (xcat - xcat_aux)*(xcat - xcat_aux) + (xani - xani_aux)*(xani - xani_aux) + 
      (yh2o - yh2o_aux)*(yh2o - yh2o_aux) + (yco2 - yco2_aux)*(yco2 - yco2_aux);

    //ln_xh2o_aux = ln_xh2o;
    xh2o_aux = xh2o;
    xco2_aux = xco2;
    xcat_aux = xcat;
    xani_aux = xani;
    yh2o_aux = yh2o;
    yco2_aux = yco2;
    count++;
   
  //}while ((count < nMaxIter) && (abs(delta) > tol)); //while ((count < nMaxIter) && (abs(delta) > tol));
  //std::cout << xco2 << "\t\t" << delta << "\t\t" << count << std::endl;
  }while (count < nMaxIter);
  // The legacy squared-change criterion is reported as a diagnostic only.
  const bool legacy_step = std::isfinite(err2) && err2 <= tol2;
  std::cout << xco2 << "\t\t" << err2 << "\t\t" << count << std::endl;
  // Final-state diagnostics for the regression checkers (guarded by PCSAFT_PABSCH_DIAGNOSTICS).
  if (pabsch_diagnostics_enabled())
    pabsch_print_final_state(T, P, x, y, parameters_Liq, parameters_Vap, SigmaComponents_Liq, components_Liq,
      SigmaComponents_Vap, components_Vap, sigma_function_of_T, kij_function_of_T, idxH2O_L, idxCO2_L, idxCation_L,
      idxAnion_L, idxH2O_V, idxCO2_V, molality, ElecEstechiCoeff, tol, physical_stop, legacy_step, count, nMaxIter);
  //std::cout << std::setprecision(16) << std::scientific << P/1.e5 << "  " << T << "  " << molality << "  " << xh2o << "  " << xco2 << "  " << xani << "  " << xcat << "  " << xh2o << "  " << xco2 << "  " << err2 << "  " << count << std::endl;


  /*bool testP_equals_0, testP_infty;
  auto count = 0, max_ite = 50;
  tol = tol*tol*1000; // max tolerance reaching the machine precision
  auto a = -230., b = -1.e-16; // -230 < ln(xH2O) < -1e-16 -->>  1e-100 < xH2O < 1.0 
  double drho, fprime_c, rho_new;

  auto ln_xh2o = a;
  auto xh2o = exp(ln_xh2o);
  auto xA = ElecEstechiCoeff[0] * molality * xh2o * M_H2O; // x_cation
  auto xB = ElecEstechiCoeff[1] * molality * xh2o * M_H2O; // x_anion
  auto xco2 = 1.0 - xh2o - xA - xB; 
  auto yh2o = 1.e-100; // tends to -> 0
  auto yco2 = 1.0 - yh2o; // tends to -> 1
  x[idxCO2_L] = xco2;
  x[idxH2O_L] = xh2o;
  x[idxCation_L] = xA;
  x[idxAnion_L] = xB;
  y[idxCO2_V] = yco2;
  y[idxH2O_V] = yh2o;
  getlnFugAndDerivfromTP(1, ln_fug_coeff_Vap, DlnFugDP_Vap, DlnFugDT_Vap, DlnFugDx_Vap, T, P, y, parameters_Vap, true, true, convergeDensity,sigma_function_of_T,SigmaComponents_Vap,kij_function_of_T,components_Vap);
  getlnFugAndDerivfromTP(0, ln_fug_coeff_Liq, DlnFugDP_Liq, DlnFugDT_Liq, DlnFugDx_Liq, T, P, x, parameters_Liq, true, true, convergeDensity,sigma_function_of_T,SigmaComponents_Liq,kij_function_of_T,components_Liq);
  auto Kh2o = exp(ln_fug_coeff_Liq[idxH2O_L] - ln_fug_coeff_Vap[idxH2O_V]); // fugacity coefficient of H2O
  auto Kco2 = exp(ln_fug_coeff_Liq[idxCO2_L] - ln_fug_coeff_Vap[idxCO2_V]); // fugacity coefficient of CO2    
  auto fa = ln_xh2o + log(Kco2-Kh2o+Kco2*ElecEstechiCoeff[0]*molality*M_H2O
    + Kco2*ElecEstechiCoeff[1]*molality*M_H2O) - log(Kco2-1);*/
  
    /*
  auto fa = thermoProps.P/P - 1.;

  pcsaft_T_rho(thermoProps,T,rho_b,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  auto fb = thermoProps.P/P - 1.;

  rho_c = (rho_a+rho_b)/2.;
  pcsaft_T_rho(thermoProps,T,rho_c,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  auto fc = thermoProps.P/P - 1.;  
  
  do 
  { 
    pcsaft_T_rho(thermoProps,T,rho_c,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    fprime_c = thermoProps.PD/P;  

    if(abs(fprime_c) > 1.e-16)
    {
      drho = -fc/fprime_c; 
      rho_new = rho_c+drho;
    } 

    bissection(rho_c,rho_a,rho_b,rho_new,fa,fb,fc);

    pcsaft_T_rho(thermoProps,T,rho_c,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components); 
    fc = thermoProps.P/P - 1.;

    testP_equals_0 = (std::abs(thermoProps.P) < 1.e-10); 
    testP_infty = (std::abs(thermoProps.P) > 1.e10); 

    count++;
  }  
  //while ((count < max_ite) && (abs(fc) > tol_new_bissec) && (abs(drho/rho_c) > tol));
  while ((!testP_infty) && (!testP_equals_0) && (count < max_ite) && (abs(fc) > tol_new_bissec) && (abs(drho/rho_c) > tol));

  if (abs(fc) < tol_new_bissec) return;
  if ((abs(drho/rho_c) < tol) || (testP_equals_0) || (testP_infty))
  {
    auto& log = density_log_stream();
    log << "\nT = " << T << " K, P = " << P << " Pa\n";
    log << "Density between " << a << " mol/m³ and " << b << " mol/m³\n";
    log << "Algorithm reached the maximum machine precision without matching convergence (fc = Pcalc/Psystem - 1 = " << tol_new_bissec << ")\n";
    log << "fc = "<< fc << '\n';
    log << "fc' = " << fprime_c << '\n';
    log << "rho (density, mol/m³) = " << rho_c << '\n';
    log << "drho (mol/m³) = " << drho << '\n';
    log << "drho/rho = " << drho/rho_c << '\n';
    log << "dbl_epsilon(machine)*1000 = " << tol << '\n';
    log << "Nº iterations = " << count << "\n\n";
    return;
  }

  auto& log = density_log_stream();
  log << "\nT = " << T << " K\n";
  log << "Density between " << a << " mol/m³ and " << b << " mol/m³\n";
  log << "Newton's method failed calculating density for Pcalc/Psystem - 1 = 0\n";
  log << "fc = "<< fc << '\n';
  log << "fc' = " << fprime_c << '\n';
  log << "rho (density, mol/m³) = " << rho_c << '\n';
  log << "drho (mol/m³) = " << drho << '\n';
  log << "drho/rho = " << drho/rho_c << '\n';
  log << "dbl_epsilon(machine)*1000 = " << tol << '\n';
  log << "Nº iterations = " << count << '\n';
  */


 
}

auto equilibrium_H2O_otherVolatileComponent_and_electrolytes2(double T, double P, 
  double molality, int nMaxIter, double tol, Vec<double> &x, Vec<double> &y,
  param &parameters_Liq, param &parameters_Vap, Vec<int> &liq_indx, Vec<int> &vap_indx,
  Vec<double> &ElecEstechiCoeff, 
  const Vec<Pair<String, int>> &SigmaComponents_Liq, 
  const Vec<String> &components_Liq,const int &ncomp_Liq,
  const Vec<Pair<String, int>> &SigmaComponents_Vap, 
  const Vec<String> &components_Vap,const int &ncomp_Vap,
  pcsaft_par_as_func_of_T sigma_function_of_T,kij_as_func_of_T kij_function_of_T,
  const bool &verbose) -> void
{
  std::cout << "\nP = " << P/1.e5 << " bar, T = " << T << " K, molality = " << molality << std::endl;

  static bool convergeDensity;  
  static int ncomp_Liq0, ncomp_Vap0;
  static Vec<double> ln_fug_coeff_Liq, DlnFugDT_Liq, DlnFugDP_Liq, DlnFugDx_Liq,
    ln_fug_coeff_Vap, DlnFugDT_Vap, DlnFugDP_Vap, DlnFugDx_Vap;
  if (ncomp_Liq0 != ncomp_Liq)
  {  
    ncomp_Liq0 = ncomp_Liq;
    ln_fug_coeff_Liq.resize(ncomp_Liq);
    DlnFugDT_Liq.resize(ncomp_Liq);
    DlnFugDP_Liq.resize(ncomp_Liq);
    DlnFugDx_Liq.resize(ncomp_Liq * ncomp_Liq);
  }
  if (ncomp_Vap0 != ncomp_Vap)
  {
    ncomp_Vap0 = ncomp_Vap;
    ln_fug_coeff_Vap.resize(ncomp_Vap);
    DlnFugDT_Vap.resize(ncomp_Vap);
    DlnFugDP_Vap.resize(ncomp_Vap);
    DlnFugDx_Vap.resize(ncomp_Vap * ncomp_Vap);
  }

  auto MM_H2O = 18.01528/1000.; // kg/mol
  static double aux;
  static Vec<int> idxLU(6);

  // Vector of independent variables 
  // molar fraction of xCO2,xH2O,x_cation,x_anion,yCO2,yH2O -> In this order
  static Vec<double> deltaX(6),X(6);
  auto idxCO2_L = liq_indx[0];
  auto idxH2O_L = liq_indx[1];
  auto idxCation_L = liq_indx[2];
  auto idxAnion_L = liq_indx[3];
  auto idxCO2_V = vap_indx[0];
  auto idxH2O_V = vap_indx[1];
  X[0] = x[idxCO2_L]; // xCO2
  X[1] = x[idxH2O_L]; // xH2O
  X[2] = x[idxCation_L]; // x_cation
  X[3] = x[idxAnion_L]; // x_anion
  X[4] = y[idxCO2_V]; // yCO2
  X[5] = y[idxH2O_V]; // yH2O

  // Vector of dependent variables   
  static Vec<double> F(6),dFdX(6*6);
  
  // Solving Newton's method
  auto count = 0;
  for (auto i = 0; i < nMaxIter; i++)
  {
    getlnFugAndDerivfromTP(1, ln_fug_coeff_Vap, DlnFugDP_Vap, DlnFugDT_Vap, DlnFugDx_Vap, T, P, y, parameters_Vap, true, true, convergeDensity,sigma_function_of_T,SigmaComponents_Vap,kij_function_of_T,components_Vap);
    getlnFugAndDerivfromTP(0, ln_fug_coeff_Liq, DlnFugDP_Liq, DlnFugDT_Liq, DlnFugDx_Liq, T, P, x, parameters_Liq, true, true, convergeDensity,sigma_function_of_T,SigmaComponents_Liq,kij_function_of_T,components_Liq);
    
    auto phiL_H20 = exp(ln_fug_coeff_Liq[idxH2O_L]);
    auto phiL_CO2 = exp(ln_fug_coeff_Liq[idxCO2_L]);
    auto phiV_H20 = exp(ln_fug_coeff_Vap[idxH2O_V]);
    auto phiV_CO2 = exp(ln_fug_coeff_Vap[idxCO2_V]);

    F[0] = X[1] * phiL_H20 - X[5] * phiV_H20; // H2O equilibrium
    F[1] = X[0] * phiL_CO2 - X[4] * phiV_CO2; // xCO2 equilibrium
    //F[0] = log(X[1]) + ln_fug_coeff_Liq[idxH2O_L] - log(X[5]) - ln_fug_coeff_Vap[idxH2O_V]; // H2O equilibrium
    //F[1] = log(X[0]) + ln_fug_coeff_Liq[idxCO2_L] - log(X[4]) - ln_fug_coeff_Vap[idxCO2_V];; // xCO2 equilibrium
    F[2] = X[2] - ElecEstechiCoeff[0] * molality * X[1] * MM_H2O; // definition of cation molality
    F[3] = X[3] - ElecEstechiCoeff[1] * molality * X[1] * MM_H2O; // definition of anion molality
    F[4] = X[0] + X[1] + X[2] + X[3] - 1.; // sum of liquid phase molar fractions
    F[5] = X[4] + X[5] - 1.; // sum of vapor phase molar fractions

    // Jacobian matrix
    // The DlnFugDx are FUGACITY COEFFICIENTS, not fugacity
    auto dphiH20Liq_dxCO2 = DlnFugDx_Liq[idxCO2_L + idxH2O_L * ncomp_Liq]*phiL_H20;
    auto dphiH20Liq_dxH2O = DlnFugDx_Liq[idxH2O_L + idxH2O_L * ncomp_Liq]*phiL_H20;
    auto dphiH20Liq_dxCation = DlnFugDx_Liq[idxCation_L + idxH2O_L * ncomp_Liq]*phiL_H20;
    auto dphiH20Liq_dxAnion = DlnFugDx_Liq[idxAnion_L + idxH2O_L * ncomp_Liq]*phiL_H20;
    auto dphiH20Vap_dyCO2 = DlnFugDx_Vap[idxCO2_V + idxH2O_V * ncomp_Vap]*phiV_H20;
    auto dphiH20Vap_dyH2O = DlnFugDx_Vap[idxH2O_V + idxH2O_V * ncomp_Vap]*phiV_H20;
    auto dphiCO2Liq_dxCO2 = DlnFugDx_Liq[idxCO2_L + idxCO2_L * ncomp_Liq]*phiL_CO2;
    auto dphiCO2Liq_dxH2O = DlnFugDx_Liq[idxH2O_L + idxCO2_L * ncomp_Liq]*phiL_CO2;
    auto dphiCO2Liq_dxCation = DlnFugDx_Liq[idxCation_L + idxCO2_L * ncomp_Liq]*phiL_CO2;
    auto dphiCO2Liq_dxAnion = DlnFugDx_Liq[idxAnion_L + idxCO2_L * ncomp_Liq]*phiL_CO2;
    auto dphiCO2Vap_dyCO2 = DlnFugDx_Vap[idxCO2_V + idxCO2_V * ncomp_Vap]*phiV_CO2;
    auto dphiCO2Vap_dyH2O = DlnFugDx_Vap[idxH2O_V + idxCO2_V * ncomp_Vap]*phiV_CO2;

    // Derivatives of F1
    dFdX[0] = X[1] * dphiH20Liq_dxCO2;
    dFdX[1] = phiL_H20 + X[1] * dphiH20Liq_dxH2O;
    dFdX[2] = X[1] * dphiH20Liq_dxCation;
    dFdX[3] = X[1] * dphiH20Liq_dxAnion;
    dFdX[4] = - X[5] * dphiH20Vap_dyCO2;
    dFdX[5] = - phiV_H20 - X[5] * dphiH20Vap_dyH2O;
    /*dFdX[0] = DlnFugDx_Liq[idxCO2_L + idxH2O_L * ncomp_Liq];
    dFdX[1] = 1./X[1] + DlnFugDx_Liq[idxH2O_L + idxH2O_L * ncomp_Liq];
    dFdX[2] = DlnFugDx_Liq[idxCation_L + idxH2O_L * ncomp_Liq];
    dFdX[3] = DlnFugDx_Liq[idxAnion_L + idxH2O_L * ncomp_Liq];
    dFdX[4] = - DlnFugDx_Vap[idxCO2_V + idxH2O_V * ncomp_Vap];
    dFdX[5] = - 1./X[5] - DlnFugDx_Vap[idxH2O_V + idxH2O_V * ncomp_Vap];*/

    // Derivatives of F2
    dFdX[6] = phiL_CO2 + X[0] * dphiCO2Liq_dxCO2;
    dFdX[7] = X[0] * dphiCO2Liq_dxH2O;
    dFdX[8] = X[0] * dphiCO2Liq_dxCation;
    dFdX[9] = X[0] * dphiCO2Liq_dxAnion;
    dFdX[10] = -phiV_CO2 - X[4] * dphiCO2Vap_dyCO2;
    dFdX[11] = -X[4] * dphiCO2Vap_dyH2O;    
    /*dFdX[6] = 1./X[0] + DlnFugDx_Liq[idxCO2_L + idxCO2_L * ncomp_Liq];
    dFdX[7] = DlnFugDx_Liq[idxH2O_L + idxCO2_L * ncomp_Liq];
    dFdX[8] = DlnFugDx_Liq[idxCation_L + idxCO2_L * ncomp_Liq];
    dFdX[9] = DlnFugDx_Liq[idxAnion_L + idxCO2_L * ncomp_Liq];
    dFdX[10] = - 1./X[4] - DlnFugDx_Vap[idxCO2_V + idxCO2_V * ncomp_Vap];
    dFdX[11] = - DlnFugDx_Vap[idxH2O_V + idxCO2_V * ncomp_Vap];*/

    // Derivatives of F3
    dFdX[12] = 0.;
    dFdX[13] = -ElecEstechiCoeff[0] * molality * MM_H2O;
    dFdX[14] = 1.;
    dFdX[15] = 0.;
    dFdX[16] = 0.;
    dFdX[17] = 0.;

    // Derivatives of F4
    dFdX[18] = 0.;
    dFdX[19] = -ElecEstechiCoeff[1] * molality * MM_H2O;
    dFdX[20] = 0.;
    dFdX[21] = 1.;
    dFdX[22] = 0.;
    dFdX[23] = 0.;

    // Derivatives of F5
    dFdX[24] = 1.;
    dFdX[25] = 1.;
    dFdX[26] = 1.;
    dFdX[27] = 1.;
    dFdX[28] = 0.;
    dFdX[29] = 0.;

    // Derivatives of F6
    dFdX[30] = 0.;
    dFdX[31] = 0.;
    dFdX[32] = 0.;
    dFdX[33] = 0.;
    dFdX[34] = 1.;
    dFdX[35] = 1.;

    // Newton update
    // LU decomposition and Back Substitution to solve the linear system:
    // dFdX * deltaX = -F
    for (auto j = 0; j < 6; j++) deltaX[j] = F[j];
    //for (auto j = 0; j < 6; j++) deltaX[j] = (j > 1 && count > 10) ? F[j]*1.e1 : F[j]; // to avoid numerical problems
    ludcmp(dFdX, 6, idxLU, aux);
    lubksb(dFdX, 6, idxLU, deltaX);
    for (auto j = 0; j < 6; j++) X[j] -= deltaX[j];
    //for (auto j = 0; j < 6; j++) X[j] -= (j > 1 && count > 10) ? 
    //  deltaX[j]*1.e1 : deltaX[j]; // to avoid numerical problems

    x[idxCO2_L] = X[0]; // xCO2
    x[idxH2O_L] = X[1]; // xH2O
    x[idxCation_L] = X[2]; // x_cation
    x[idxAnion_L] = X[3]; // x_anion
    y[idxCO2_V] = X[4]; // yCO2
    y[idxH2O_V] = X[5]; // yH2O

    /*// normalize x
    auto sum = 0.;
    for (auto j = 0; j < ncomp_Liq; j++) sum += x[j];
    for (auto j = 0; j < ncomp_Liq; j++) x[j] /= sum;

    // normalize y
    sum = 0.;
    for (auto j = 0; j < ncomp_Vap; j++) sum += y[j];
    for (auto j = 0; j < ncomp_Vap; j++) y[j] /= sum;*/

    //  Check for convergence
    //if (norm(deltaX,0) < tol) break;
    if (norm(F,0) < tol) break;

    // Increment iteration counter
    count++;
  }

  if (verbose)
  {
    if (count >= nMaxIter) std::cout << " Newton's method did not converge in equilibrium_H2O_otherVolatileComponent_and_electrolytes()\nnº iterations = " << count << std::endl;
    else std::cout << " Newton's method converged in equilibrium_H2O_otherVolatileComponent_and_electrolytes() with " << count << " iterations" << std::endl;
  }
 
}  

auto equilibrium_H2O_otherVolatileComponent_and_electrolytes(double T, double P, 
  double molality, Vec<double> &ElecEstechiCoeff, Vec<int> &liq_indx, Vec<int> &vap_indx,
  int nMaxIter, double tol, Vec<double> &x, Vec<double> &y,
  param &parameters_Liq, param &parameters_Vap, const  Vec<Pair<String, int>> &SigmaComponents_Liq, 
  const Vec<String> &components_Liq,const int &ncomp_Liq,
  const  Vec<Pair<String, int>> &SigmaComponents_Vap, 
  const Vec<String> &components_Vap,const int &ncomp_Vap,
  pcsaft_par_as_func_of_T sigma_function_of_T,kij_as_func_of_T kij_function_of_T,
  const bool &verbose) -> void
{
  std::cout << "\nP = " << P/1.e5 << " bar, T = " << T << " K, molality = " << molality << std::endl;

  static int nElec0;
  static Vec<double> xElec, diffElec;
  auto nElec = x.size() - 2; // number of electrolytes
  if (nElec0 != nElec) {xElec.resize(nElec); diffElec.resize(nElec);}  
  static bool convergeDensity;  
  static double maxErrL, maxErrV, sum, sumElec, K0, K1;
  static int ncomp_Liq0, ncomp_Vap0, count;
  static Vec<double> ln_fug_coeff_Liq, DlnFugDT_Liq, DlnFugDP_Liq, DlnFugDx_Liq,
    ln_fug_coeff_Vap, DlnFugDT_Vap, DlnFugDP_Vap, DlnFugDx_Vap, x_aux;
  if (ncomp_Liq0 != ncomp_Liq)
  {  
    ncomp_Liq0 = ncomp_Liq;
    ln_fug_coeff_Liq.resize(ncomp_Liq);
    DlnFugDT_Liq.resize(ncomp_Liq);
    DlnFugDP_Liq.resize(ncomp_Liq);
    DlnFugDx_Liq.resize(ncomp_Liq * ncomp_Liq);
    x_aux.resize(ncomp_Liq);
  }
  if (ncomp_Vap0 != ncomp_Vap)
  {
    ncomp_Vap0 = ncomp_Vap;
    ln_fug_coeff_Vap.resize(ncomp_Vap);
    DlnFugDT_Vap.resize(ncomp_Vap);
    DlnFugDP_Vap.resize(ncomp_Vap);
    DlnFugDx_Vap.resize(ncomp_Vap * ncomp_Vap);
  }
   
  auto idxCO2_L = liq_indx[0];
  auto idxH2O_L = liq_indx[1];
  auto idxCation_L = liq_indx[2];
  auto idxAnion_L = liq_indx[3];
  auto idxCO2_V = vap_indx[0];
  auto idxH2O_V = vap_indx[1];  


  auto MM0 = 18.01528/1000.; // kg/mol
  auto x0 = x[idxH2O_L];
  auto y0 = y[idxH2O_V];  
  auto MM1 = 44.01/1000.; // kg/mol, CO2
  auto x1 = x[idxCO2_L];
  auto y1 = y[idxCO2_V];

  xElec[0] = ElecEstechiCoeff[0]*molality*x0*MM0;
  xElec[1] = ElecEstechiCoeff[1]*molality*x0*MM0;

  // Solving for x0, y0 and x_electrolytes
  auto countSuccSubs = 0;
  // Root quality of the last EOS evaluation of each phase, and the physical stop flags.
  PhaseRootQuality root_Liq, root_Vap;
  bool physical_stop = false, legacy_step = false;
  auto x0_aux = x0;
  auto y0_aux = y0;
  auto xElec_aux = xElec;
  for (auto j = 0; j < nMaxIter; j++)
  {
    getlnFugAndDerivfromTP(1, ln_fug_coeff_Vap, DlnFugDP_Vap, DlnFugDT_Vap, DlnFugDx_Vap, T, P, y, parameters_Vap, true, false, convergeDensity,sigma_function_of_T,SigmaComponents_Vap,kij_function_of_T,components_Vap,&root_Vap);
    getlnFugAndDerivfromTP(0, ln_fug_coeff_Liq, DlnFugDP_Liq, DlnFugDT_Liq, DlnFugDx_Liq, T, P, x, parameters_Liq, true, false, convergeDensity,sigma_function_of_T,SigmaComponents_Liq,kij_function_of_T,components_Liq,&root_Liq);
    // Stop on the physical equations evaluated at the current state, not on a small composition change.
    if (countSuccSubs > 0 && pabsch_physical_state(x, y, ln_fug_coeff_Liq, ln_fug_coeff_Vap, root_Liq, root_Vap,
          idxH2O_L, idxCO2_L, idxCation_L, idxAnion_L, idxH2O_V, idxCO2_V, molality, ElecEstechiCoeff))
    {
      physical_stop = true;
      break;
    }
    K0 = std::exp(ln_fug_coeff_Liq[idxH2O_L]-ln_fug_coeff_Vap[idxH2O_V]);
    K1 = std::exp(ln_fug_coeff_Liq[idxCO2_L]-ln_fug_coeff_Vap[idxCO2_V]);
    //for (auto i = 0; i < ncomp_Liq; i++) x_aux[i] = x[i];
    x[idxCation_L] = ElecEstechiCoeff[0]*molality*x0*MM0;
    x[idxAnion_L] = ElecEstechiCoeff[1]*molality*x0*MM0;
    sumElec = x[idxCation_L] + x[idxAnion_L];
    x0 = (K1*(1.-sumElec)-1.)/(K1-K0);    
    
    // updating liquid molar fractions
    x1 = 1.-x0-sumElec;
    x[idxH2O_L] = x0;
    x[idxCO2_L] = x1;
    xElec[0] = x[idxCation_L] = ElecEstechiCoeff[0]*molality*x0*MM0;
    xElec[1] = x[idxAnion_L] = ElecEstechiCoeff[1]*molality*x0*MM0;    
    sum = 0.;
    for (auto i = 0; i < ncomp_Liq; i++) sum += x[i];
    for (auto i = 0; i < ncomp_Liq; i++) x[i] = x[i]/sum;      
  
    // updating vapor molar fractions
    y0 = x0*K0;
    y1 = 1.-y0;
    y[idxH2O_V] = y0;
    y[idxCO2_V] = y1; 
    sum = 0.;
    for (auto i = 0; i < ncomp_Vap; i++) sum += y[i];
    for (auto i = 0; i < ncomp_Vap; i++) y[i] = y[i]/sum;    
     
    for (auto i = 0; i < nElec; i++) diffElec[i] = std::fabs(xElec[i]-xElec_aux[i]);
    
    auto dx0 = x0-x0_aux;
    auto dy0 = y0-y0_aux;
    // Legacy step criterion (dy0 now compared with tol; it used to be a bare truth test of dy0) is
    // reported as a diagnostic only; the loop stops on the physical state test above.
    legacy_step = (std::fabs(dx0) < tol) && (std::fabs(dy0) < tol) && (norm(diffElec,0) < tol);

    x0_aux = x0;  
    y0_aux = y0;
    for (auto i = 0; i < nElec; i++) xElec_aux[i] = xElec[i];   
    countSuccSubs++;
  }
  // Final-state diagnostics for the regression checkers (guarded by PCSAFT_PABSCH_DIAGNOSTICS).
  if (pabsch_diagnostics_enabled())
    pabsch_print_final_state(T, P, x, y, parameters_Liq, parameters_Vap, SigmaComponents_Liq, components_Liq,
      SigmaComponents_Vap, components_Vap, sigma_function_of_T, kij_function_of_T, idxH2O_L, idxCO2_L, idxCation_L,
      idxAnion_L, idxH2O_V, idxCO2_V, molality, ElecEstechiCoeff, tol, physical_stop, legacy_step, countSuccSubs, nMaxIter);
  if (verbose)
  {
    if (countSuccSubs >= nMaxIter) std::cout << " Succ. substitution method did not converge in equilibrium_H2O_otherVolatileComponent_and_electrolytes()\nnº iterations = " << countSuccSubs << std::endl;
    else std::cout << " Succ. substitution method converged in equilibrium_H2O_otherVolatileComponent_and_electrolytes() with " << countSuccSubs << " iterations" << std::endl;
  }
 
}  

auto directObjFuncTrackinCriticalPoint(int n, const double *X, int *undefined_flag,
                                       void *unused) -> double
{
  cntDirectTrackinCriticalPoint++;
  auto T = X[0];
  auto rho = X[1];
  auto ncomp = zDirectTrackinCriticalPoint.size();
  static double B, C, C_factor, deterQ;
  static Vec<double> Q1, deltaN;
  Q1.resize(ncomp * ncomp);
  deltaN.resize(ncomp);
  static Vec<int> indx(ncomp);

  // Calculating B and C, for T and rho from direct
  Q(Q1, T, rho, parametersDirectTrackinCriticalPoint, zDirectTrackinCriticalPoint, ncomp, indx); // calculates matrix Q
  determinant(deterQ, Q1, ncomp, indx);                             // transforms matrix Q in upper triangular form
  updateDeltaN(Q1, deltaN, ncomp, indx);                            // calculates deltaN
  HeidemanKhalil_B(B, deltaN, T, rho, parametersDirectTrackinCriticalPoint, zDirectTrackinCriticalPoint,
    ncomp, indx,sigma_function_of_TDirectTrackinCriticalPoint,SigmaComponentsDirectTrackinCriticalPoint,
    kij_function_of_TDirectTrackinCriticalPoint,componentsDirectTrackinCriticalPoint);
  HeidemanKhalil_C(C_factor, C, deltaN, T, rho, parametersDirectTrackinCriticalPoint, 
    zDirectTrackinCriticalPoint, ncomp, indx,sigma_function_of_TDirectTrackinCriticalPoint,
    SigmaComponentsDirectTrackinCriticalPoint,kij_function_of_TDirectTrackinCriticalPoint,
    componentsDirectTrackinCriticalPoint);

  return B * B + C * C / 9.;
}

auto trackCriticalPoints(Vec<double> &Tc, Vec<double> &Rhoc,
  int npointsT, int npointsRho, Vec<double> &z, param &parameters,
  Pair<double, double> &T_interval, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  // Creating log file
  String logFileName = "trackCriticalPoints.log";
  std::ofstream logFile(logFileName);
  logFile << std::scientific << std::setprecision(16);
  if (!logFile.is_open())
    std::cout << "Error opening trackCriticalPoints logfile: `" << logFileName << "`." << std::endl;
  // End Creating log file

  // Creating Direct log file
  auto logFileDirectTrackCriticalPoints = fopen("logFileDirect.log", "w");
  // End Creating Direct log file

  auto ncomp = z.size();
  auto T0 = T_interval.first;
  auto TF = T_interval.second;
  auto P0 = 1.;     // ideal gas pressure 1 Pa
  auto PF = 300.e6; // pressure limit 300 MPa

  // calculating density of ideal gas (1 Pa, at TF which has smaller rho compared to T0)
  Vec<double> rhoAux;
  pcsaftProp props;
  int nrootP;
  calculating_density_zbrak(props, rhoAux, nrootP, TF, P0, z, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  auto rho0 = rhoAux[0]; // density of ideal gas, mol/m³
  auto Log10rho0 = std::log10(rho0);

  // calculating max density -> density for T0 and PF
  calculating_density_zbrak(props, rhoAux, nrootP, T0, PF, z, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  auto rhoF = rhoAux[0]; // density of ideal gas, mol/m³

  // Calculating dT and dRho
  auto dT = (npointsT > 1) ? (TF - T0) / (npointsT - 1.) : TF - T0;
  auto dLog10Rho = (std::log10(rhoF) - std::log10(rho0)) / (npointsRho - 1.);

  // Writing inicial information intto logFile
  logFile << "------- Log File for trackCriticalPoints routine -------\n"
          << std::endl;
  logFile << "Initial Settings" << std::endl;
  logFile << "T0 = " << T0 << " K" << std::endl;
  logFile << "TF = " << TF << " K" << std::endl;
  logFile << "dT = " << dT << " K" << std::endl;
  logFile << "npointsT = " << npointsT << std::endl;
  logFile << "Rho0 = " << rho0 << " mol/m³" << std::endl;
  logFile << "RhoF = " << rhoF << " mol/m³" << std::endl;
  logFile << "dLog10Rho = " << dLog10Rho << " mol/m³" << std::endl;
  logFile << "npointsRho = " << npointsRho << std::endl;

  // Tracking Critical Points
  logFile << "\nTracking Critical Points" << std::endl;
  double deterQ, B, C, C_factor, Tj, Tjplus, Log10rhoj, Log10rhojplus, T, rho;
  auto ncomp2 = ncomp * ncomp;
  Vec<double> Q1(ncomp2), deltaN(ncomp);
  Vec<int> indx(ncomp);
  auto countCritPoints = 0;
  Tj = T0;
  auto dimension = 2;
  double l[dimension], u[dimension];
  bool check;
  double X[2];
  auto maxits = 2500;
  auto max_feval = 2500;
  auto volper = 0;   // 1.e-6;
  auto sigmaper = 0; // 1.e-6;
  double minf;
  auto force_stop = 0;
  parametersDirectTrackinCriticalPoint = parameters;
  zDirectTrackinCriticalPoint = z;
  sigma_function_of_TDirectTrackinCriticalPoint = sigma_function_of_T;
  SigmaComponentsDirectTrackinCriticalPoint = SigmaComponents;
  kij_function_of_TDirectTrackinCriticalPoint = kij_function_of_T;
  componentsDirectTrackinCriticalPoint = components;  
  auto countIter = 0;
  for (auto i = 0; i < npointsT - 1; i++)
  {
    Tjplus = Tj + dT;
    Log10rhoj = Log10rho0;
    for (auto j = 0; j < npointsRho - 1; j++)
    {
      Log10rhojplus = Log10rhoj + dLog10Rho;

      // begin direct calculation
      // 0 -> temperature
      // 1 -> density
      l[0] = Tj;
      l[1] = std::pow(10., Log10rhoj);
      u[0] = Tjplus;
      u[1] = std::pow(10., Log10rhojplus);
      //cntDirectTrackinCriticalPoint = 0;
      cntDirectTrackinCriticalPoint = 0;
      auto info = direct_optimize(directObjFuncTrackinCriticalPoint, NULL, dimension, l, u, X, &minf,
                                  // max_feval, maxits, 0, 0, 0, 0, 0.0, -1.0, &force_stop, DIRECT_UNKNOWN_FGLOBAL, 0.0,
                                  max_feval, maxits, 0, 0, 0, 0, volper, sigmaper, &force_stop, DIRECT_UNKNOWN_FGLOBAL, 0.0,
                                  logFileDirectTrackCriticalPoints, DIRECT_GABLONSKY); // penultimate argument can be a file stream,
      // logFileDirectTrackCriticalPoints, DIRECT_ORIGINAL); // penultimate argument can be a file stream,
      //  stdout (for printing in terminal), or 0 to not print
      
      printf("Iter = %d: min f = %g at (%g,%g) after %d evals, return value %d\n", countIter, minf, X[0],
             X[1], cntDirectTrackinCriticalPoint, info);    
      T = X[0];
      rho = X[1];
      // end direct calculation

      // Calculating B and C, for T and rho obtained by direct
      Q(Q1, T, rho, parameters, z, ncomp, indx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components); // calculates matrix Q
      determinant(deterQ, Q1, ncomp, indx);      // transforms matrix Q in upper triangular form
      updateDeltaN(Q1, deltaN, ncomp, indx);     // calculates deltaN
      HeidemanKhalil_B(B, deltaN, T, rho, parameters, z, ncomp, indx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      HeidemanKhalil_C(C_factor, C, deltaN, T, rho, parameters, z, ncomp, indx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

      /*logFile << "\nT = " << T << " K" << std::endl;
      logFile << "rho = " << rho << " mol/m³" << std::endl;
      logFile << "B = " << B << std::endl;
      logFile << "C = " << C << std::endl;*/

      // Verifying critical point
      // if ((B*B < 1.e-6) && (C*C < 1.e-6))
      // {
      static double D;
      HeidemanKhalil_D(D, deltaN, T, rho, parameters, z, ncomp, indx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      static pcsaftProp props;
      pcsaft_T_rho(props, T, rho, z, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      auto Pressure = props.P;
      auto DPDrho = props.PD;
      logFile << "Iteration " << countIter << std::endl;
      logFile << "\nT = " << T << " K" << std::endl;
      logFile << "rho(mol/m³) = \t" << rho << std::endl;
      logFile << "B = \t\t\t" << B << std::endl;
      logFile << "C = \t\t\t" << C << std::endl;
      logFile << "D = \t\t\t" << D << std::endl;
      logFile << "P(MPa) = \t\t\t" << Pressure / 1.e6 << std::endl;
      logFile << "DPDrho = \t" << DPDrho << std::endl;
      Tc.push_back(T);
      Rhoc.push_back(rho);
      countCritPoints++;
      //}

      // Updating rhoj
      Log10rhoj += dLog10Rho;
      countIter++;
    }
    Tj += dT;
  }

  logFile << "\n\nNº of possible critical points = " << countCritPoints << std::endl;
  logFile.close();
  fclose(logFileDirectTrackCriticalPoints);
}

auto HeidemanKhalil_Tc_Rhoc(double &rhoc, double &Tc, double &Pc, param &parameters,
  Vec<double> &z, int ncomp, int maxIterT, int maxIterRho, double hrho, double hT,
  double tol, bool &converge, int &nIterDensity, double &deterQ, double &B,
  double &C, double &D, double &DPDrho, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  nIterDensity = 0;
  auto rhoc0 = rhoc;
  auto tol2 = tol * tol;
  auto ncomp2 = ncomp * ncomp;

  static double DC_Drho, errRho, C_factor;
  static Vec<double> Q, deltaN;
  Q.resize(ncomp2);
  deltaN.resize(ncomp);
  static Vec<int> indx;
  indx.resize(ncomp);

  static bool convergeTc1, convergeTc2, convergeRhoc;
  static int nIter;

  for (auto i = 0; i < maxIterRho; i++)
  {
    // std::cout << "Density iteration " << i << std::endl;

    // Calculating C
    convergeT(deterQ, Q, Tc, convergeTc1, nIter, rhoc, maxIterT, hT, tol2, parameters, z,
              ncomp, indx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    updateDeltaN(Q, deltaN, ncomp, indx);
    HeidemanKhalil_C(C_factor, C, deltaN, Tc, rhoc, parameters, z, ncomp, indx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

    // Calculating DC_Dho
    Calculate_DC_Drho(DC_Drho, deterQ, Q, convergeTc2, nIter, Tc, deltaN, rhoc, maxIterT, hT, hrho,
                      tol2, parameters, z, ncomp, indx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

    // update rhoc
    auto drhoNewton = -C_factor / DC_Drho;
    rhoc = rhoc0 + drhoNewton;
    errRho = rhoc / rhoc0 - 1.;
    convergeRhoc = (errRho * errRho < tol2);

    // std::cout << "deterQ = " << deterQ << "\tC = " << C << "\tdrhoNew = "
    //       << drhoNewton << std::endl;

    nIterDensity++;
    converge = false;
    if (convergeRhoc && convergeTc1 && convergeTc2)
    {
      converge = true;
      // std::cout << "\n\nHeidemann and Khalil (1980) converged for Temperature and Density.\t nº iter. Density = " << i+1 << std::endl;
      break;
    }
    rhoc0 = rhoc;

    // std::cout << "\t- Updated rhoc = " << rhoc << " mol/m³" << std::endl;
    // if (!convergeRhoc) std::cout << "\nDensity DID NOT converge during critical point calculation.\t nº iter. density = " << i+1 << std::endl;
  }

  HeidemanKhalil_B(B, deltaN, Tc, rhoc, parameters, z, ncomp, indx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  HeidemanKhalil_D(D, deltaN, Tc, rhoc, parameters, z, ncomp, indx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  static pcsaftProp props;
  pcsaft_T_rho(props, Tc, rhoc, z, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  Pc = props.P;
  DPDrho = props.PD;
  /*std::cout << "rhoc = " << rhoc << " mol/m³" << std::endl;
  std::cout << "Tc = " << Tc << " K" << std::endl;
  std::cout << "Pc = " << Pc << " Pa" << std::endl;*/
}

auto Calculate_DC_Drho(double &DC_Drho, double &deterQ, Vec<double> &Q, bool &converge,
  int &nIter, double &T, Vec<double> &deltaN, double rho, int maxIter, double hT,
  double hrho, double tol2, param &parameters, Vec<double> &z, int ncomp,
  Vec<int> &indx, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  static double C1, C2, C3, C4, C_aux, rhoAux;
  static bool converge1, converge2, converge3, converge4;
  auto drho = rho * hrho;

  if (fabs(drho) < 1.e-10)
    std::cout << "WARNING in function Calculate_DC_Drho.\ndrho < 1e-10" << std::endl;

  /*rhoAux = rho-2*drho;
  convergeT(deterQ,Q,T,converge1,nIter,rhoAux,maxIter,hT,tol2,parameters,z,
    ncomp,indx);
  updateDeltaN(Q,deltaN,ncomp,indx);
  HeidemanKhalil_C(C1,deltaN,T,rhoAux,parameters,z,ncomp,indx);*/

  rhoAux = rho - drho;
  convergeT(deterQ, Q, T, converge2, nIter, rhoAux, maxIter, hT, tol2, parameters, z,
            ncomp, indx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  updateDeltaN(Q, deltaN, ncomp, indx);
  HeidemanKhalil_C(C2, C_aux, deltaN, T, rhoAux, parameters, z, ncomp, indx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

  rhoAux = rho + drho;
  convergeT(deterQ, Q, T, converge3, nIter, rhoAux, maxIter, hT, tol2, parameters, z,
            ncomp, indx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  updateDeltaN(Q, deltaN, ncomp, indx);
  HeidemanKhalil_C(C3, C_aux, deltaN, T, rhoAux, parameters, z, ncomp, indx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

  /*rhoAux = rho+2*drho;
  convergeT(deterQ,Q,T,converge4,nIter,rhoAux,maxIter,hT,tol2,parameters,z,
    ncomp,indx);
  updateDeltaN(Q,deltaN,ncomp,indx);
  HeidemanKhalil_C(C4,deltaN,T,rhoAux,parameters,z,ncomp,indx); */

  // DC_Drho = (C1-8.*C2+8.*C3-C4)/(12.*drho);  //4th order derivative
  // converge = converge1 && converge2 && converge3 && converge4;
  DC_Drho = (C3 - C2) / (2. * drho); // 2nd order derivative
  converge = converge2 && converge3;
}

auto convergeT(double &deterQ, Vec<double> &Q, double &T, bool &converge,
  int &nIter, double rho, int maxIter, double hT, double tol2, param &parameters,
  Vec<double> &z, int ncomp, Vec<int> &indx, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  auto T0 = T;
  nIter = 0;
  converge = false;
  static double deterQ1, deterQ2, deterQ3, deterQ4, errT, deltaT;

  while ((nIter < maxIter) && (!converge))
  {
    nIter++;

    // Updating T
    auto dT = T * hT;
    if (fabs(dT) < 1.e-10)
      std::cout << "WARNING in function convergeT.\ndT < 1e-10" << std::endl;
    // detQ(deterQ1,Q,T-2*dT,rho,parameters,z,ncomp,indx);
    detQ(deterQ2, Q, T - dT, rho, parameters, z, ncomp, indx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    detQ(deterQ3, Q, T + dT, rho, parameters, z, ncomp, indx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    // detQ(deterQ4,Q,T+2*dT,rho,parameters,z,ncomp,indx);
    // auto DdetQ_DT = (deterQ1-8.*deterQ2+8.*deterQ3-deterQ4)/(12.*dT); //4th order derivative
    auto DdetQ_DT = (deterQ3 - deterQ2) / (2. * dT); // 2th order derivative
    detQ(deterQ, Q, T, rho, parameters, z, ncomp, indx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    // auto DdetQ_DT = (deterQ3-deterQ)/(dT); //1th order derivative
    deltaT = -deterQ / DdetQ_DT;
    T = T0 + deltaT;
    // std::cout << nIter << "\t" << deltaT << "\t" << deterQ << std::endl;
    converge = (deltaT * deltaT < tol2);
    T0 = T;
  }

  // if (!converge) std::cout << "\t- Temperature DID NOT CONVERGE during critical point calculation. Tc = " << T << " K\n\t- nº Temp. iter = " << nIter << std::endl;
  // else std::cout << "\t- Temperature CONVERGED during critical point calculation. Tc = " << T << " K\n\t- nº Temp. iter = " << nIter << std::endl;
}

auto updateDeltaN(Vec<double> &Q, Vec<double> &deltaN, int order, Vec<int> &idx) -> void
{
  for (auto i = 0; i < order - 1; i++)
    deltaN[i] = 0.;
  // deltaN[order-1] = Q[order*order-1];
  deltaN[order - 1] = 1.;

  // Calculate deltaN by backsubstitution
  for (auto i = order - 2; i >= 0; i--)
  {
    auto sum = 0.;
    for (auto j = i + 1; j < order; j++)
    {
      sum += Q[j + order * i] * deltaN[j];
    }
    deltaN[i] = (deltaN[i] - sum) / Q[i + order * i];
  }

  auto D = norm(deltaN, 2);
  for (auto i = 0; i < order; i++)
    deltaN[i] /= D;
}

auto Q(Vec<double> &DlnfiDnj, double T, double rho,
  param &parameters, Vec<double> &z, int ncomp, Vec<int> &idx, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  static pcsaftProp propsTrho;
  auto ncomp2 = ncomp * ncomp;
  static Vec<double> lnfi1, lnfi2, lnfi3, lnfi4;
  lnfi1.resize(ncomp);
  lnfi2.resize(ncomp);
  lnfi3.resize(ncomp);
  lnfi4.resize(ncomp);

  for (auto i = 0; i < ncomp; i++)
  {
    if (z[i] < 0.)
    {
      std::cout << "\nNegative molar fraction calculation during calculation of matrix Q (quadratic term in critical point calculation)\nznew[" << i << "] = " << z[i] << std::endl;
      std::cout << "T = " << T << " K\nrho = " << rho << " mol/m³" << std::endl;
      exit(0);
    }
  }

  // Analytical Derivative
  // Calculates matrix Q = ntotal*D_lnfi_D_nj (EQ. 15 Heidemann and Khalil (1980))
  pcsaft_T_rho(propsTrho, T, rho, z, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  for (auto i = 0; i < ncomp; i++)
  {
    for (auto j = 0; j < ncomp; j++)
    {
      auto sum = 0.;
      for (auto k = 0; k < ncomp; k++)
      {
        auto deltakj = (k == j) ? 1. : 0.;
        sum += propsTrho.D_ln_fugacity_Dxj[k + ncomp * i] * (deltakj - z[k]);
      }
      DlnfiDnj[j + ncomp * i] = (propsTrho.D_ln_fugacity_coefficients_Drho[i] +
                                 propsTrho.PD / propsTrho.P) *
                                    rho +
                                sum;
    }
  }
  // for (auto i = 0; i < ncomp2; i++) DlnfiDnj[i] *= T/100.;

  /*// Numerical Derivatives
  static Vec<double> ni,niTilde,znew;
  ni.resize(ncomp); niTilde.resize(ncomp);znew.resize(ncomp);
  auto nTot = 0.;
  auto h = 1.e-5;
  for (auto i = 0; i < ncomp; i++) {nTot += z[i]; ni[i] = z[i];}
  auto CalCDlnfiDnj = [&](Vec<double> &lnfi, double k, int j) -> void
  {
    for (auto i = 0; i < ncomp; i++) niTilde[i] = ni[i];
    niTilde[j] += k*h;
    auto nTotTilde = 0.;
    for (auto i = 0; i < ncomp; i++) nTotTilde += niTilde[i];
    for (auto i = 0; i < ncomp; i++)
    {
      znew[i] = niTilde[i]/nTotTilde;
      if (znew[i] < 0.)
      {
        std::cout << "\nNegative molar fraction calculation during critical point calculation znew[" << i << "] = " << znew[i] << std::endl;
        std::cout << "T = " << T << " K\nrho = " << rho << " mol/m³" << std::endl;
        exit(0);
      }
    }

    // com normalização
    auto rhoNew = nTotTilde*rho/nTot;
    pcsaft_T_rho(propsTrho,T,rhoNew,znew,parameters);

    if (propsTrho.P < 0.)
    {
      std::cout << "\nNegative Pressure during critical point calculation P = " << propsTrho.P/1.e6 << " MPa" << std::endl;
      std::cout << "T = " << T << " K\nrho = " << rho << " mol/m³" << std::endl;
      exit(0);
    }
    for (auto i = 0; i < ncomp; i++) lnfi[i] = propsTrho.ln_fugacity[i];
  };
  for (auto j = 0; j < ncomp; j++)
  {
    // num. deriv 4 order
    //CalCDlnfiDnj(lnfi1,-2.,j);
    //CalCDlnfiDnj(lnfi2,-1.,j);
    //CalCDlnfiDnj(lnfi3,1.,j);
    //CalCDlnfiDnj(lnfi4,2.,j);
    //for (auto i = 0; i < ncomp; i++)
    //{
    //  DlnfiDnj[j+ncomp*i] = (lnfi1[i]-8.*lnfi2[i]
    //    +8.*lnfi3[i]-lnfi4[i])/(12.*h);
    //}


    // num. deriv 1 order
    //CalCDlnfiDnj(lnfi1,1.,j);
    //CalCDlnfiDnj(lnfi2,0.,j);
    //for (auto i = 0; i < ncomp; i++)
    //{
    //  DlnfiDnj[j+ncomp*i] = (lnfi1[i]-lnfi2[i])/(h);
    //}

    // num. deriv 2 order
    CalCDlnfiDnj(lnfi1,1.,j);
    CalCDlnfiDnj(lnfi2,-1.,j);
    for (auto i = 0; i < ncomp; i++)
    {
      DlnfiDnj[j+ncomp*i] = (lnfi1[i]-lnfi2[i])/(2.*h);
    }
  }*/
  for (auto i = 0; i < ncomp2; i++)
    DlnfiDnj[i] *= T / 100.;
}

auto detQ(double &deterQ, Vec<double> &A, double T, double rho,
  param &parameters, Vec<double> &z, int ncomp, Vec<int> &idx, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  Q(A, T, rho, parameters, z, ncomp, idx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  // auto normMatrix = norm(A,2);
  // auto normMatrix = norm(A,0);
  // for (auto i = 0; i < ncomp*ncomp; i++) A[i] /= normMatrix;  // normalize by matrix maximum value
  determinant(deterQ, A, ncomp, idx);
  // deterQ /= normMatrix;
}

auto HeidemanKhalil_B(double &B, Vec<double> &deltaN, double Tc, double rhoc,
  param &parameters, Vec<double> &z, int ncomp, Vec<int> &idx, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  B = 0.;
  static Vec<double> A;
  A.resize(ncomp * ncomp);
  Q(A, Tc, rhoc, parameters, z, ncomp, idx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  for (auto i = 0; i < ncomp; i++)
  {
    for (auto j = 0; j < ncomp; j++)
      B += deltaN[i] * A[j + ncomp * i] * deltaN[j] * 100. / Tc;
  }
}

auto HeidemanKhalil_C(double &C_factor, double &C, Vec<double> &deltaN, double Tc, double rhoc,
  param &parameters, Vec<double> &z, int ncomp, Vec<int> &idx, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  auto ncomp2 = ncomp * ncomp;
  static double b, V;
  static Vec<double> delta, niTilde, ziTilde, Qstar, qij1, qij2, qij3, qij4;
  delta.resize(ncomp);
  niTilde.resize(ncomp);
  ziTilde.resize(ncomp);
  Qstar.resize(ncomp2);
  qij1.resize(ncomp2);
  qij2.resize(ncomp2);
  qij3.resize(ncomp2);
  qij4.resize(ncomp2);

  auto nTot = 0.;
  for (auto i = 0; i < ncomp; i++)
  {
    delta[i] = std::fabs(deltaN[i] / z[i]);
    nTot += z[i];
  }
  auto deltaMax = *std::max_element(delta.begin(), delta.end());
  auto epsilon = 1. / (deltaMax * 100.);
  if (fabs(epsilon) < 1.e-10)
    std::cout << "WARNING in function HeidemanKhalil_C.\nepsilon < 1e-10" << std::endl;

  auto Calc_qij = [&](Vec<double> &qij, double k) -> void
  {
    auto nTotTilde = 0.;
    for (auto i = 0; i < ncomp; i++)
    {
      niTilde[i] = (z[i] + k * epsilon * deltaN[i] / nTot) * nTot;
      nTotTilde += niTilde[i];
      if (niTilde[i] < 0.)
      {
        std::cout << "\nNegative number of moles calculation during the calculation of cubic term for the critical nPerturbed[" << i << "] = " << niTilde[i] << std::endl;
        std::cout << "T = " << Tc << " K\nrho = " << rhoc << " mol/m³" << std::endl;
        exit(0);
      }
    }

    for (auto i = 0; i < ncomp; i++)
      ziTilde[i] = niTilde[i] / nTotTilde;
    auto rhoNew = rhoc * nTotTilde / nTot;

    Q(qij, Tc, rhoNew, parameters, ziTilde, ncomp, idx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  };

  // Calc_qij(qij1,-2.);
  Calc_qij(qij2, -1.);
  Calc_qij(qij3, 1.);
  // Calc_qij(qij4,2.);

  // for (auto i = 0; i < ncomp2; i++) Qstar[i] = (qij1[i]-8.*qij2[i]+8.*qij3[i]-qij4[i])/
  //   (12.*epsilon); // 4th order derivative

  for (auto i = 0; i < ncomp2; i++)
    Qstar[i] = (qij3[i] - qij2[i]) / (2. * epsilon); // 2nd order derivative

  // Calculating C by michelsen's algorithm
  C = 0.;
  for (auto i = 0; i < ncomp; i++)
    for (auto j = 0; j < ncomp; j++)
      C += deltaN[i] * Qstar[j + ncomp * i] * deltaN[j];

  /*// Calculating C by D2lnfi_Dn2
  auto C2 = 0.;
  static Vec<double> D2lnfiDn2;
  D2lnfiDn2.resize(ncomp*ncomp*ncomp);
  second_order_numerical_derivative_of_lnfi_wrt_moleNumber(D2lnfiDn2,Tc,rhoc,
    parameters,z,ncomp,idx);
  for (auto i = 0; i < ncomp; i++)
    for (auto j = 0; j < ncomp; j++)
      for (auto k = 0; k < ncomp; k++)
        C2 += deltaN[i]*deltaN[j]*deltaN[k]*D2lnfiDn2[k+ncomp*(j+ncomp*i)];
  std::cout << std::scientific << std::setprecision(6) << Tc << "\t" << rhoc << "\t"
    << C << "\t" << C2 << "\t" << C/C2 - 1. << std::endl; */

  // Calculation of factor ((v-b)/2b)²
  V = 1. / rhoc;
  b_PCSAFT(b, z, parameters, ncomp);
  auto factor = (V - b) / (2. * b) * (V - b) / (2. * b);
  C_factor = C * factor;
}

auto second_order_numerical_derivative_of_lnfi_wrt_moleNumber(Vec<double> &D2lnfiDn2,
  double T, double rho, param &parameters, Vec<double> &z, int ncomp,
  Vec<int> &idx, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  auto ncomp2 = ncomp * ncomp;
  auto ncomp3 = ncomp2 * ncomp;
  assert(("D2lnfiDn2 matrix should be ncomp*ncomp*ncomp size", (D2lnfiDn2.size() == ncomp3)));
  auto h = 1.e-4;
  static Vec<double> nNew, nInit, zNew, Q1, Q2;
  nInit.resize(ncomp);
  nNew.resize(ncomp);
  zNew.resize(ncomp);
  Q1.resize(ncomp2);
  Q2.resize(ncomp2);
  auto nTot = 0.;
  for (auto i = 0; i < ncomp; i++)
  {
    nInit[i] = z[i];
    nTot += z[i];
  }
  for (auto i = 0; i < ncomp; i++)
  {
    for (auto j = 0; j < ncomp; j++)
      nNew[j] = nInit[j];
    auto dn = nInit[i] * h;
    nNew[i] += dn;
    auto nTotNew = 0.;
    for (auto j = 0; j < ncomp; j++)
      nTotNew += nNew[j];
    for (auto j = 0; j < ncomp; j++)
      zNew[j] = nNew[j] / nTotNew;
    auto rhoNew = nTotNew * rho / nTot;
    Q(Q1, T, rho, parameters, z, ncomp, idx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    Q(Q2, T, rhoNew, parameters, zNew, ncomp, idx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    for (auto j = 0; j < ncomp; j++)
      for (auto k = 0; k < ncomp; k++)
        D2lnfiDn2[k + ncomp * (j + ncomp * i)] = (Q2[k + ncomp * j] - Q1[k + ncomp * j]) / dn;
  }
}

auto HeidemanKhalil_D(double &D, Vec<double> &deltaN, double T, double rho,
  param &parameters, Vec<double> &z, int ncomp, Vec<int> &idx, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  auto ncomp4 = ncomp * ncomp * ncomp * ncomp;
  static Vec<double> D3lnfiDn3;
  D3lnfiDn3.resize(ncomp4);
  third_order_numerical_derivative_of_lnfi_wrt_moleNumber(D3lnfiDn3, T, rho, parameters,
                                                          z, ncomp, idx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  D = 0.;
  for (auto i = 0; i < ncomp; i++)
    for (auto j = 0; j < ncomp; j++)
      for (auto k = 0; k < ncomp; k++)
        for (auto l = 0; l < ncomp; l++)
          D += deltaN[i] * deltaN[j] * deltaN[k] * deltaN[l] *
               D3lnfiDn3[l + ncomp * (k + ncomp * (j + ncomp * i))];
}

auto third_order_numerical_derivative_of_lnfi_wrt_moleNumber(Vec<double> &D3lnfiDn3,
  double T, double rho, param &parameters, Vec<double> &z, int ncomp,
  Vec<int> &idx, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  auto ncomp3 = ncomp * ncomp * ncomp;
  auto ncomp4 = ncomp3 * ncomp;
  assert(("D3lnfiDn3 matrix should be ncomp*ncomp*ncomp*ncomp size",
          (D3lnfiDn3.size() == ncomp4)));
  auto h = 1.e-3;
  static Vec<double> nNew, nInit, zNew, Q1, Q2;
  nInit.resize(ncomp);
  nNew.resize(ncomp);
  zNew.resize(ncomp);
  Q1.resize(ncomp3);
  Q2.resize(ncomp3);
  auto nTot = 0.;
  for (auto i = 0; i < ncomp; i++)
  {
    nInit[i] = z[i];
    nTot += z[i];
  }
  for (auto i = 0; i < ncomp; i++)
  {
    for (auto j = 0; j < ncomp; j++)
      nNew[j] = nInit[j];
    auto dn = nInit[i] * h;
    nNew[i] += dn;
    auto nTotNew = 0.;
    for (auto j = 0; j < ncomp; j++)
      nTotNew += nNew[j];
    for (auto j = 0; j < ncomp; j++)
      zNew[j] = nNew[j] / nTotNew;
    auto rhoNew = nTotNew * rho / nTot;
    second_order_numerical_derivative_of_lnfi_wrt_moleNumber(Q1, T, rho, parameters, z, ncomp, idx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    second_order_numerical_derivative_of_lnfi_wrt_moleNumber(Q2, T, rhoNew, parameters, zNew, ncomp, idx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    for (auto j = 0; j < ncomp; j++)
      for (auto k = 0; k < ncomp; k++)
        for (auto l = 0; l < ncomp; l++)
          D3lnfiDn3[l + ncomp * (k + ncomp * (j + ncomp * i))] = (Q2[l + ncomp * (k + ncomp * j)] -
                                                                  Q1[l + ncomp * (k + ncomp * j)]) /
                                                                 dn;
  }
}


auto critPropMixture(double &Tc, double &Pc, Vec<double> &z, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  auto order = 2;
  static Vec<double> A(order * order), F(order);
  static Vec<int> index;
  index.resize(order);
  static double b, c, bP, bT, cP, cT, aux;
  auto T = Tc, P = Pc;
  auto count = 0;
  auto maxIter = 10000;
  std::cout << std::scientific << std::setprecision(6) << "\nCritical Temperature and Pressure of multicomponent mixture\n\n";
  do
  {
    std::cout << "\nIteration = " << count << "\n";
    std::cout << "T = " << T << "\n";
    std::cout << "P = " << P << "\n";
    obtain_b_c_CriticalPoint(T, P, z, parameters, b, c, count,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    F[0] = -b;
    F[1] = -c;
    obtain_Derivatives_b_c_CriticalPoint(bP, bT, cP, cT, T, P, z, parameters, count,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    A[0] = bT;
    A[1] = bP;
    A[2] = cT;
    A[3] = cP;
    // Linear system -> A * dX = F
    ludcmp(A, order, index, aux);
    lubksb(A, order, index, F); // F exits as dX
    // auto alpha = 1.e-6;
    // T += F[0]*alpha;
    // P += F[1]*alpha;
    T += F[0];
    P += F[1];
    std::cout << b << "   " << c << "   " << bT << "   " << bP << "   " << cT << "   " << cP
              << "   " << F[0] << "   " << F[1] << "\n";
    count++;
  } while (((abs(b) > tol_new_bissec) || (abs(c) > tol_new_bissec)) && (count < maxIter));

  Tc = T;
  Pc = P;

  if (count == maxIter)
    std::cout << "Calculation of Tc and Pc failed for multicomponent system" << "\nb = " << b << "\nc = " << c << std::endl;
};

auto obtain_Derivatives_b_c_CriticalPoint(double &bP, double &bT, double &cP, double &cT,
  double T, double P, Vec<double> &z, param &parameters, int k, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  auto dT = T * dbl_epsilon;
  auto dP = P * dbl_epsilon;
  auto Tplus = T + dT;
  auto Tminus = T - dT;
  auto Pplus = P + dP;
  auto Pminus = P - dP;

  static double b, c;

  // Derivatives wrt T
  obtain_b_c_CriticalPoint(Tplus, P, z, parameters, b, c, k,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  bT = b;
  cT = c;
  obtain_b_c_CriticalPoint(Tminus, P, z, parameters, b, c, k,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  bT -= b;
  bT /= 2. * dT;
  cT -= c;
  cT /= 2. * dT;

  // Derivatives wrt P
  obtain_b_c_CriticalPoint(T, Pplus, z, parameters, b, c, k,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  bP = b;
  cP = c;
  obtain_b_c_CriticalPoint(T, Pminus, z, parameters, b, c, k,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  bP -= b;
  bP /= 2. * dP;
  cP -= c;
  cP /= 2. * dP;
}

auto obtain_b_c_CriticalPoint(double T, double P, Vec<double> &z,
  param &parameters, double &b, double &c, int k, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  auto ncomp = z.size();
  auto v = z;
  for (auto i = 0; i < ncomp; i++)
    v[i] = std::sqrt(z[i]);

  // Calculating as vapor phase (at the critical point both phases approximate)
  static result_T_P propsTP;
  static pcsaftProp propsTrho;
  pcsaft_T_P(propsTP, T, P, z, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  auto rho = propsTP.rho[0];
  pcsaft_T_rho(propsTrho, T, rho, z, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components); // rho as vapor
  auto lnFugCoeff_at_z = propsTrho.ln_fugacity_coefficients;

  auto B = propsTrho.D_ln_fugacity_coefficients_Dxj;
  for (auto i = 0; i < ncomp; i++)
  {
    for (auto j = 0; j < ncomp; j++)
      B[j + i * ncomp] = (i == j ? 1. : 0.) + v[i] * v[j] * B[j + i * ncomp];
  }

  auto u = v; // u is the eigenvector of lambdaMin
  b = smallestEigenValue(B, u, ncomp, k) / 2.;

  auto epsilon = 1.e-3;
  // auto epsilon = 1.e-1;
  auto dFds = z; // Creating dFds vector
  c = dFds_CriticalPoint(dFds, u, v, z, epsilon, rho, T, lnFugCoeff_at_z, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  c += dFds_CriticalPoint(dFds, u, v, z, -epsilon, rho, T, lnFugCoeff_at_z, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  c /= 6 * epsilon * epsilon;
}

auto dFds_CriticalPoint(Vec<double> &dFds, Vec<double> &u, Vec<double> &v, Vec<double> &z,
  double s, double rho, double T, Vec<double> &lnFugCoeff_at_z,
  param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> double
{
  auto order = z.size();
  auto Y = z; // Creating X vector
  auto g = z; // Creating g vector
  for (auto i = 0; i < order; i++)
    Y[i] = s * u[i]; // Calculating X vector
  for (auto i = 0; i < order; i++)
    Y[i] = Y[i] * v[i] + z[i]; // Calculating Y vector

  static pcsaftProp propsTrho;
  pcsaft_T_rho(propsTrho, T, rho, Y, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

  for (auto i = 0; i < order; i++)
    g[i] = std::log(Y[i]) +
           propsTrho.ln_fugacity_coefficients[i] - std::log(z[i]) - lnFugCoeff_at_z[i];

  auto sum = 0.;
  for (auto i = 0; i < order; i++)
    sum += v[i] * u[i] * g[i];
  return sum;
}

auto smallestEigenValue(Vec<double> &A, Vec<double> &v, int order, int k) -> double
{
  auto mu = -1.;

  auto ModifA = A;
  for (auto i = 0; i < order; i++)
  {
    for (auto j = 0; j < order; j++)
    {
      ModifA[j + i * order] = A[j + i * order] - mu * (i == j ? 1. : 0.);
    }
  }

  static Vec<int> index;
  index.resize(order);
  static Vec<double> column;
  column.resize(order);
  static double aux, err;

  // Initial eigenvector
  static Vec<double> lambdaMin(1);
  for (auto i = 0; i < order; i++)
    v[i] = 1. / order;
  auto normV = norm(v, 2);
  for (auto i = 0; i < order; i++)
    v[i] /= normV; // normalizing using euclidian norm

  int maxIter = 100000;
  auto count = 0;
  auto lambda0 = 1.;
  auto tol = 1.e-15;
  auto A0 = ModifA;
  for (auto j = 0; j < maxIter; j++)
  {
    // modifA * w = v
    ModifA = A0;
    ludcmp(ModifA, order, index, aux);
    lubksb(ModifA, order, index, v);
    normV = norm(v, 2);
    for (auto i = 0; i < order; i++)
      v[i] /= normV;
    auto auxV = v;
    matMul(auxV, A, v, order, order, order, 1, false);
    matMul(lambdaMin, v, auxV, 1, order, order, 1, false);
    err = lambda0 / lambdaMin[0] - 1.;
    auto test = err * err < tol * tol;
    if ((count > 0) && (test))
      break;
    lambda0 = lambdaMin[0];
    count++;
  }

  /*// Calculating the eigenvector associated to lambdaMin
  for (auto i = 0; i < order; i++)
  {
    for (auto j = 0; j < order; j++)
    {
      ModifA[j+i*order] = A[j+i*order] - lambdaMin[0]*(i==j?1.:0.);
    }
  }
  for (auto i = 0; i < order; i++) v[i] = 0.;
  ludcmp(ModifA,order,index,aux);
  lubksb(ModifA,order,index,v);
  normV = norm(v,2);
  for (auto i = 0; i < order; i++) v[i] /= normV; */

  if (count == maxIter)
    std::cout << "Calculation of smallest eigenvalue did not converge at iteration = "
              << k << "\nError in lambda = " << err << "\nlambda = " << lambdaMin[0] << std::endl;

  return lambdaMin[0];
}

auto flashMichelsen(Vec<double> &lnK, double &T, double &P, Vec<double> &x, Vec<double> &y,
  Vec<double> &z, double &beta, param &parameters, int idx, int ncomp, FlashOpts &opts, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  // T, P, and lnK enter as initial guesses (Specified variable is the exception).
  // The specified variable will have index "idx".

  if (opts.Verbose)
    std::cout << std::scientific << std::setprecision(8);

  auto a = lnK.size();
  auto b = z.size();
  auto c = x.size();
  auto d = y.size();
  assert(("lnK, z, y, x vectors should have the same size", ((a == b) && (b == c) && (c == d))));
  assert(("The number of components should be the size of lnK, z, y, x vectors", ((a == ncomp))));

  std::cout << "\nStarting Flash calculation with Beta = " << beta << "\nGood initial estimates are required for liquid and vapor molar fractions" << std::endl;

  // Maximum number of Newton iterations
  auto kmax = opts.MaxNewtonIter;

  // Tolerance for the Newton iterations
  auto abs_error = opts.NewtonTol;

  int i;
  double aux, mix_err;
  auto nvar = ncomp + 2;
  static Vec<double> X(nvar), dXdS(nvar), deltaX(nvar), FF(nvar), dFdX(nvar * nvar), dFdS(nvar);
  static Vec<int> idxLU(nvar);
  X.resize(nvar);
  deltaX.resize(nvar);
  FF.resize(nvar);
  dFdX.resize(nvar * nvar);
  dFdS.resize(nvar);
  idxLU.resize(nvar);

  for (i = 0; i < ncomp; i++)
    X[i] = log(y[i] / x[i]); // initial guess for lnK
  X[ncomp] = std::log(T);
  X[ncomp + 1] = std::log(P);

  auto SS = X[idx];

  // Evaluate function and Jacobian
  static bool convergeDensity;
  IsocurveEquations(FF, dFdX, dFdS, X, beta, z, SS, idx, parameters, true, ncomp, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  if (!convergeDensity)
  {
    std::cout << "Density did not converge during flash calculation" << std::endl;
    return;
  }

  auto Converged = false;
  auto Diverged = false;
  auto k = 0;

  if (opts.EvalAnalyticalJacobian)
  {
    while ((!Converged) && (!Diverged))
    {
      // Increment iteration counter
      k++;

      // Newton update
      // LU decomposition and Back Substitution to solve the linear system:
      // dFdX * deltaX = -FF
      for (i = 0; i < nvar; i++)
        deltaX[i] = FF[i];
      ludcmp(dFdX, nvar, idxLU, aux);
      lubksb(dFdX, nvar, idxLU, deltaX);
      for (i = 0; i < nvar; i++)
        X[i] -= deltaX[i];

      //  Check for convergence
      mix_err = mixed_error(deltaX, X, abs_error);
      Converged = (mix_err < 1.);
      Diverged = (k >= kmax);

      // Evaluate function and Jacobian Analytically using new X
      if ((!Converged) && (!Diverged))
        IsocurveEquations(FF, dFdX, dFdS, X, beta, z, SS, idx, parameters, true, ncomp, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    }
    if (opts.Verbose)
    {
      std::cout << "Variable updated index: " << idx << std::endl;
      std::cout << "Mixed error in Newton's method (should be < 1): " << mix_err << std::endl;
      std::cout << "Nº of Newton iterations: " << k << std::endl;
      for (i = 0; i < ncomp; i++)
        std::cout << "lnK[" << i << "]\t\t";
      std::cout << "T (K)\t\t\tP (MPa)" << std::endl;
      for (i = 0; i < ncomp; i++)
        std::cout << X[i] << "\t";
      std::cout << std::exp(X[ncomp]) << "\t\t" << std::exp(X[ncomp + 1]) / 1.e6 << "\n"
                << std::endl;
    }
  }
  else
  {
    while ((!Converged) && (!Diverged))
    {
      // Increment iteration counter
      k++;

      // Newton update
      // LU decomposition and Back Substitution to solve the linear system:
      // dFdX * deltaX = -FF
      for (i = 0; i < nvar; i++)
        deltaX[i] = FF[i];
      ludcmp(dFdX, nvar, idxLU, aux);
      lubksb(dFdX, nvar, idxLU, deltaX);
      for (i = 0; i < nvar; i++)
        X[i] -= deltaX[i];

      //  Check for convergence
      mix_err = mixed_error(deltaX, X, abs_error);
      Converged = (mix_err < 1.);
      Diverged = (k >= kmax);

      // Evaluate function and Jacobian Numerically
      if ((!Converged) && (!Diverged))
        NumericalJacobianMichelsenIsocurveAlgorithm(FF, X, dFdX, dFdS, parameters, nvar, ncomp, beta, z, SS, idx, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    }
    if (opts.Verbose)
    {
      std::cout << "Variable updated index: " << idx << std::endl;
      std::cout << "Mixed error in Newton's method (should be < 1): " << mix_err << std::endl;
      std::cout << "Nº of Newton iterations: " << k << std::endl;
      for (i = 0; i < ncomp; i++)
        std::cout << "lnK[" << i << "]\t\t";
      std::cout << "T (K)\t\t\tP (MPa)" << std::endl;
      for (i = 0; i < ncomp; i++)
        std::cout << X[i] << "\t";
      std::cout << std::exp(X[ncomp]) << "\t\t" << std::exp(X[ncomp + 1]) / 1.e6 << "\n"
                << std::endl;
    }
  }

  for (i = 0; i < ncomp; i++)
  {
    lnK[i] = X[i];
    aux = std::exp(lnK[i]);
    x[i] = z[i] / (1. - beta + beta * aux);
    y[i] = aux * x[i];
  }
  T = std::exp(X[ncomp]);
  P = std::exp(X[ncomp + 1]);

  if (k == kmax)
    std::cout << "Flash calculation did not converge" << std::endl;
  else
    std::cout << "Flash calculation converged for T = " << T << " K " << " and P = " << P / 1.e6 << " MPa" << std::endl;
}

auto flashAtConst_T_and_P_finding_beta(Vec<double> &lnK, double T, double P, Vec<double> &x_liq,
  Vec<double> &x_vap, Vec<double> &z, double &beta, param &parameters, FlashOpts &opts,
  int &niterNewton, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  // newtIter is zero-initialized so the iteration report is defined on every exit path.
  int newtIter = 0, k, i, j, count = 0, count_newton, max_iter = opts.MaxNewtonIter, max_iter_newton = opts.MaxNewtonIter;
  auto dim = parameters.m.size();
  static Vec<double> K(dim), ln_fug_coeff_liq(dim), ln_fug_coeff_vap(dim), DlnFugDT(dim),
      DlnFugDP(dim), DlnFugDx(dim * dim), x_liq0(dim), x_vap0(dim), lnErrL(dim), lnErrV(dim);
  ln_fug_coeff_liq.resize(dim);
  ln_fug_coeff_vap.resize(dim);
  DlnFugDT.resize(dim);
  DlnFugDP.resize(dim);
  DlnFugDx.resize(dim * dim);
  x_liq0.resize(dim);
  x_vap0.resize(dim);
  lnErrL.resize(dim);
  lnErrV.resize(dim);
  // Saturation-state flags start false and are set once the equilibrium type is known.
  bool testBubPoint = false, testDewPoint = false, testSubCooled = false, testSupHeated = false;
  static double maxlnErrLiq, maxlnErrVap;

  // lambda function that calculates the rachford-rice equation and its derivative
  auto rachford_rice = [&](double &F, double &F_prime, double beta) -> void
  {
    F = F_prime = 0.;
    for (auto j = 0; j < dim; j++)
    {
      F += z[j] * (K[j] - 1.) / (1. + beta * (K[j] - 1.));
      F_prime -= z[j] * (K[j] - 1.) * (K[j] - 1.) / (1. + beta * (K[j] - 1.)) / (1. + beta * (K[j] - 1.));
    }
  };

  auto tol = opts.NewtonTol;

  // Initial guess for x_vap and x_liq
  for (i = 0; i < dim; i++)
  {
    x_liq0[i] = x_liq[i];
    x_vap0[i] = x_vap[i];
  }

  static bool convergeDensity;
  // Quality of the roots of the last EOS evaluation and the physical stop flag (see pabsch policy).
  PhaseRootQuality root_liq, root_vap;
  bool physical_stop = false;
  // Opt-in physical stopping policy (FlashOpts::PhysicalStopPolicy); legacy behavior otherwise.
  const bool physical_policy = opts.PhysicalStopPolicy;
  getlnFugAndDerivfromTP(1, ln_fug_coeff_vap, DlnFugDP, DlnFugDT, DlnFugDx, T, P, x_vap, parameters, true, false, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components,&root_vap);
  getlnFugAndDerivfromTP(0, ln_fug_coeff_liq, DlnFugDP, DlnFugDT, DlnFugDx, T, P, x_liq, parameters, true, false, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components,&root_liq);

  // K initial guess
  for (i = 0; i < dim; i++)
    K[i] = std::exp(ln_fug_coeff_liq[i] - ln_fug_coeff_vap[i]);

  static double F, F_prime, dbeta, errorbeta, beta_new;
  static double F0, F_prime0, F1, F_prime1;

  // Keep terminal output quiet unless verbose mode is explicitly enabled.
  if (opts.Verbose)
    std::cout << "\nStarting Beta calculation" << std::endl;

  beta = 0.5;
  for (k = 0; k < max_iter; k++)
  {
    testBubPoint = testDewPoint = testSubCooled = testSupHeated = false;
    // Newton's Method
    count_newton = 0;
    double beta_lo = 0.0, beta_hi = 1.0; // bracket of the Rachford-Rice root
    for (i = 0; i < max_iter_newton; i++)
    {
      rachford_rice(F0, F_prime0, 0.);
      rachford_rice(F1, F_prime1, 1.);

      if ((F0 > tol) && (F1 > tol)) // superheated vapour
        testSupHeated = true;

      if ((F0 > tol) && (abs(F1) < tol)) // dew
        testDewPoint = true;

      if ((abs(F0) < tol) && (F1 < -tol)) // Bubble
        testBubPoint = true;

      if ((F0 < -tol) && (F1 < -tol)) // subcooled liquid
        testSubCooled = true;

      count_newton++;
      if (!physical_policy)
      {
        // Legacy Newton step, stopped by the relative beta change.
        rachford_rice(F, F_prime, beta);
        dbeta = -F / F_prime;
        beta_new = beta + dbeta;
        if (beta_new > 1. || beta_new < 0.)
          beta_new = beta * 0.5; // original line
        errorbeta = abs(beta_new / beta - 1.);
        if (errorbeta < tol) break;
        beta = beta_new;
        continue;
      }
      // Physical policy: bracketed Newton controlled by the Rachford-Rice residual.
      rachford_rice(F, F_prime, beta);
      // The Rachford-Rice residual (material balance), not the beta step size, controls this loop.
      if (std::isfinite(F) && std::abs(F) <= 1.e-13)
      {
        errorbeta = 0.0;
        break;
      }
      // The RR function is monotone decreasing; anything else cannot be bracketed.
      if (!std::isfinite(F) || !std::isfinite(F_prime) || F_prime >= 0.0) break;
      if (F > 0.0) beta_lo = beta; else beta_hi = beta;
      dbeta = -F / F_prime;
      beta_new = beta + dbeta;
      // Fall back to bisection when Newton leaves the current bracket.
      if (!std::isfinite(beta_new) || beta_new <= beta_lo || beta_new >= beta_hi)
        beta_new = beta_lo + (beta_hi - beta_lo) / 2.0;
      errorbeta = std::abs(beta_new - beta);
      beta = beta_new;
    }
    // End Newton's Method

    for (i = 0; i < dim; i++)
    {
      x_liq[i] = z[i] / (1. + beta * (K[i] - 1.));
      x_vap[i] = x_liq[i] * K[i];
    }
    auto summmx = 0.,summmy = 0.;
    for (i = 0; i < dim; i++) {summmx += x_liq[i]; summmy += x_vap[i]; }
    for (i = 0; i < dim; i++) {x_liq[i] /= summmx; x_vap[i] /= summmy; }

    for (i = 0; i < dim; i++)
    {
       lnErrL[i] = abs(x_liq[i] - x_liq0[i]);
       lnErrV[i] = abs(x_vap[i] - x_vap0[i]);
      //lnErrL[i] = std::log(x_liq[i]/x_liq0[i]); // if x_liq[i]=x_liq0[i], log(1) = 0 
      //lnErrV[i] = std::log(x_vap[i]/x_vap0[i]);
      x_liq0[i] = x_liq[i];
      x_vap0[i] = x_vap[i];
    }
    maxlnErrLiq = norm(lnErrL, 0);
    maxlnErrVap = norm(lnErrV, 0);

    // Testing convergence
    if (opts.Verbose)
    {
      if (count_newton == max_iter_newton)
      {
        std::cout << "\nIteration " << k << " : Newton's Method DID NOT CONVERGE for T P flash calculation at " << P / 1.e6 << " MPa" << std::endl;
        newtIter = count_newton;
      }
      if (testBubPoint)
        std::cout << "\nBubble Point" << std::endl;
      if (testDewPoint)
        std::cout << "\nDew Point" << std::endl;
      if (testSubCooled)
        std::cout << "\nSubcooled liquid" << std::endl;
      if (testSupHeated)
        std::cout << "\nSuperheated vapor" << std::endl;
      else
      {
        std::cout << "\nIteration " << k << " : Newton's Method CONVERGED for T P flash calculation at " << P / 1.e6 << " MPa" << std::endl;
        newtIter = count_newton + 1;
      }
      std::cout << "Rela. error in Newton's method : " << errorbeta << std::endl;
      std::cout << "Error in liquid molar fraction : " << maxlnErrLiq << std::endl;
      std::cout << "Error in vapor molar fraction : " << maxlnErrVap << std::endl;
      std::cout << "Nº of Newton iterations: " << newtIter << std::endl;
      std::cout << "Beta = " << beta << std::endl;
    }
    // Legacy composition-step criterion; with the physical policy it is a diagnostic only.
    if (!physical_policy && (maxlnErrLiq < tol) && (maxlnErrVap < tol)) break;

    // Updating K
    static bool convergeDensity;
    getlnFugAndDerivfromTP(1, ln_fug_coeff_vap, DlnFugDP, DlnFugDT, DlnFugDx, T, P, x_vap, parameters, true, false, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components,&root_vap);
    getlnFugAndDerivfromTP(0, ln_fug_coeff_liq, DlnFugDP, DlnFugDT, DlnFugDx, T, P, x_liq, parameters, true, false, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components,&root_liq);

    // Accept only a state whose fresh fugacities, material balance, normalization and density roots
    // satisfy the physical policy (isofugacity 1e-10, closures 1e-12, pressure 1e-9, dP/drho > 0).
    if (physical_policy)
    {
      bool ok = std::isfinite(beta) && beta >= 0.0 && beta <= 1.0 && count_newton < max_iter_newton &&
                phase_root_is_valid(root_liq) && phase_root_is_valid(root_vap);
      double sum_x = 0.0, sum_y = 0.0;
      for (i = 0; i < dim; ++i)
      {
        sum_x += x_liq[i];
        sum_y += x_vap[i];
        const auto fug = std::log(x_liq[i]) + ln_fug_coeff_liq[i] - std::log(x_vap[i]) - ln_fug_coeff_vap[i];
        const auto balance = (1.0 - beta) * x_liq[i] + beta * x_vap[i] - z[i];
        ok = ok && x_liq[i] > 0.0 && x_liq[i] <= 1.0 && x_vap[i] > 0.0 && x_vap[i] <= 1.0 && std::isfinite(fug) &&
             std::abs(fug) <= pabsch_fugacity_tol && std::isfinite(balance) && std::abs(balance) <= pabsch_closure_tol;
      }
      if (ok && std::abs(sum_x - 1.0) <= pabsch_closure_tol && std::abs(sum_y - 1.0) <= pabsch_closure_tol)
      {
        physical_stop = true;
        break;
      }
    }

    for (i = 0; i < dim; i++)
    {
      K[i] = std::exp(ln_fug_coeff_liq[i] - ln_fug_coeff_vap[i]);
      lnK[i] = std::log(K[i]);
    }    

    count++;
  }

  niterNewton = k;

  // Final-state diagnostics for the regression checkers (guarded by PCSAFT_PABSCH_DIAGNOSTICS).
  if (physical_policy && pabsch_diagnostics_enabled())
  {
    getlnFugAndDerivfromTP(1, ln_fug_coeff_vap, DlnFugDP, DlnFugDT, DlnFugDx, T, P, x_vap, parameters, true, false,
      convergeDensity, sigma_function_of_T, SigmaComponents, kij_function_of_T, components, &root_vap);
    getlnFugAndDerivfromTP(0, ln_fug_coeff_liq, DlnFugDP, DlnFugDT, DlnFugDx, T, P, x_liq, parameters, true, false,
      convergeDensity, sigma_function_of_T, SigmaComponents, kij_function_of_T, components, &root_liq);
    std::ostringstream line;
    line << std::scientific << std::setprecision(17) << "PABSCH_BINARY_PHYS " << physical_stop << ' ' << k << ' '
         << max_iter << ' ' << root_liq.ok << ' ' << root_vap.ok << ' ' << root_liq.pressure_error << ' '
         << root_vap.pressure_error << ' ' << root_liq.density << ' ' << root_vap.density << ' ' << root_liq.pd << ' '
         << root_vap.pd << ' ' << beta;
    double sum_x = 0.0, sum_y = 0.0;
    for (i = 0; i < dim; ++i)
    {
      sum_x += x_liq[i];
      sum_y += x_vap[i];
    }
    line << ' ' << sum_x - 1.0 << ' ' << sum_y - 1.0;
    for (i = 0; i < dim; ++i)
      line << ' ' << x_liq[i] << ' ' << x_vap[i] << ' '
           << std::log(x_liq[i]) + ln_fug_coeff_liq[i] - std::log(x_vap[i]) - ln_fug_coeff_vap[i] << ' '
           << (1.0 - beta) * x_liq[i] + beta * x_vap[i] - z[i];
    std::cout << line.str() << '\n';
  }

  // Keep terminal output quiet unless verbose mode is explicitly enabled.
  if (opts.Verbose)
  {
    if (count == max_iter)
      std::cout << "\nBeta calculation did not converge" << " at T = " << T << " K " << " and P = " << P / 1.e6 << " MPa\nRetry increasing the number of iterations or the tolerance" << std::endl;
    else
      std::cout << "\nBeta has been calculated at T = " << T << " K " << " and P = " << P / 1.e6 << " MPa\nBeta = " << beta << "\nNº iterations = " << ++count << std::endl;
    if (testBubPoint)
      std::cout << "Bubble Point" << std::endl;
    if (testDewPoint)
      std::cout << "Dew Point" << std::endl;
    if (testSubCooled)
      std::cout << "Subcooled liquid" << std::endl;
    if (testSupHeated)
      std::cout << "Superheated vapor" << std::endl;
  }
}

auto Bubble_P(Vec<double> &lnK, double T, double &P, Vec<double> &x_liq, Vec<double> &x_vap, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  // ----- Michelsen Algorithm (2004) -----
  // Bubble P calculation knowing T and x_liq (molar fraction of liquid phase),
  // it should determine x_vap (molar fraction of vapor phase) and P.
  // The feed composition z is equals to x_liq, because the vapor is the incipient phase.
  // The initial guess for x_vap[0], P0 should be precise.

  int count, max_iter = 25;
  auto dim = parameters.m.size();
  static Vec<double> K(dim), ln_fug_coeff_liq(dim), ln_fug_coeff_vap(dim),
      Dln_fug_coeff_liq_DP(dim), Dln_fug_coeff_vap_DP(dim), DlnFugDT(dim), DlnFugDx(dim * dim), error_y(dim);
  K.resize(dim, 0.);
  ln_fug_coeff_liq.resize(dim, 0.);
  ln_fug_coeff_vap.resize(dim, 0.);
  Dln_fug_coeff_liq_DP.resize(dim, 0.);
  Dln_fug_coeff_vap_DP.resize(dim, 0.);
  DlnFugDT.resize(dim, 0.);
  DlnFugDx.resize(dim * dim, 0.);
  error_y.resize(dim, 0.);

  // Initial guesses for P and x_vap
  auto x_vap0 = x_vap;
  auto P0 = P;

  // Relaxing factor
  auto alpha = 1.e-2;

  count = 0;
  double dP;
  static bool convergeDensity;
  for (auto j = 0; j < max_iter; j++) // loop for converging x_vap
  {
    auto errorP = 0.;
    auto count_P = 0;
    double f, dfdP, sum;

    for (auto k = 0; k < max_iter; k++) // loop for converging pressure
    {

      // Calculating liquid fugacities and its derivatives.
      getlnFugAndDerivfromTP(0, ln_fug_coeff_liq, Dln_fug_coeff_liq_DP, DlnFugDT, DlnFugDx, T, P, x_liq, parameters, true, true, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      if (!convergeDensity) { k = max_iter; break; }

      // Calculating initial vapor fugacities and its derivatives
      getlnFugAndDerivfromTP(1, ln_fug_coeff_vap, Dln_fug_coeff_vap_DP, DlnFugDT, DlnFugDx, T, P, x_vap, parameters, true, true, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      if (!convergeDensity) { k = max_iter; break; }

      sum = 0.;
      for (auto i = 0; i < dim; i++)
      {
        K[i] = exp(ln_fug_coeff_liq[i] - ln_fug_coeff_vap[i]);
        sum += x_liq[i] * K[i];
      }

      f = sum - 1.;
      dfdP = 0.;
      for (auto i = 0; i < dim; i++)
        dfdP += x_liq[i] * K[i] * (Dln_fug_coeff_liq_DP[i] - Dln_fug_coeff_vap_DP[i]);

      dP = -f / dfdP;
      if (abs(dP) > P0 * 0.1)
        P = P0 + dP * alpha;
      else
        P = P0 + dP;
      errorP = abs((P - P0) / P);
      if (errorP < tolEqui)
        break;
      P0 = P;
      count_P++;
    }
    if (!convergeDensity) break;

    for (auto i = 0; i < dim; i++) x_vap[i] = K[i] * x_liq[i];

    sum = 0.;
    for (auto i = 0; i < dim; i++) sum += x_vap[i];
    for (auto i = 0; i < dim; i++) 
    {
      x_vap[i] /= sum;  
      error_y[i] = abs(x_vap[i] - x_vap0[i]);   
    }

    if (mixed_error(error_y, x_vap0, tolEqui) < 1.)
      break;
    x_vap0 = x_vap;

    count++;
  }

  for (auto i = 0; i < dim; i++)
    lnK[i] = std::log(K[i]);

  if (count == max_iter)
  {
    std::cout << " Bubble P calculation at T = " << T << " K " << " and x_liq[0] = "
              << x_liq[0] << " did not converge for y calculation (error_y = " << norm(error_y, 0) << ")" << std::endl;
  }
}

auto Dew_P(Vec<double> &lnK, double T, double &P, Vec<double> &x_liq, Vec<double> &x_vap, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  // ----- Michelsen Algorithm (2004) -----
  // Dew P calculation knowing T and x_vap (molar fraction of vapor phase),
  // it should determine x_liq (molar fraction of liquid phase) and P.
  // The feed composition z is equals to x_vap, because the liquid is the incipient phase.
  // The initial guess for x_liq[0], P0 should be precise.

  int count, max_iter = 100;
  auto dim = parameters.m.size();
  static Vec<double> K(dim), ln_fug_coeff_liq(dim), ln_fug_coeff_vap(dim),
      Dln_fug_coeff_liq_DP(dim), Dln_fug_coeff_vap_DP(dim), DlnFugDT(dim), DlnFugDx(dim * dim);
  K.resize(dim, 0.);
  ln_fug_coeff_liq.resize(dim, 0.);
  ln_fug_coeff_vap.resize(dim, 0.);
  Dln_fug_coeff_liq_DP.resize(dim, 0.);
  Dln_fug_coeff_vap_DP.resize(dim, 0.);
  DlnFugDT.resize(dim, 0.);
  DlnFugDx.resize(dim * dim, 0.);
  int k, kk;

  // Initial guesses for P and x_liq
  auto x_liq0 = x_liq;
  auto P0 = P;

  // Relaxing factor
  auto alpha = 1.e-3;

  count = 0;
  double error_x;
  static bool convergeDensity;
  for (kk = 0; kk < max_iter; kk++) // loop for converging x_liq
  {
    auto errorP = 0.;
    auto count_P = 0;
    for (k = 0; k < max_iter; k++) // loop for converging pressure
    {
      // Calculating initial liquid fugacities
      getlnFugAndDerivfromTP(0, ln_fug_coeff_liq, Dln_fug_coeff_liq_DP, DlnFugDT, DlnFugDx, T, P, x_liq, parameters, true, true, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

      // Calculating initial vapor fugacities
      getlnFugAndDerivfromTP(1, ln_fug_coeff_vap, Dln_fug_coeff_vap_DP, DlnFugDT, DlnFugDx, T, P, x_vap, parameters, true, true, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

      auto sum = 0.;
      for (auto i = 0; i < dim; i++)
      {
        K[i] = exp(ln_fug_coeff_liq[i] - ln_fug_coeff_vap[i]);
        sum += x_vap[i] / K[i];
      }

      auto f = sum - 1.;

      auto dfdP = 0.;
      for (auto i = 0; i < dim; i++)
        dfdP -= x_vap[i] / K[i] * (Dln_fug_coeff_liq_DP[i] - Dln_fug_coeff_vap_DP[i]);

      auto dP = -f / dfdP;
      if (abs(dP) > P0 * 0.1)
        P = P0 + dP * alpha;
      else
        P = P0 + dP;
      errorP = abs((P - P0) / P);
      if (errorP < tolEqui)
        break;
      P0 = P;
      count_P++;
    }
    error_x = 0.;
    for (auto i = 0; i < dim; i++)
    {
      x_liq[i] = x_vap[i] / K[i];
      error_x += abs(x_liq[i] - x_liq0[i]);
    }

    if (error_x < tolEqui)
      break;
    x_liq0 = x_liq;

    count++;
  }

  for (auto i = 0; i < dim; i++)
    lnK[i] = std::log(K[i]);

  if (count == max_iter)
  {
    std::cout << " Dew P calculation at T = " << T << " K " << " and x_vap[0] = "
              << x_vap[0] << " did not converge for x calculation (error_x = " << error_x << ")" << std::endl;
  }
}

auto Bubble_T(Vec<double> &lnK, double &T, double P, Vec<double> &x_liq, Vec<double> &x_vap, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  // ----- Michelsen Algorithm (2004) -----
  // Bubble T calculation knowing P and x_liq (molar fraction of liquid phase),
  // it should determine x_vap (molar fraction of vapor phase) and T.
  // The feed composition z is equals to x_liq, because the vapor is the incipient phase.
  // The initial guess for x_vap[0], T0 should be precise.

  int count, max_iter = 100;
  auto dim = parameters.m.size();
  static Vec<double> K(dim), ln_fug_coeff_liq(dim), ln_fug_coeff_vap(dim),
      Dln_fug_coeff_liq_DT(dim), Dln_fug_coeff_vap_DT(dim), DlnFugDP(dim), DlnFugDx(dim * dim), error_y(dim);
  K.resize(dim, 0.);
  ln_fug_coeff_liq.resize(dim, 0.);
  ln_fug_coeff_vap.resize(dim, 0.);
  Dln_fug_coeff_liq_DT.resize(dim, 0.);
  Dln_fug_coeff_vap_DT.resize(dim, 0.);
  DlnFugDP.resize(dim, 0.);
  DlnFugDx.resize(dim * dim, 0.);
  error_y.resize(dim, 0.);

  // Initial guesses for T and x_vap
  auto x_vap0 = x_vap;
  auto T0 = T;

  // Relaxing factor
  auto alpha = 1.e-3;

  count = 0;
  static bool convergeDensity;
  for (auto kk = 0; kk < max_iter; kk++) // loop for converging x_vap
  {
    double errorT;
    auto count_T = 0;
    for (auto k = 0; k < max_iter; k++)
    { // loop for converging temperature

      // Calculating liquid fugacities and its derivatives
      getlnFugAndDerivfromTP(0, ln_fug_coeff_liq, DlnFugDP, Dln_fug_coeff_liq_DT, DlnFugDx, T, P, x_liq, parameters, true, true, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

      // Calculating initial vapor fugacities and its derivatives
      getlnFugAndDerivfromTP(1, ln_fug_coeff_vap, DlnFugDP, Dln_fug_coeff_vap_DT, DlnFugDx, T, P, x_vap, parameters, true, true, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

      auto sum = 0.;
      for (auto i = 0; i < dim; i++)
      {
        K[i] = exp(ln_fug_coeff_liq[i] - ln_fug_coeff_vap[i]);
        sum += x_liq[i] * K[i];
      }
      auto f = sum - 1.;

      auto dfdT = 0.;
      for (auto j = 0; j < dim; j++)
        dfdT += x_liq[j] * K[j] * (Dln_fug_coeff_liq_DT[j] - Dln_fug_coeff_vap_DT[j]);

      auto dT = -f / dfdT;
      if (abs(dT) > T0 * 0.1)
        T = T0 + dT * alpha;
      else
        T = T0 + dT;
      errorT = abs((T - T0) / T);
      if (errorT < tolEqui)
        break;
      T0 = T;
      count_T++;
    }
    if (count_T == max_iter)
      std::cout << "\nBubble T calculation at P = " << P / 1.e5 << " bar " << " and x_liq[0] = " << x_liq[0] << " did not converge for T calculation (errorT = " << errorT << ") ,  T = " << T << " K" << std::endl;

    for (auto i = 0; i < dim; i++)
    {
      x_vap[i] = K[i] * x_liq[i];
      error_y[i] = abs(x_vap[i] - x_vap0[i]);
    }

    if (mixed_error(error_y, x_vap0, tolEqui) < 1.)
      break;
    x_vap0 = x_vap;

    count++;
  }

  for (auto i = 0; i < dim; i++)
    lnK[i] = std::log(K[i]);

  if (count == max_iter)
  {
    std::cout << " Bubble T calculation at P = " << P / 1.e5 << " bar " << " and x_liq[0] = "
              << x_liq[0] << " did not converge for y calculation (error_y = " << norm(error_y, 0) << ")" << std::endl;
  }
}

auto Dew_T(Vec<double> &lnK, double &T, double P, Vec<double> &x_liq, Vec<double> &x_vap, param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  // ----- Michelsen Algorithm (2004) -----
  // Dew T calculation knowing P and x_vap (molar fraction of vapor phase),
  // it should determine x_liq (molar fraction of liquid phase) and T.
  // The feed composition z is equals to x_vap, because the liquid is the incipient phase.
  // The initial guess for x_liq[0], T0 should be precise.

  int count, max_iter = 100;
  auto dim = parameters.m.size();
  static Vec<double> K(dim), ln_fug_coeff_liq(dim), ln_fug_coeff_vap(dim),
      Dln_fug_coeff_liq_DT(dim), Dln_fug_coeff_vap_DT(dim), DlnFugDP(dim), DlnFugDx(dim * dim), error_x(dim);
  K.resize(dim, 0.);
  ln_fug_coeff_liq.resize(dim, 0.);
  ln_fug_coeff_vap.resize(dim, 0.);
  Dln_fug_coeff_liq_DT.resize(dim, 0.);
  Dln_fug_coeff_vap_DT.resize(dim, 0.);
  DlnFugDP.resize(dim, 0.);
  DlnFugDx.resize(dim * dim, 0.);
  error_x.resize(dim, 0.);
  int k, kk;

  // Initial guesses for T and x_liq
  auto x_liq0 = x_liq;
  auto T0 = T;

  // Relaxing factor
  auto alpha = 1.e-3;

  count = 0;
  static bool convergeDensity;
  for (kk = 0; kk < max_iter; kk++) // loop for converging x_liq
  {
    auto errorT = 0.;
    auto count_T = 0;
    for (k = 0; k < max_iter; k++) // loop for converging temperature
    {

      // Calculating liquid fugacities and its derivatives
      getlnFugAndDerivfromTP(0, ln_fug_coeff_liq, DlnFugDP, Dln_fug_coeff_liq_DT, DlnFugDx, T, P, x_liq, parameters, true, true, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

      // Calculating initial vapor fugacities and its derivatives
      getlnFugAndDerivfromTP(1, ln_fug_coeff_vap, DlnFugDP, Dln_fug_coeff_vap_DT, DlnFugDx, T, P, x_vap, parameters, true, true, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

      auto sum = 0.;
      for (auto i = 0; i < dim; i++)
      {
        K[i] = exp(ln_fug_coeff_liq[i] - ln_fug_coeff_vap[i]);
        sum += x_vap[i] / K[i];
      }
      auto f = sum - 1.;

      auto dfdT = 0.;
      for (auto i = 0; i < dim; i++)
        dfdT -= x_vap[i] / K[i] * (Dln_fug_coeff_liq_DT[i] - Dln_fug_coeff_vap_DT[i]);

      auto dT = -f / dfdT;
      if (abs(dT) > T0 * 0.1)
        T = T0 + dT * alpha;
      else
        T = T0 + dT;
      errorT = abs((T - T0) / T);
      if (errorT < tolEqui)
        break;
      T0 = T;
      count_T++;
    }
    if (count_T == max_iter)
      std::cout << "\nDew T calculation at P = " << P / 1.e5 << " bar " << " and x_vap[0] = " << x_vap[0] << " did not converge for T calculation (errorT = " << errorT << "),  T = " << T << " K" << std::endl;

    for (auto i = 0; i < dim; i++)
    {
      x_liq[i] = x_vap[i] / K[i];
      error_x[i] = abs(x_liq[i] - x_liq0[i]);
    }

    if (mixed_error(error_x, x_liq0, tolEqui) < 1.)
      break;
    x_liq0 = x_liq;

    count++;
  }

  for (auto i = 0; i < dim; i++)
    lnK[i] = std::log(K[i]);

  if (count == max_iter)
  {
    std::cout << " Dew T calculation at P = " << P / 1.e5 << " bar " << " and x_vap[0] = "
              << x_vap[0] << " did not converge for y calculation (Max abs error of x = " << norm(error_x, 0) << ")" << std::endl;
  }
}

// Preserve the existing fugacity entry point and Pabsch root-selection defaults.
auto getlnFugAndDerivfromTP(int flagPhase, Vec<double> &lnFug, Vec<double> &DlnFugDP,
  Vec<double> &DlnFugDT, Vec<double> &DlnFugDx, double T, double P, Vec<double> &x,
  param &parameters, bool calc_lnFug, bool calc_DlnFug, bool &convergeDensity,
  pcsaft_par_as_func_of_T sigma_function_of_T, const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T, const Vec<String> &components, PhaseRootQuality *out_root) -> void
{
  evaluate_phase_fugacity(flagPhase, lnFug, DlnFugDP, DlnFugDT, DlnFugDx, T, P, x, parameters,
    calc_lnFug, calc_DlnFug, convergeDensity, sigma_function_of_T, SigmaComponents,
    kij_function_of_T, components, out_root, {});
}

// Share the same EOS evaluation and derivative extraction with seeded density continuation.
auto evaluate_phase_fugacity(int flagPhase, Vec<double> &lnFug, Vec<double> &DlnFugDP,
  Vec<double> &DlnFugDT, Vec<double> &DlnFugDx, double T, double P, Vec<double> &x,
  param &parameters, bool calc_lnFug, bool calc_DlnFug, bool &convergeDensity, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components,
  PhaseRootQuality *out_root, PhaseRootControl root_control) -> void
{
  // DlnFugDP derivative of lnFugCoeff wrt pressure at constant T and molar fractions
  // DlnFugDT derivative of lnFugCoeff wrt temperature at constant P and molar fractions
  // DlnFugDx derivative of lnFugCoeff wrt molar fractions at constant T and P

  auto dim = x.size();

  if (lnFug.size() != dim) lnFug.assign(dim, 0.0);
  if (DlnFugDP.size() != dim) DlnFugDP.assign(dim, 0.0);
  if (DlnFugDT.size() != dim) DlnFugDT.assign(dim, 0.0);
  if (DlnFugDx.size() != dim * dim) DlnFugDx.assign(dim * dim, 0.0);

  assert(("lnFugCoeff, DlnFugDP, DlnFugDT should have the same size which should be the sqrt of the DlnFugDx size",
          ((lnFug.size() == DlnFugDP.size()) && (DlnFugDT.size() == DlnFugDP.size()) &&
           (lnFug.size() * lnFug.size() == DlnFugDx.size()))));

  // flagPhase = 0, for liquid phase
  // flagPhase = 1, for vapor phase

  assert(("Please select flagPhase = 0 for liquid phase, or \n flagPhase = 1 for vapor phase",
          (flagPhase == 0 || flagPhase == 1)));
        
  static result_T_P propsTP;
  static pcsaftProp propsTrho;
  propsTP.setElementsZero();
  propsTrho.setElementsZero();

  /*result_T_P propsTP;
  pcsaftProp propsTrho;*/

  convergeDensity = true;
  if (out_root != nullptr) *out_root = PhaseRootQuality{};

  // Select the densest liquid or lightest vapor root when there is no continuation seed.
  auto rho = root_control.density_seed;
  if (rho == 0.0)
  {
    // Reserve the bounded root-dependent results before the first evaluation at this dimension.
    propsTP.rho.reserve(zbrak_max_pressure_roots);
    propsTP.mu.reserve(dim * zbrak_max_pressure_roots);
    propsTP.ln_fugacity_coefficients.reserve(dim * zbrak_max_pressure_roots);
    propsTP.Ares.reserve(zbrak_max_pressure_roots);
    propsTP.Gres.reserve(zbrak_max_pressure_roots);
    pcsaft_T_P(propsTP, T, P, x, parameters, sigma_function_of_T, SigmaComponents,
      kij_function_of_T, components, root_control.log_density_failures);
    if (propsTP.rho.empty())
    {
      convergeDensity = false;
      return;
    }
    rho = flagPhase == 0 ? *std::max_element(propsTP.rho.begin(), propsTP.rho.end())
                         : *std::min_element(propsTP.rho.begin(), propsTP.rho.end());
  }
  // A strict caller requires a positive finite density before evaluating fugacity.
  if (root_control.require_valid_root && (!std::isfinite(rho) || rho <= 0.0))
  {
    convergeDensity = false;
    return;
  }
  pcsaft_T_rho(propsTrho, T, rho, x, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

  // Local Newton polish of the selected root when its pressure error exceeds the target. It uses the
  // analytic dP/drho, stays within 1e-5 of the original density (same density branch), needs dP/drho > 0
  // and keeps the best density actually evaluated by the EOS (no extrapolated fugacity).
  if (P > 0.0 && std::isfinite(propsTrho.P) && std::isfinite(propsTrho.PD) && propsTrho.PD > 0.0 &&
      std::abs(propsTrho.P / P - 1.0) > root_control.pressure_tolerance)
  {
    const auto original_rho = rho;
    auto best_rho = original_rho;
    auto best_error = std::abs(propsTrho.P / P - 1.0);
    auto trial_rho = original_rho;
    for (auto step = 0; step < 8 && best_error > root_control.pressure_tolerance; ++step)
    {
      if (!std::isfinite(propsTrho.PD) || propsTrho.PD <= 0.0 || !std::isfinite(propsTrho.P)) break;
      const auto next = trial_rho + (P - propsTrho.P) / propsTrho.PD;
      if (!std::isfinite(next) || next <= 0.0 || next == trial_rho ||
          std::abs(next - original_rho) > 1.e-5 * original_rho) break;
      trial_rho = next;
      pcsaft_T_rho(propsTrho, T, trial_rho, x, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      const auto error = std::abs(propsTrho.P / P - 1.0);
      if (std::isfinite(error) && std::isfinite(propsTrho.PD) && propsTrho.PD > 0.0 && error < best_error)
      {
        best_error = error;
        best_rho = trial_rho;
      }
    }
    // Restore the best actual EOS evaluation when the last trial was not the best one.
    if (trial_rho != best_rho)
      pcsaft_T_rho(propsTrho, T, best_rho, x, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    rho = best_rho;
  }

  // Validate the selected root before any implicit constant-pressure derivative.
  const PhaseRootQuality root{true, propsTrho.P / P - 1.0, propsTrho.PD, rho};
  if (out_root != nullptr) *out_root = root;
  if ((root_control.require_valid_root && !phase_root_is_valid(root)) ||
      (calc_DlnFug && (!std::isfinite(root.pd) || root.pd == 0.0)))
  {
    convergeDensity = false;
    return;
  }

  if (calc_lnFug)
    for (auto i = 0; i < dim; i++)
      lnFug[i] = propsTrho.ln_fugacity_coefficients[i];

  if (calc_DlnFug)
  {
    for (auto i = 0; i < dim; i++)
      DlnFugDP[i] = propsTrho.D_ln_fugacity_coefficients_DP[i]; // DlnFugCoeffDP at constant T

    auto drhodTAtconstP = -propsTrho.PT / propsTrho.PD;
    for (auto i = 0; i < dim; i++)
    {
      DlnFugDT[i] = propsTrho.D_ln_fugacity_coefficients_DT[i];                                  // DlnFugCoeffDT at constant rho
      DlnFugDT[i] = DlnFugDT[i] + propsTrho.D_ln_fugacity_coefficients_Drho[i] * drhodTAtconstP; // DlnFugCoeffDT at constant P
    }

    for (auto i = 0; i < dim; i++)
    {
      for (auto j = 0; j < dim; j++)
      {
        DlnFugDx[j + i * dim] = propsTrho.D_ln_fugacity_coefficients_Dxj[j + i * dim]; // DlnFugCoeffDx at constant T and rho
        DlnFugDx[j + i * dim] = DlnFugDx[j + i * dim] - propsTrho.D_ln_fugacity_coefficients_Drho[i] *
                                                            propsTrho.Pxj[j] / propsTrho.PD; // DlnFugCoeffDx at constant T and P
      }
    }
  }
}

auto directObjFuncPhaseStability(int n, const double *X, int *undefined_flag, void *unused, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> double
{
  cntDirectEq++;

  static bool convergeDensity;

  if (flagDirectEq == 1)
    getlnFugAndDerivfromTP(1, lnFugBulkDirectEq, DlnFugDPDirectEq, DlnFugDTDirectEq, DlnFugDxDirectEq,
                           TDirectEq, PDirectEq, zDirectEq, parametersDirectEq, true, false, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  else
    getlnFugAndDerivfromTP(0, lnFugBulkDirectEq, DlnFugDPDirectEq, DlnFugDTDirectEq, DlnFugDxDirectEq, TDirectEq,
                           PDirectEq, zDirectEq, parametersDirectEq, true, false, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  for (auto i = 0; i < ncompDirectEq; i++)
    hDirectEq[i] = std::log(zDirectEq[i]) + lnFugBulkDirectEq[i];

  static Vec<double> IncPhaMolFrac;
  IncPhaMolFrac.resize(ncompDirectEq);
  for (auto i = 0; i < ncompDirectEq; i++)
    IncPhaMolFrac[i] = X[i];

  if (flagDirectEq == 1)
    getlnFugAndDerivfromTP(0, lnFugIncipDirectEq, DlnFugDPDirectEq, DlnFugDTDirectEq,
                           DlnFugDxDirectEq, TDirectEq, PDirectEq, IncPhaMolFrac, parametersDirectEq, true, false, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  else
    getlnFugAndDerivfromTP(1, lnFugIncipDirectEq, DlnFugDPDirectEq, DlnFugDTDirectEq, DlnFugDxDirectEq,
                           TDirectEq, PDirectEq, IncPhaMolFrac, parametersDirectEq, true, false, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

  auto sum = 0.;
  for (auto i = 0; i < ncompDirectEq; i++)
    sum += IncPhaMolFrac[i] * (log(IncPhaMolFrac[i]) +
                               lnFugIncipDirectEq[i] - hDirectEq[i] - 1.);
  sum += 1.;
  return sum;
}

auto stabilityAnalysis(int flag, double T0, double &T, double dT, double P, int niter, Vec<double> &z, Vec<double> &w,
  param &parameters, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  // flag = 0, to detect incipient vapor in liquid
  // flag = 1, to detect incipient liquid in vapor

  assert(("Please select flagDeriv = 0 to detect incipient vapor phase in liquid, or flag = 1 to detect incipient liquid phase in vapor",
          (flag == 0 || flag == 1)));

  if (flag == 0)
    std::cout << "\nStability Analysis for detecting incipient vapor in liquid (Bubble Point)" << std::endl;
  else
    std::cout << "\nStability Analysis for detecting incipient liquid in vapor (Dew Point)" << std::endl;

  T = T0;
  auto tdp = 1.;
  auto ncomp = parameters.m.size();
  static Vec<double> lnFugBulk(ncomp), DlnFugDT(ncomp), DlnFugDP(ncomp), DlnFugDx(ncomp * ncomp),
      lnFugIncip(ncomp), w0(ncomp), W(ncomp), dW(ncomp), g(ncomp), H(ncomp * ncomp), H0(ncomp * ncomp), Hinv(ncomp * ncomp);
  lnFugBulk.resize(ncomp);
  DlnFugDT.resize(ncomp);
  DlnFugDP.resize(ncomp);
  DlnFugDx.resize(ncomp * ncomp);
  lnFugIncip.resize(ncomp);
  W.resize(ncomp);
  w0.resize(ncomp, 1.);
  double h[ncomp], lnW[ncomp];
  auto countEstab = 0;
  double sum, err;
  int i, j;
  auto nsubiter = 50;
  auto eta = 1.e3;
  double aux;
  static Vec<int> idxMatrixInverse(ncomp);
  static Vec<double> column(ncomp);

  // Getting Global Variables for directObjFuncPhaseStability
  cntDirectEq = 0;
  flagDirectEq = flag;
  ncompDirectEq = ncomp;
  TDirectEq = T;
  PDirectEq = P;
  lnFugBulkDirectEq = lnFugBulk;
  DlnFugDPDirectEq = DlnFugDP;
  DlnFugDTDirectEq = DlnFugDT;
  DlnFugDxDirectEq = DlnFugDx;
  zDirectEq = z;
  hDirectEq.resize(ncomp);
  lnFugIncipDirectEq = lnFugIncip;
  parametersDirectEq = parameters;

  /*// Getting initial estimates for w to try to avoid bad initial guess which generates trivial solution w = z
  double l[ncomp], u[ncomp];
  for(i = 0; i < ncomp; i++) {l[i] = 0.; u[i] = 1.;}
  bool check;
  double X0[ncomp];
  auto maxits = 1000;
  auto max_feval = 1000;
  double minf;
  auto force_stop = 0;
  std::cout << "Direct optimization: ";
  auto info = direct_optimize(directObjFuncPhaseStability, NULL, ncomp, l, u, X0, &minf,
    maxits, max_feval, 0, 0, 0, 0, 0.0, -1.0, &force_stop, DIRECT_UNKNOWN_FGLOBAL, 0.0,
    0, DIRECT_ORIGINAL); // penultimate argument can be a file stream,
                          // stdout (for printing in terminal), or 0 to not print
  printf("min f = %g after %d evals, Temp = %g K, return value %d\n",minf, cntDirectEq,T, info);
  //assert(("Direct converged to the same value of density for liquid and vapor phases",(!(minf == 0))));
  // End Direct optimization for Newton's method initial guess
  for(i = 0; i < ncomp; i++) std::cout << "X0[" << i << "] = " << X0[i] << std::endl;
  for(i = 0; i < ncomp; i++) w[i] = X0[i];  */

  // if (flag == 1) std::fill(w.begin(),w.end(),1.5);
  // else std::fill(w.begin(),w.end(),1.e-2);
  // if (flag == 1) std::fill(w.begin(),w.end(),1.e-6);
  // else std::fill(w.begin(),w.end(),1.e-8);
  // std::fill(w.begin(),w.end(),1.e-4);

  std::fill(w.begin(), w.end(), 1. / ncomp);
  std::fill(w0.begin(), w0.end(), 1.);

  /*aux = 1./ncomp;
  std::fill(W.begin(),W.end(),aux);
  std::fill(w0.begin(),w0.end(),aux);*/

  static bool convergeDensity;
  while ((tdp > 0.) && (countEstab < niter))
  {
    if (flag == 1)
      getlnFugAndDerivfromTP(1, lnFugBulk, DlnFugDP, DlnFugDT, DlnFugDx, T, P, z, parameters, true, false, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    else
      getlnFugAndDerivfromTP(0, lnFugBulk, DlnFugDP, DlnFugDT, DlnFugDx, T, P, z, parameters, true, false, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    for (auto i = 0; i < ncomp; i++)
      h[i] = std::log(z[i]) + lnFugBulk[i];

    std::cout << "\nIteration " << countEstab << std::endl;

    // Converging w

    // Succesive substitution
    for (j = 0; j < nsubiter; j++)
    {
      sum = 0.;
      if (flag == 1)
        getlnFugAndDerivfromTP(0, lnFugIncip, DlnFugDP, DlnFugDT, DlnFugDx, T, P, w, parameters, true, false, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      else
        getlnFugAndDerivfromTP(1, lnFugIncip, DlnFugDP, DlnFugDT, DlnFugDx, T, P, w, parameters, true, false, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      for (i = 0; i < ncomp; i++)
      {
        lnW[i] = h[i] - lnFugIncip[i];
        W[i] = std::exp(lnW[i]);
        sum += W[i];
      }
      err = 0.;
      for (i = 0; i < ncomp; i++)
      {
        w[i] = W[i] / sum;
        err += std::abs(w[i] - w0[i]);
      }
      if (err < tolEqui)
        break;
      for (i = 0; i < ncomp; i++)
        w0[i] = w[i];
    }

    /*// Newton's Method  (Chap 9. page 236, Michelsen's book)
    // Converging alpha
    auto cntNewt = 0;
    do
    {
      if (flag == 1) getlnFugAndDerivfromTP(0,lnFugIncip,DlnFugDP,DlnFugDT,DlnFugDx,T,P,W,parameters,true,false);
      else getlnFugAndDerivfromTP(1,lnFugIncip,DlnFugDP,DlnFugDT,DlnFugDx,T,P,W,parameters,true,false);

      for (i = 0; i < ncomp; i++)
        g[i] = std::sqrt(W[i])*(std::log(W[i]) + lnFugIncip[i] - h[i]);
        //g[i] = std::log(W[i]) + lnFugIncip[i] - h[i];

      for (i = 0; i < ncomp; i++)
      {
        for (j = 0; j < ncomp; j++)
          H[j+i*ncomp] = (i==j ? 1.: 0.) + std::sqrt(W[i]*W[j])*DlnFugDx[j+i*ncomp] + eta*(i==j ? 1.: 0.); // last term is eta*S (S is the identity matrix in this formulation)
          //H[j+i*ncomp] = (i==j ? 1.: 0)/W[i] + DlnFugDx[j+i*ncomp];
      }
      for (i = 0; i < ncomp*ncomp; i++) H0[i] = H[i];

      // Calculate the inverse of H
      auto order = ncomp;
      ludcmp(H0,order,idxMatrixInverse,aux);
      for(auto j=0;j<order;j++)
      {
        for(auto i=0;i<order;i++) column[i]=0.;
        column[j]=1.;
        lubksb(H0,order,idxMatrixInverse,column);
        for(auto i=0;i<order;i++) Hinv[j+order*i]=column[i];
      }

      //matMul(dW,Hinv,H,ncomp,ncomp,ncomp,ncomp,true);
      matMul(dW,Hinv,g,ncomp,ncomp,ncomp,ncomp,false);

      for (i = 0; i < ncomp; i++)
      {
        W[i] = w0[i] - dW[i];
        w0[i] = W[i];
      }
      cntNewt++;
    } while ((norm(dW,0) > tolEqui) && (cntNewt < 10));
    for (i = 0; i < ncomp; i++) W[i] = W[i]*W[i]/4.; // Converts alpha to W[i] */

    // Verifying if converged to trivial solution (usually one phase region)
    auto verTrivSol = false;
    auto logdwz = w;
    for (i = 0; i < ncomp; i++)
      logdwz[i] = std::log(w[i]) - std::log(z[i]);
    if (norm(logdwz, 0) < 1.e-3)
    {
      std::fill(w.begin(), w.end(), 1. / ncomp);
      verTrivSol = true;
    }

    if (j == nsubiter)
      std::cout << "\tMax. number of subiterations (" << nsubiter << ") was reached\n\tNorm of error vector in incipient molar fraction = " << err << "\n\tIncipient molar fraction did not converge during stability analysis for T = " << T << " K, Let's update the temperature" << std::endl;
    else
      std::cout << "\tIteration converged with (" << j + 1 << ") subiterations\n\tNorm of error vector in incipient molar fraction = " << err << std::endl;

    countEstab++;
    T += dT;

    // Jumping Bad solutions
    if (err > 1.e10)
    {
      std::cout << "\tJumping bad solution: error in calculating w is = " << err
                << ", next T = " << T << " K" << std::endl;
      continue;
    }
    if (verTrivSol)
    {
      std::cout << "\tJumping bad solution: Trivial solution w = z, next T = " << T << " K" << std::endl;
      continue;
    }

    tdp = 0.;
    for (i = 0; i < ncomp; i++)
      tdp += W[i] * (log(W[i]) + lnFugIncip[i] - h[i] - 1.);
    tdp += 1.;

    std::cout << "\tT = " << T - dT << " , tdp = " << tdp << std::endl;
  }

  T -= dT;

  static result_T_P propsTP;
  pcsaft_T_P(propsTP, T, P, w, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  int idx;
  if (flag == 0)
    idx = std::min_element(propsTP.rho.begin(), propsTP.rho.end()) - propsTP.rho.begin();
  else
    idx = std::max_element(propsTP.rho.begin(), propsTP.rho.end()) - propsTP.rho.begin();
  auto rho = propsTP.rho[idx];

  if (countEstab == niter)
    std::cout << "\nStability analysis reached the maximum number of iterations: " << countEstab << ". The analyzed phase is stable in the provided temperature interval: " << T0 << " - " << T << " K" << std::endl;
  else
  {
    std::cout << "\nA second phase has been found at around T =  " << T << " K,\nDensity = " << rho << " mol/m³ \nThe approximated molar fraction: " << std::endl;
    for (i = 0; i < ncomp; i++)
      std::cout << "w[" << i << "] = " << w[i] << std::endl;
  }
}

auto createIsocurveOpts(IsocurveOpts &opts, bool EvalAnalyticalJacobian, int MaxNewtonIter, double NewtonTol,
  int TargetIter, double MaxDeltaSpec, double MinDeltaSpec, double MaxPercVarSpecVariable, double CritPointTol, bool UseCubicInterpolation,
  double MaxCondInterpol, bool ChangeSpecfVarBasedOnSensi, bool CalculateCritPoint,
  Pair<double, double> T_interval, bool Verbose, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  opts.MaxNewtonIter = MaxNewtonIter;
  opts.ChangeSpecfVarBasedOnSensi = ChangeSpecfVarBasedOnSensi;
  opts.EvalAnalyticalJacobian = EvalAnalyticalJacobian;
  opts.NewtonTol = NewtonTol;
  opts.TargetIter = TargetIter;
  opts.MaxDeltaSpec = MaxDeltaSpec;
  opts.MinDeltaSpec = MinDeltaSpec;
  opts.MaxPercVarSpecVariable = MaxPercVarSpecVariable; // if (MaxPercVarSpecVariable > 1.) dS will not be limited by maxX
  opts.CritPointTol = CritPointTol;
  opts.UseCubicInterpolation = UseCubicInterpolation;
  opts.MaxCondInterpol = MaxCondInterpol;
  opts.CalculateCritPoint = CalculateCritPoint;
  opts.T_interval = T_interval;
  opts.Verbose = Verbose;
}

auto createFlashOpts(FlashOpts &opts, bool EvalAnalyticalJacobian, int MaxNewtonIter, double NewtonTol,
                     bool Verbose) -> void
{
  opts.MaxNewtonIter = MaxNewtonIter;
  opts.EvalAnalyticalJacobian = EvalAnalyticalJacobian;
  opts.NewtonTol = NewtonTol;
  opts.Verbose = Verbose;
}

auto NumericalJacobianMichelsenIsocurveAlgorithm(Vec<double> &FF, Vec<double> &X,
  Vec<double> &dFdXnum, Vec<double> &dFdS, param &parameters, int nvar, int ncomp,
  double beta, Vec<double> &z, double SS, int idx, bool &convergeDensity, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  int i, j, k;
  double h;
  static Vec<double> FFnum(nvar), Xnum(nvar), dFdX(nvar * nvar);
  FFnum.resize(nvar);
  Xnum.resize(nvar);
  dFdX.resize(nvar * nvar);

  // Evaluate Function
  IsocurveEquations(FF, dFdX, dFdS, X, beta, z, SS, idx, parameters, false, ncomp, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

  for (i = 0; i < nvar; i++)
  {
    for (k = 0; k < nvar; k++)
      Xnum[k] = X[k];
    h = std::abs(X[i] * dbl_epsilon);
    Xnum[i] += h;
    IsocurveEquations(FFnum, dFdX, dFdS, Xnum, beta, z, SS, idx, parameters, false, ncomp, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    for (j = 0; j < nvar; j++)
      dFdXnum[i + nvar * j] = (FFnum[j] - FF[j]) / h;
  }
}

auto ResolveNewtonMichelsenAlgorithm(Vec<double> &X, Vec<double> &dXdS, int &k, double &mix_err,
  double SS, param &parameters, int nvar, FlashOpts &opts, int ncomp,
  double beta, Vec<double> &z, int idx, int iter_number, bool &convergeDensity, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  int i;
  double aux;
  auto abs_error = opts.NewtonTol;
  auto kmax = opts.MaxNewtonIter;
  static Vec<double> deltaX(nvar), FF(nvar), dFdX(nvar * nvar), dFdS(nvar);
  static Vec<int> idxLU(nvar);
  deltaX.resize(nvar);
  FF.resize(nvar);
  dFdX.resize(nvar * nvar);
  dFdS.resize(nvar);
  idxLU.resize(nvar);

  // Evaluate function and Jacobian
  IsocurveEquations(FF, dFdX, dFdS, X, beta, z, SS, idx, parameters, true, ncomp, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

  auto Converged = (norm(FF, 0) < abs_error);
  auto Diverged = false;
  k = 0;

  auto alpha = 1.e-0;

  if (opts.EvalAnalyticalJacobian)
  {
    do
    {
      // Increment iteration counter
      k++;

      // Newton update
      // LU decomposition and Back Substitution to solve the linear system:
      // dFdX * deltaX = -FF
      for (i = 0; i < nvar; i++)
        deltaX[i] = FF[i];
      ludcmp(dFdX, nvar, idxLU, aux);
      lubksb(dFdX, nvar, idxLU, deltaX);
      for (i = 0; i < nvar; i++)
        X[i] -= deltaX[i] * alpha;

      //  Check for convergence
      mix_err = mixed_error(deltaX, X, abs_error);
      Converged = (mix_err < 1.);
      Diverged = (k >= kmax);

      // Evaluate function and Jacobian Analytically using new X
      if ((!Converged) && (!Diverged))
        IsocurveEquations(FF, dFdX, dFdS, X, beta, z, SS, idx, parameters, true, ncomp, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    } while ((!Converged) && (!Diverged));
  }
  else
  {
    do
    {
      // Increment iteration counter
      k++;

      // Newton update
      // LU decomposition and Back Substitution to solve the linear system:
      // dFdX * deltaX = -FF
      for (i = 0; i < nvar; i++)
        deltaX[i] = FF[i];
      ludcmp(dFdX, nvar, idxLU, aux);
      lubksb(dFdX, nvar, idxLU, deltaX);
      for (i = 0; i < nvar; i++)
        X[i] -= deltaX[i] * alpha;

      //  Check for convergence
      mix_err = mixed_error(deltaX, X, abs_error);
      Converged = (mix_err < 1.);
      Diverged = (k >= kmax);

      // Evaluate function and Jacobian Numerically
      if ((!Converged) && (!Diverged))
        NumericalJacobianMichelsenIsocurveAlgorithm(FF, X, dFdX, dFdS, parameters, nvar, ncomp, beta, z, SS, idx, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    } while ((!Converged) && (!Diverged));
  }

  // Compute sensitivities
  // LU decomposition and Back Substitution to solve the linear system:
  // dFdX * dXdS = -dFdS
  // IsocurveEquations(FF,dFdX,dFdS,X,beta,z,SS,idx,parameters,true,ncomp,convergeDensity);
  // ludcmp(dFdX,nvar,idxLU,aux);
  lubksb(dFdX, nvar, idxLU, dFdS); // dFdS exits as dXdS, dFdX comes from Newton's Method already modified by LU decomposion
  for (i = 0; i < nvar; i++)
    dXdS[i] = -dFdS[i];

  if (Diverged)
  {
    std::cout << "\nNewton's method did not Converge for iteration: "
              << iter_number << std::endl;
    std::cout << "Mixed error =  " << mix_err << std::endl;
  }
}

auto computeIsocurve(std::ofstream &file, double T0, double P0, double &beta,
  EquilibriumType &EquiType, Vec<double> &z, int idx, param &parameters,
  IsocurveOpts &opts, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{

  // If sensibilities are not calculated, the specified variable does not change

  // assert(("Temperature, Pressure, lnK, x, and y vectors should be empty",
  //   (T.empty() && P.empty() && lnK.empty() && x.empty() && y.empty())));

  assert(("z vectors should have non zero size",
          (!z.empty())));

  assert(("Initial Temperature and Pressure should be positives",
          ((T0 > 0) && (P0 > 0))));

  // Maximum number of Newton iterations
  auto kmax = opts.MaxNewtonIter;

  // Tolerance for the Newton iterations
  auto abs_error = opts.NewtonTol;

  // Target number of iterations
  auto targetIter = opts.TargetIter;

  // Tolerance for the detection of the critical point
  auto crittol = opts.CritPointTol;

  // Maximum change in specification
  auto maxdS = opts.MaxDeltaSpec;

  // Minimum change in specification
  auto mindS = opts.MinDeltaSpec;

  // Max % of variation in the specified variable
  // if (maxX > 1.) dS will not be limited by maxX
  auto maxX = opts.MaxPercVarSpecVariable;

  // Whether to use polynomial regression or not
  auto UseCubicInterpolation = opts.UseCubicInterpolation;

  file << std::scientific << std::setprecision(16);

  // Creating log file
  static String logFileName;
  if (EquiType == Bubble)
    logFileName = "isocurveBubble.log";
  else if (EquiType == Dew)
    logFileName = "isocurveDew.log";
  else
    logFileName = "isocurveFractionalBeta.log";
  std::ofstream logFile(logFileName);
  logFile << std::scientific << std::setprecision(5);
  if (!logFile.is_open())
  {
    std::cout << "Error opening log file: `" << logFileName << "`" << std::endl;
    return;
  }

  // Initial Settings
  auto ncomp = z.size();
  int i, j, k;

  // normalizing z vector
  auto sumZ = 0.;
  for (i = 0; i < ncomp; i++)
    sumZ += z[i];
  for (i = 0; i < ncomp; i++)
    z[i] /= sumZ;

  // Critical properties are only meaningful when a critical point is found; start at zero.
  double Tc = 0., Pc = 0.;
  if (opts.CalculateCritPoint)
  {
    Vec<double> TcInitGuess, RhocInitGuess;
    trackCriticalPoints(TcInitGuess, RhocInitGuess, 2, 2, z, parameters, opts.T_interval,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    auto ncritPoints = TcInitGuess.size();
    auto maxIterT = 20;
    auto maxIterRho = 20;
    auto hrho = 1.e-5;
    auto hT = 1.e-5;
    auto tol = 1.e-8;
    bool converge;
    int nIterDensity;
    double rhoc, deterQ, B, C, D, DPDrho;
    for (i = 0; i < ncritPoints; i++)
    {
      rhoc = RhocInitGuess[i];
      Tc = TcInitGuess[i];
      HeidemanKhalil_Tc_Rhoc(rhoc, Tc, Pc, parameters, z, ncomp, maxIterT, maxIterRho, hrho, hT,
                             tol, converge, nIterDensity, deterQ, B, C, D, DPDrho,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      file << "\n\nCalculated Critical Point\nrhoc = " << rhoc << " mol/m³\n"
           << "Tc = " << Tc << " K\n"
           << "Pc = " << Pc << " Pa\n"
           << "\n";
    }
  }

  int idxNew, MaxIterStability = 1000;
  double dTGetPhase, fac = 1;
  auto T = T0; // just to create first position, T[0] will be calculated from P[0]
  auto P = P0;
  static Vec<double> x(ncomp), y(ncomp), lnK(ncomp);
  x.resize(ncomp);
  y.resize(ncomp);
  lnK.resize(ncomp);
  static result_T_P propsTP; // to calculate density
  static pcsaftProp propsTrho; // to calculate kappaT

  FlashOpts optsFlash;
  optsFlash.EvalAnalyticalJacobian = opts.EvalAnalyticalJacobian;
  optsFlash.MaxNewtonIter = opts.MaxNewtonIter;
  optsFlash.NewtonTol = opts.NewtonTol;
  optsFlash.Verbose = opts.Verbose;

  switch (EquiType)
  {
  case Bubble:
    beta = 0.;
    logFile << "\nBubble Line Calculations\nPhase stability calculation to find initial guesses Temperature and Vapor Molar Fraction" << std::endl;

    // Compute initial guess for equilibrium constants
    dTGetPhase = 1.;

    // it calculates initial guesses for y and temperature for P0
    stabilityAnalysis(0, T0, T, dTGetPhase, P, MaxIterStability, z, y, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    for (i = 0; i < ncomp; i++)
      lnK[i] = std::log(y[i] / z[i]);
    logFile << "\nStarting Bubble Line (beta = 0) calculations\n"
            << std::endl;
    break;

  case Dew:
    beta = 1.;
    logFile << "\nDew Line Calculations\nPhase stability calculation to find initial guesses Temperature and Liquid Molar Fraction" << std::endl;

    // Compute initial guess for equilibrium constants
    dTGetPhase = -1.;

    // it calculates initial guesses for x and temperature for P0
    stabilityAnalysis(1, T0, T, dTGetPhase, P, MaxIterStability, z, x, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    for (i = 0; i < ncomp; i++)
      lnK[i] = std::log(z[i] / x[i]);
    logFile << "\nStarting Dew Line (beta = 1) calculations\n"
            << std::endl;
    break;

  case FractionalBeta:

    logFile << "\nEquilibrium Calculation for Beta = " << beta << std::endl;

    // Compute initial guess for equilibrium constants
    dTGetPhase = 1.;

    // Initial guesses for y and x
    double Tdew, Tbub;
    stabilityAnalysis(0, T0 - 10., Tbub, dTGetPhase, P, MaxIterStability, z, y, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    stabilityAnalysis(1, T0 + 10., Tdew, -dTGetPhase, P, MaxIterStability, z, x, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

    // Flash at constant beta
    flashMichelsen(lnK, T, P, x, y, z, beta, parameters, idx, ncomp, optsFlash,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    break;

  default:
    logFile << "Please enter a valid type of equilibrium calculation\nDew, Bubble or FracFractionalBeta";
    return;
  }

  if (opts.Verbose)
    std::cout << "iter\tT\tIdxSpeciVar\tInterpScheme\tDetQ\tB\tC" << std::endl;

  // Initial guess for vector of independent variable
  auto nvar = ncomp + 2; // number of independent variables
  static Vec<double> X(nvar), Xplus(nvar), Xminus(nvar), lnK_aux(ncomp), maxAbsdXdS(nvar),
      dXdS(nvar), dXdSminus(nvar);
  X.resize(nvar);
  Xplus.resize(nvar);
  Xminus.resize(nvar);
  lnK_aux.resize(ncomp);
  maxAbsdXdS.resize(nvar);
  dXdS.resize(nvar);
  dXdSminus.resize(nvar);
  static Vec<int> indx;
  indx.resize(ncomp);
  for (i = 0; i < ncomp; i++)
    X[i] = lnK[i];
  X[ncomp] = std::log(T);
  X[ncomp + 1] = std::log(P);

  // Initial specification
  double SS, SSplus, SSminus, aux, mix_err, maxlnK; // SS is S in michelsen algorithm, letter S is already being used
  SS = X[idx];
  static String InterpolScheme;

  // Initial step
  auto dS = maxdS;

  auto count = 0;
  auto CriticalPointReached = false;
  auto MaxEquilIter = 10000;
  static bool convergeDensity, SpecifiedVariableUpdated;
  SpecifiedVariableUpdated = false;
  static double deterQ, C, B; // 2º (B) and 3º (C) terms of helmholtz free energy expansion in taylor series
  auto ChangeSaturationState = false;
  while ((!CriticalPointReached) && (count < MaxEquilIter))
  {

    // Display message
    logFile << "Iteration: " << count << std::endl;
    if (opts.Verbose)
    {
      logFile << "Index of specified variable before Newton's method: " << idx << std::endl;
      logFile << "Temperature before Newton's method: " << std::exp(X[ncomp]) << " K" << std::endl;
      logFile << "Pressure before Newton's method: " << std::exp(X[ncomp + 1]) << " Pa" << std::endl;
    }

    // Updating X by Newton's Method
    ResolveNewtonMichelsenAlgorithm(X, dXdS, k, mix_err, SS, parameters, nvar, optsFlash, ncomp,
                                    beta, z, idx, count, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);

    // Updating T,P,lnK,x,y
    T = std::exp(X[ncomp]);
    P = std::exp(X[ncomp + 1]);
    if ((!ChangeSaturationState) && (opts.CalculateCritPoint) && (EquiType == Dew) && (T < Tc) && (P > Pc))
    {
      EquiType = Bubble;
      ChangeSaturationState = true;
    }
    if ((!ChangeSaturationState) && (opts.CalculateCritPoint) && (EquiType == Bubble) && (T > Tc) && (P < Pc))
    {
      EquiType = Dew;
      ChangeSaturationState = true;
    }
    for (i = 0; i < ncomp; i++)
    {
      aux = std::exp(X[i]);
      lnK[i] = X[i];
      auto aux2 = z[i] / (1. - beta + beta * aux);
      x[i] = aux2;
      y[i] = aux * aux2;
    }

    if (opts.Verbose)
    {
      verifySaturationPoint(deterQ, B, C, z, T, P, parameters, ncomp, EquiType, indx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      std::cout << count << "\t" << T << "\t" << idx << "\t" << InterpolScheme << "\t" << deterQ << "\t" << B << "\t" << C << "\t" << std::endl;
    }

    if (count == 0)
    {
      file << "\n";
      if (EquiType == Bubble)
        file << "Bubble line Curve" << std::endl;
      if (EquiType == Dew)
        file << "Dew line Curve" << std::endl;
      if (EquiType == FractionalBeta)
        file << "Fractional beta Curve" << std::endl;
      file << "T(K)\t\t\t\t\tP(Pa)\t\t\t\t\tdens.Liq(mol/m³)\t\tdens.Vap(mol/m³)\t\tisoCompreLiq(Pa-1)\t\tisoCompreVap(Pa-1)\t\t";
      for (i = 0; i < ncomp; i++)
        file << "x[" << i << "]" << "\t\t\t\t\t";
      for (i = 0; i < ncomp; i++)
        file << "y[" << i << "]" << "\t\t\t\t\t";
      file << "\n";
      pcsaft_T_P(propsTP, T, P, x, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      if (propsTP.rho.empty())
        return;
      auto densL = propsTP.rho[propsTP.rho.size() - 1];
      pcsaft_T_rho(propsTrho,T,densL,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      auto kappaT_Liq = propsTrho.kappaT;
      pcsaft_T_P(propsTP, T, P, y, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      if (propsTP.rho.empty())
        return;
      auto densV = propsTP.rho[0];
      pcsaft_T_rho(propsTrho,T,densV,y,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      auto kappaT_Vap = propsTrho.kappaT;
      file << T << "\t" << P << "\t" << densL << "\t" << densV << "\t" << kappaT_Liq << "\t" << kappaT_Vap;
      for (i = 0; i < ncomp; i++)
        file << "\t" << x[i];
      for (i = 0; i < ncomp; i++)
        file << "\t" << y[i];
      file << "\n";
    }
    else
    {
      if (ChangeSaturationState)
      {
        auto molfracAux = x;
        x = y;
        y = molfracAux;
      }
      pcsaft_T_P(propsTP, T, P, x, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      if (propsTP.rho.empty())
        return;
      auto densL = propsTP.rho[propsTP.rho.size() - 1];
      pcsaft_T_rho(propsTrho,T,densL,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      auto kappaT_Liq = propsTrho.kappaT;      
      pcsaft_T_P(propsTP, T, P, y, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      if (propsTP.rho.empty())
        return;
      auto densV = propsTP.rho[0];
      pcsaft_T_rho(propsTrho,T,densV,y,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      auto kappaT_Vap = propsTrho.kappaT;      
      file << T << "\t" << P << "\t" << densL << "\t" << densV << "\t" << kappaT_Liq << "\t" << kappaT_Vap;
      for (i = 0; i < ncomp; i++)
        file << "\t" << x[i];
      for (i = 0; i < ncomp; i++)
        file << "\t" << y[i];
      file << "\n";
    }

    // Check if the critical point has been reached
    // Getting lnK values to compute its norm
    // for (i = 0; i < ncomp; i++) lnK_aux[i] = X[i];
    // maxlnK = norm(lnK_aux,0);
    // CriticalPointReached = (maxlnK < crittol); // dew and bubble as separated curves
    CriticalPointReached = (T < 273.15); // complete curve starting from dew
    // CriticalPointReached = (P < 101325.); // complete curve starting from bubble
    if (T < 380.) maxdS = 0.01;

    // Update selection variable based on sensitivities
    SpecifiedVariableUpdated = false;
    if ((count > 0) && (opts.ChangeSpecfVarBasedOnSensi))
    {
      for (i = 0; i < nvar; i++)
        maxAbsdXdS[i] = dXdS[i];
      idxNew = idxMaxAbsVec(maxAbsdXdS);
      if (std::abs(dXdS[idxNew]) > 1.1 * std::abs(dXdS[idx]))
      {
        // fac = dXdS[idxNew] < 0. ? -1. : 1. ;
        SpecifiedVariableUpdated = true;
        idx = idxNew;
        dS *= 0.5;
        SSplus = Xplus[idx];
      }
    }

    // Update the step
    if (k > targetIter)
      dS *= 0.5;
    else if (k < targetIter)
      dS *= 2.;

    // Apply upper, lower bound to step size
    if (dS > maxdS)
      dS = maxdS;
    else if (dS < mindS)
      dS = mindS;

    // Update Specified variable
    fac = 1.; // dS is positive at the first calculation
    if ((count > 0) && (X[idx] < Xminus[idx])) fac = -1.;
    // if ((count > 0) && (X[idx] < Xminus[idx]) && (idx > (ncomp - 1))) fac = -1.;
    // if (maxX <= 1.) dS = std::abs(dS/X[idx]) < maxX ? dS : std::abs(maxX * X[idx]);
    SSplus = X[idx] + fac * dS; // specified variable increases or decreases

    if ((count > 0) && !SpecifiedVariableUpdated && UseCubicInterpolation)
    {
      // only uses cubic interpolation when specified variable does change
      // PolynomialInitialEstimate(InterpolScheme,Xminus,X,Xplus,SSminus,SS,SSplus,dXdS,
      //  dXdSminus,opts);
      PolynomialInitialEstimate2(InterpolScheme, Xminus, X, Xplus, SSminus, SS, SSplus, dXdS,
                                 dXdSminus);
    }
    else
    {
      // New initial estimate
      InterpolScheme = "Linear";
      LinearInitialStimate(Xplus, X, dS, dXdS, nvar);
    }

    // Display message
    if (opts.Verbose)
    {
      logFile << "Limit of stability: det(Q) = " << deterQ << std::endl;
      logFile << "2nd term of Helmholtz free energy expansion : B = " << B << std::endl;
      logFile << "3rd term of Helmholtz free energy expansion : C = " << C << std::endl;
      if (X[ncomp + 1] < Xminus[ncomp + 1])
        logFile << "Pressure started decreasing" << std::endl;
      // logFile << "Factor indicating advance in the specified variable: " << fac << std::endl;
      logFile << "Interpolation Scheme: " << InterpolScheme << std::endl;
      logFile << "Mixed error in Newton's method (should be < 1): " << mix_err << std::endl;
      logFile << "Nº of Newton iterations: " << k << std::endl;
      logFile << "Delta of specified variable for the next iteration: " << dS << std::endl;
      logFile << "Next Iteration variable updated index: " << idx << std::endl;
      for (i = 0; i < ncomp; i++)
        logFile << "lnK[" << i << "]\t\t";
      logFile << "lnT(K)\t\t" << "lnP(Pa)\t\t";
      logFile << std::endl;
      for (i = 0; i < ncomp; i++)
        logFile << X[i] << "\t";
      logFile << X[ncomp] << "\t" << X[ncomp + 1];
      logFile << std::endl;
      logFile << "Sensitivity vector: " << std::endl;
      for (i = 0; i < nvar; i++)
        logFile << "dXdS[" << i << "] = " << dXdS[i] << std::endl;
      // for (i = 0; i < nvar; i++) logFile << "dXds[" << i << "]\t\t\t";
      // logFile << std::endl;
      // for (i = 0; i < nvar; i++) logFile << dXdS[i] << "\t\t";
      logFile << "\n"
              << std::endl;
    }

    // Update variables
    for (i = 0; i < nvar; i++)
    {
      Xminus[i] = X[i];
      X[i] = Xplus[i];
      dXdSminus[i] = dXdS[i];
    }

    SSminus = SS;
    SS = SSplus;

    count++;
  }

  if (count == MaxEquilIter)
    logFile << "Max number of line points (" << MaxEquilIter
            << ") has been reached but critical point was not found";

  logFile.close();
}

auto verifySaturationPoint(double &deterQ, double &B, double &C, Vec<double> &z, double T,
  double P, param &parameters, int ncomp, EquilibriumType EquiType, Vec<int> &indx, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  // Calculates deterQ.
  // If deterQ = 0 : limit of stability
  // If deterQ != 0 : limit of stability
  // C = 0 : triple point

  // Getting lnFugCoef and their derivatives
  static result_T_P propsTP;
  pcsaft_T_P(propsTP, T, P, z, parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  static double rho, C_factor;
  if (EquiType = Bubble)
    rho = propsTP.rho[0];
  if (EquiType = Dew)
    rho = propsTP.rho[propsTP.rho.size() - 1];
  static Vec<double> matrixQ, deltaN;
  matrixQ.resize(ncomp * ncomp);
  deltaN.resize(ncomp);
  static bool convergeTemp;
  static int nIter;
  detQ(deterQ, matrixQ, T, rho, parameters, z, ncomp, indx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  updateDeltaN(matrixQ, deltaN, ncomp, indx);
  HeidemanKhalil_C(C_factor, C, deltaN, T, rho, parameters, z, ncomp, indx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  HeidemanKhalil_B(B, deltaN, T, rho, parameters, z, ncomp, indx,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
}

auto PolynomialInitialEstimate2(String &InterpolScheme, Vec<double> &X0, Vec<double> &X1,
  Vec<double> &X2, double SS0, double SS1, double SS2, Vec<double> &dXdS1,
  Vec<double> &dXdS0) -> void
{
  auto nvar = X0.size();
  InterpolScheme = "Polynomial (Cubic)";
  auto deltaS2S0 = SS2 - SS0;
  auto deltaS1S0 = SS1 - SS0;
  for (auto i = 0; i < nvar; i++)
  {
    X2[i] = X0[i] + dXdS0[i] * deltaS2S0 + (3. * (X1[i] - X0[i]) - deltaS1S0 * (dXdS1[i] + 2. * dXdS0[i])) * deltaS2S0 * deltaS2S0 / deltaS1S0 / deltaS1S0 + (deltaS1S0 * (dXdS1[i] + dXdS0[i]) - 2. * (X1[i] - X0[i])) * deltaS2S0 * deltaS2S0 * deltaS2S0 / deltaS1S0 / deltaS1S0 / deltaS1S0;
  }
}

auto PolynomialInitialEstimate(String &InterpolScheme, Vec<double> &X0, Vec<double> &X1,
  Vec<double> &X2, double SS0, double SS1, double SS2, Vec<double> &dXdS1,
  Vec<double> &dXdS0, IsocurveOpts &opts) -> void
{
  // Maximum condition number of system matrix in polynomial regression
  auto maxcond = opts.MaxCondInterpol;

  auto order = 4;
  double aux;
  auto nvar = X0.size();

  // Mji = M[i+j*4]
  static Vec<double> M(order * order), M_destroy(order * order),
      Minv(order * order), column(order);
  static Vec<int> idx(order);
  //  M = [1, SS1 , SS1^2 , SS1^3;
  //       0, 1   , 2*SS1 , 3*SS1^2;
  //       1, SS0 , SS0^2 , SS0^3;
  //       0, 1   , 2*SS0 , 3*SS0^2];

  M_destroy[0] = M[0] = 1.;            // M00 = M[0+0*4]
  M_destroy[1] = M[1] = SS1;           // M01 = M[1+0*4]
  M_destroy[2] = M[2] = M[1] * SS1;    // M02 = M[2+0*4]
  M_destroy[3] = M[3] = M[2] * SS1;    // M03 = M[3+0*4]
  M_destroy[4] = M[4] = 0.;            // M10 = M[0+1*4]
  M_destroy[5] = M[5] = 1.;            // M11 = M[1+1*4]
  M_destroy[6] = M[6] = 2. * SS1;      // M12 = M[2+1*4]
  M_destroy[7] = M[7] = 3. * M[2];     // M13 = M[3+1*4]
  M_destroy[8] = M[8] = 1.;            // M20 = M[0+2*4]
  M_destroy[9] = M[9] = SS0;           // M21 = M[1+2*4]
  M_destroy[10] = M[10] = M[9] * SS0;  // M22 = M[2+2*4]
  M_destroy[11] = M[11] = M[10] * SS0; // M23 = M[3+2*4]
  M_destroy[12] = M[12] = 0.;          // M30 = M[0+3*4]
  M_destroy[13] = M[13] = 1.;          // M31 = M[1+3*4]
  M_destroy[14] = M[14] = 2. * SS0;    // M32 = M[2+3*4]
  M_destroy[15] = M[15] = 3. * M[10];  // M33 = M[3+3*4]

  // Calculate the inverse of M
  ludcmp(M_destroy, order, idx, aux);
  for (auto j = 0; j < order; j++)
  {
    for (auto i = 0; i < order; i++)
      column[i] = 0.;
    column[j] = 1.;
    lubksb(M_destroy, order, idx, column);
    for (auto i = 0; i < order; i++)
      Minv[j + order * i] = column[i];
  }

  // auto condNumber = norm(M,2)*norm(Minv,2);
  auto condNumber = normInfMatrix(M, order, order) * normInfMatrix(Minv, order, order);
  // std::cout << "nNorma M = " << normInfMatrix(M,order,order) << std::endl;
  // std::cout << "nNorma Minv = " << normInfMatrix(Minv,order,order) << std::endl;
  // std::cout << "nNº cond. = " << normInfMatrix(M,order,order) *
  //   normInfMatrix(Minv,order,order) << std::endl;

  static Vec<double> a(nvar * order), b(nvar * order);
  a.resize(nvar * order);
  b.resize(nvar * order);

  if (condNumber < maxcond)
  {

    InterpolScheme = "Polynomial (Cubic)";

    for (auto i = 0; i < nvar; i++)
    {
      // Right - hand side
      // bji = b[j+i*order] , row j column i
      b[i + 0 * order] = X1[i];
      b[i + 1 * order] = dXdS1[i];
      b[i + 2 * order] = X0[i];
      b[i + 3 * order] = dXdS0[i];
    }

    // Polynomial coefficients
    // a = Minv * b
    matMul(a, Minv, b, order, order, order, nvar, false);

    // Extrapolate new initial estimate
    // X2 = pSS2 * a
    static Vec<double> pSS2(order);
    pSS2[0] = 1.;
    for (auto j = 1; j < order; j++)
      pSS2[j] = pSS2[j - 1] * SS2;
    matMul(X2, pSS2, a, 1, order, order, nvar, false);
  }
  else
  {
    // Step
    auto dSS2 = SS2 - SS1;

    // New initial estimate
    InterpolScheme = "Linear";
    LinearInitialStimate(X2, X1, dSS2, dXdS1, nvar);
  }
}

auto LinearInitialStimate(Vec<double> &X, Vec<double> &X0, double dS, Vec<double> &dXdS, int n)
    -> void
{
  for (auto i = 0; i < n; i++)
    X[i] = X0[i] + dXdS[i] * dS;
}

auto IsocurveEquations(Vec<double> &FF, Vec<double> &dFdX, Vec<double> &dFdS, Vec<double> &X,
  double beta, Vec<double> &z, double SS, int idx, param &parameters,
  bool calc_dFdX, int ncomp, bool &convergeDensity, 
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String> &components) -> void
{
  int i, j, k, l;

  static Vec<double> K(ncomp), x(ncomp), y(ncomp);
  K.resize(ncomp);
  x.resize(ncomp);
  y.resize(ncomp);
  for (i = 0; i < ncomp; i++)
    K[i] = std::exp(X[i]);
  auto T = std::exp(X[ncomp]);
  auto P = std::exp(X[ncomp + 1]);

  // Mole fractions
  //auto sumx = 0., sumy = 0.;
  for (i = 0; i < ncomp; i++)
  {
    x[i] = z[i] / (1. - beta + beta * K[i]);
    y[i] = K[i] * x[i];
    //sumx += x[i];
    //sumy += y[i]; 
  }
  /*for (i = 0; i < ncomp; i++)
  {
    x[i] /= sumx;
    y[i] /= sumy; 
  }*/


  // Getting lnFugCoef and their derivatives
  static Vec<double> lnFug_Vap(ncomp), dlnFugdT_Vap(ncomp), dlnFugdP_Vap(ncomp),
      dlnFugdx_Vap(ncomp * ncomp), lnFug_Liq(ncomp), dlnFugdT_Liq(ncomp), dlnFugdP_Liq(ncomp),
      dlnFugdx_Liq(ncomp * ncomp);
  lnFug_Vap.resize(ncomp);
  dlnFugdT_Vap.resize(ncomp);
  dlnFugdP_Vap.resize(ncomp);
  dlnFugdx_Vap.resize(ncomp * ncomp);
  lnFug_Liq.resize(ncomp);
  dlnFugdT_Liq.resize(ncomp);
  dlnFugdP_Liq.resize(ncomp);
  dlnFugdx_Liq.resize(ncomp * ncomp);

  // Derivatives of lnFug for liquid phase
  getlnFugAndDerivfromTP(0, lnFug_Liq, dlnFugdP_Liq, dlnFugdT_Liq, dlnFugdx_Liq, T, P, x, parameters, true, true, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  if (!convergeDensity)
    return;

  // Derivatives of lnFug for vapor phase
  getlnFugAndDerivfromTP(1, lnFug_Vap, dlnFugdP_Vap, dlnFugdT_Vap, dlnFugdx_Vap, T, P, y, parameters, true, true, convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  if (!convergeDensity)
    return;

  // Evaluate isocurve equations
  std::fill(FF.begin(), FF.end(), 0.);
  //auto sum = 0., sumx = 0., sumy = 0.;
  auto sum = 0.;
  for (i = 0; i < ncomp; i++)
  {
    FF[i] = X[i] + lnFug_Vap[i] - lnFug_Liq[i];
    sum += y[i] - x[i];
    //sumx += x[i];
    //sumy += y[i];
  }
  FF[ncomp] = sum; // derivatives of this equation wrt T and P are 0
  FF[ncomp + 1] = X[idx] - SS;

  if (calc_dFdX)
  {
    static Vec<double> dxdK(ncomp), dydK(ncomp);
    dxdK.resize(ncomp);
    dydK.resize(ncomp);
    std::fill(dFdX.begin(), dFdX.end(), 0.);

    // Derivatives of mole fractions wrt lnK values
    for (i = 0; i < ncomp; i++)
    {
      dxdK[i] = -beta * x[i] * x[i] / z[i];
      dydK[i] = x[i] + K[i] * dxdK[i];
    }

    // Evaluate Jacobian
    k = -1;
    for (i = 0; i < ncomp; i++) // i refers to an equation in F
    {
      for (j = 0; j < ncomp; j++) // j refers to component
      {
        auto deltaij = 0.;
        if (i == j)
          deltaij = 1.;

        // Jacobian wrt lnK
        dFdX[++k] = deltaij + K[j] * (dlnFugdx_Vap[j + i * ncomp] * dydK[j] -
                                      dlnFugdx_Liq[j + i * ncomp] * dxdK[j]);
      }

      // Jacobian wrt T
      dFdX[++k] = T * (dlnFugdT_Vap[i] - dlnFugdT_Liq[i]);

      // Jacobian wrt P
      dFdX[++k] = P * (dlnFugdP_Vap[i] - dlnFugdP_Liq[i]);
    }

    // Jacobian wrt lnK
    for (i = 0; i < ncomp; i++)
      dFdX[++k] = K[i] * (dydK[i] - dxdK[i]);

    // Jacobian wrt specified variable (lnK , lnT or lnP)
    dFdX[k += 3 + idx] = 1.;

    std::fill(dFdS.begin(), dFdS.end(), 0.);
    dFdS[ncomp + 1] = -1.;
  }
}
