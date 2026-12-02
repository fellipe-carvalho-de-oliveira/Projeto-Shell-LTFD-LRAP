#include "../../../../../PCSAFT/PCSAFT.hpp"
#include "../../../../../databases/pcsaft/reading.hpp"
#include "../../../../../Utilities/equilibrium/equilibrium.hpp"
#include "../../../../../Utilities/equilibrium/reaction.hpp"

/* Falta  implementar:
 - resolver sistema de equações lineares para equilíbrio químico e de fases dos artigos duan2008 
 Ascani2022
*/

namespace
{
struct ThermoDebugLogData
{
  std::ostream* os{nullptr};
  int case_number{-1};
};

auto log_pcsaft_fallback(const char* phase, const char* context, double temperature,
                         double pressure, const Vec<double>* composition,
                         void* user_data) -> void
{
  auto* data = static_cast<ThermoDebugLogData*>(user_data);
  if (data == nullptr || data->os == nullptr) return;

  auto& os = *data->os;
  os << "[PCSAFT_DEBUG] case=" << data->case_number
     << ", phase=" << phase
     << ", context=" << context
     << ", T=" << std::scientific << temperature
     << ", P=" << pressure;
  if (composition != nullptr)
  {
    os << ", z=[";
    for (std::size_t i = 0; i < composition->size(); ++i)
    {
      if (i > 0) os << ", ";
      os << (*composition)[i];
    }
    os << "]";
  }
  os << '\n';
}
}

namespace local_open_co2
{
struct PositiveFiniteDifferencePoint
{
  double plus_value{0.0};
  double minus_value{0.0};
  double denominator{0.0};
};

inline auto make_positive_centered_difference_point(double value,
                                                    double floor_value = 1e-20) noexcept
  -> PositiveFiniteDifferencePoint
{
  const double safe_value = std::max(value, floor_value);
  const double reference = std::max(std::abs(safe_value), floor_value * 100.0);
  const double target_step = reference * 1e-4;

  PositiveFiniteDifferencePoint point;
  point.plus_value = safe_value + target_step;
  point.minus_value = std::max(safe_value - target_step, floor_value);
  point.denominator = point.plus_value - point.minus_value;

  if (!(point.denominator > 0.0) || !std::isfinite(point.denominator))
  {
    point.plus_value = safe_value + 1e-10;
    point.minus_value = floor_value;
    point.denominator = point.plus_value - point.minus_value;
  }

  return point;
}

auto calculate_fugCoeff_from_moles(
  int flagPhase,
  bool calculate_derivatives,
  const Vec<double>& n,
  double T,
  double P,
  Vec<double>& lnFugCoeff,
  Vec<double>& DlnFugCoeffDT,
  Vec<double>& DlnFugCoeffDP,
  Vec<double>& DlnFugCoeffDx,
  Vec<double>& DlnFugCoeffDn,
  param& parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>>& SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String>& components) -> void
{
  const auto ncomp = n.size();
  Vec<double> x(ncomp, 0.0);
  if (lnFugCoeff.size() != ncomp) lnFugCoeff.resize(ncomp, 0.0);
  if (DlnFugCoeffDT.size() != ncomp) DlnFugCoeffDT.resize(ncomp, 0.0);
  if (DlnFugCoeffDP.size() != ncomp) DlnFugCoeffDP.resize(ncomp, 0.0);
  if (DlnFugCoeffDx.size() != ncomp * ncomp) DlnFugCoeffDx.resize(ncomp * ncomp, 0.0);
  if (DlnFugCoeffDn.size() != ncomp * ncomp) DlnFugCoeffDn.resize(ncomp * ncomp, 0.0);

  double n_total = 0.0;
  for (const auto& ni : n) n_total += ni;
  if (n_total <= 0.0)
    throw std::runtime_error("Total de moles deve ser positivo em local_open_co2::calculate_fugCoeff_from_moles.");

  const double inv_n_total = 1.0 / n_total;
  for (std::size_t i = 0; i < ncomp; ++i) x[i] = n[i] * inv_n_total;

  bool convergeDensity = true;
  getlnFugAndDerivfromTP(flagPhase, lnFugCoeff, DlnFugCoeffDP, DlnFugCoeffDT, DlnFugCoeffDx,
    T, P, x, parameters, true, calculate_derivatives, convergeDensity,
    sigma_function_of_T, SigmaComponents, kij_function_of_T, components);

  if (!convergeDensity)
    throw std::runtime_error("Density did not converge in local_open_co2::calculate_fugCoeff_from_moles.");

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
    throw std::runtime_error("Non-finite fugacity data in local_open_co2::calculate_fugCoeff_from_moles.");
  }

  if (!calculate_derivatives) return;

  std::fill(DlnFugCoeffDn.begin(), DlnFugCoeffDn.end(), 0.0);
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    for (std::size_t j = 0; j < ncomp; ++j)
    {
      double derivative = 0.0;
      for (std::size_t k = 0; k < ncomp; ++k)
      {
        const double dxdnj = ((k == j ? 1.0 : 0.0) - x[k]) * inv_n_total;
        derivative += DlnFugCoeffDx[k + i * ncomp] * dxdnj;
      }
      DlnFugCoeffDn[j + i * ncomp] = derivative;
    }
  }
}

auto compute_liquid_activities(
  Vec<double>& activities,
  Vec<double>& DactivitiesDn,
  const Vec<String>& components_Liq,
  const Vec<double>& n_liq,
  bool calculate_derivatives,
  double lnphi_pure_water,
  const Vec<double>& infinite_dilution_ln_fugacity,
  int co2_index,
  int water_index,
  double T,
  double P,
  param& parameters_Liq,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>>& SigmaComponents_Liq,
  kij_as_func_of_T kij_function_of_T) -> void
{
  const auto ncomp_liq = n_liq.size();
  if (activities.size() != ncomp_liq) activities.resize(ncomp_liq, 1.0);
  if (DactivitiesDn.size() != ncomp_liq * ncomp_liq)
    DactivitiesDn.assign(ncomp_liq * ncomp_liq, 0.0);

  Vec<double> x(ncomp_liq, 0.0);
  Vec<double> ln_fug_coeff(ncomp_liq, 0.0);
  Vec<double> dummy_dt(ncomp_liq, 0.0), dummy_dp(ncomp_liq, 0.0);
  Vec<double> dummy_dx(ncomp_liq * ncomp_liq, 0.0);
  Vec<double> DlnFugCoeffDn(ncomp_liq * ncomp_liq, 0.0);

  local_open_co2::calculate_fugCoeff_from_moles(0, calculate_derivatives, n_liq, T, P,
    ln_fug_coeff, dummy_dt, dummy_dp, dummy_dx, DlnFugCoeffDn,
    parameters_Liq, sigma_function_of_T, SigmaComponents_Liq, kij_function_of_T, components_Liq);

  double n_total = 0.0;
  for (const auto& ni : n_liq) n_total += ni;
  if (n_total <= 0.0)
    throw std::runtime_error("Total de moles na fase líquida não pode ser nulo ou negativo.");

  for (std::size_t i = 0; i < ncomp_liq; ++i) x[i] = n_liq[i] / n_total;
  const double inv_n_total = 1.0 / n_total;
  constexpr double water_molar_mass = 0.01801528;
  const double water_mass_kg = n_liq[water_index] * water_molar_mass;
  if (water_mass_kg <= 0.0)
    throw std::runtime_error("Massa de água não positiva ao calcular atividades na fase líquida.");

  const double safe_x_water = std::max(x[water_index], 1e-30);
  const double inv_safe_x_water = 1.0 / safe_x_water;
  const double inv_water_mass_kg = 1.0 / water_mass_kg;
  const double inv_n_water = 1.0 / n_liq[water_index];

  for (std::size_t i = 0; i < ncomp_liq; ++i)
  {
    const bool is_water = i == static_cast<std::size_t>(water_index);
    if (is_water)
    {
      const double ln_gamma = ln_fug_coeff[i] - lnphi_pure_water;
      activities[i] = std::exp(ln_gamma) * x[i];
    }
    else
    {
      const double ln_gamma = (ln_fug_coeff[i] - infinite_dilution_ln_fugacity[i]) + std::log(safe_x_water);
      const double molality = n_liq[i] * inv_water_mass_kg;
      activities[i] = std::exp(ln_gamma) * molality;
    }

    for (std::size_t j = 0; j < ncomp_liq; ++j)
    {
      if (!calculate_derivatives)
      {
        DactivitiesDn[j + i * ncomp_liq] = 0.0;
        continue;
      }

      double dln_gamma_dn = DlnFugCoeffDn[j + i * ncomp_liq];
      if (!std::isfinite(dln_gamma_dn)) dln_gamma_dn = 0.0;

      if (is_water)
      {
        const double dxi_dnj = ((j == i ? 1.0 : 0.0) - x[i]) * inv_n_total;
        const double dln_xi_dn = x[i] > 0.0 ? dxi_dnj / x[i] : 0.0;
        const double derivative = activities[i] * (dln_gamma_dn + dln_xi_dn);
        DactivitiesDn[j + i * ncomp_liq] = std::isfinite(derivative) ? derivative : 0.0;
      }
      else
      {
        const double dx_water_dnj = ((j == static_cast<std::size_t>(water_index) ? 1.0 : 0.0) - x[water_index]) * inv_n_total;
        dln_gamma_dn += dx_water_dnj * inv_safe_x_water;
        const double dmolality_dnj = (j == i ? inv_water_mass_kg : 0.0)
          - (j == static_cast<std::size_t>(water_index) ? (n_liq[i] * inv_water_mass_kg * inv_n_water) : 0.0);
        const double molality = n_liq[i] * inv_water_mass_kg;
        const double dln_molality_dn = molality > 0.0 ? dmolality_dnj / molality : 0.0;
        const double derivative = activities[i] * (dln_gamma_dn + dln_molality_dn);
        DactivitiesDn[j + i * ncomp_liq] = std::isfinite(derivative) ? derivative : 0.0;
      }
    }
  }
}

auto calculate_pH(double& pH, double T, double P, const DVec& n, int HplusIdx, int WaterIdx,
  const DVec& infinite_dilution_ln_fugacities,
  param& parameters,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>>& SigmaComponents,
  kij_as_func_of_T kij_function_of_T,
  const Vec<String>& components) -> void
{
  Vec<double> lnFugCoeff, DlnFugCoeffDT, DlnFugCoeffDP, DlnFugCoeffDx, DlnFugCoeffDn;
  local_open_co2::calculate_fugCoeff_from_moles(0, false, n, T, P, lnFugCoeff, DlnFugCoeffDT, DlnFugCoeffDP,
    DlnFugCoeffDx, DlnFugCoeffDn, parameters, sigma_function_of_T, SigmaComponents, kij_function_of_T, components);

  double n_total = 0.0;
  for (double ni : n) n_total += ni;
  if (n_total <= 0.0)
    throw std::runtime_error("Total de moles deve ser positivo em local_open_co2::calculate_pH.");

  const double x_water = n[WaterIdx] / n_total;
  const double mass_solvent_kg = n[WaterIdx] * 0.01801528;
  if (mass_solvent_kg <= 0.0)
    throw std::runtime_error("Massa de agua deve ser positiva em local_open_co2::calculate_pH.");

  const double molality_hplus = n[HplusIdx] / mass_solvent_kg;
  const double gamma_x_hplus = std::exp(lnFugCoeff[HplusIdx] - infinite_dilution_ln_fugacities[HplusIdx]);
  const double gamma_m_hplus = gamma_x_hplus * x_water;
  const double HplusActivity = molality_hplus * gamma_m_hplus;
  if (!(HplusActivity > 0.0) || !std::isfinite(HplusActivity))
    throw std::runtime_error("Atividade de H+ invalida em local_open_co2::calculate_pH.");

  pH = -std::log10(HplusActivity);
}

auto compute_pure_co2_vapor_lnphi(
  const Vec<String>& species_names_Vap,
  const param& parameters_Vap,
  double T,
  double P,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>>& SigmaComponents_Vap,
  kij_as_func_of_T kij_function_of_T) -> double
{
  static const Vec<Pair<String, int>> empty_sigma_components{};
  const int co2_index = find_component_index(species_names_Vap, "CO2");
  if (co2_index < 0) return std::numeric_limits<double>::quiet_NaN();

  param co2_parameters;
  co2_parameters.set_elements_size_assoc(1);
  copy_component_parameters(parameters_Vap, co2_index, co2_parameters, 0);
  const int source_ncomp = static_cast<int>(parameters_Vap.m.size());
  const int destination_ncomp = static_cast<int>(co2_parameters.m.size());
  const auto kij_value = read_kij_value(parameters_Vap, co2_index, co2_index, source_ncomp);
  write_kij_value(co2_parameters, 0, 0, destination_ncomp, kij_value);

  Vec<double> x{1.0};
  Vec<double> lnFug(1, 0.0), dlnFugDP(1, 0.0), dlnFugDT(1, 0.0), dlnFugDx(1, 0.0);
  Vec<String> components(1, species_names_Vap[co2_index]);
  Vec<Pair<String, int>> sigma_components(1);
  const bool use_sigma_components = sigma_function_of_T && has_temperature_dependent_sigma(SigmaComponents_Vap, components[0]);
  if (use_sigma_components) sigma_components[0] = {components[0], 0};
  const auto* sigma_reference = use_sigma_components ? &sigma_components : &empty_sigma_components;

  bool converge_density = true;
  getlnFugAndDerivfromTP(1, lnFug, dlnFugDP, dlnFugDT, dlnFugDx, T, P, x,
    co2_parameters, true, false, converge_density, sigma_function_of_T,
    *sigma_reference, kij_function_of_T, components);
  if (!converge_density) return std::numeric_limits<double>::quiet_NaN();
  return lnFug[0];
}

auto canonical_solver_species_name(const String& name) -> String
{
  const auto pos = name.find('(');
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

auto charge_of_species_in_solver_order(const Vec<String>& species_names, const Vec<double>& n_liq) -> double
{
  const int idx_hplus = find_species_index_in_solver_order(species_names, "H+");
  const int idx_oh = find_species_index_in_solver_order(species_names, "OH-");
  const int idx_hco3 = find_species_index_in_solver_order(species_names, "HCO3-");
  const int idx_co3 = find_species_index_in_solver_order(species_names, "CO3-2");
  const int idx_na = find_species_index_in_solver_order(species_names, "Na+");
  if (idx_hplus < 0 || idx_oh < 0)
    throw std::runtime_error("Nao foi possivel mapear H+ e OH- para a eletroneutralidade.");

  double charge = n_liq[idx_hplus] - n_liq[idx_oh];
  if (idx_hco3 >= 0) charge -= n_liq[idx_hco3];
  if (idx_co3 >= 0) charge -= 2.0 * n_liq[idx_co3];
  if (idx_na >= 0) charge += n_liq[idx_na];
  return charge;
}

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

struct PhaseChemicalEquilibriumIndices
{
  int vapor_water_index{-1};
  int vapor_co2_index{-1};
  int electroneutrality_index{-1};
};

inline auto validate_problem(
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
    throw std::invalid_argument("Dimensões incoerentes das variáveis independentes para o solver H2O/CO2 aberto.");
  if (water_index < 0 || static_cast<std::size_t>(water_index) >= n_liq_vars)
    throw std::invalid_argument("Indice de H2O na fase liquida invalido.");
  if (co2_index < 0 || static_cast<std::size_t>(co2_index) >= n_liq_vars)
    throw std::invalid_argument("Indice de CO2 na fase liquida invalido.");

  PhaseChemicalEquilibriumIndices indices;
  indices.vapor_water_index = find_species_index_in_solver_order(components_Vap, "H2O");
  indices.vapor_co2_index = find_species_index_in_solver_order(components_Vap, "CO2");
  if (indices.vapor_water_index < 0 || indices.vapor_co2_index < 0)
    throw std::invalid_argument("Nao foi possivel localizar H2O/CO2 na fase vapor.");

  for (const auto& row : stoich_matrix)
  {
    if (row.size() != n_liq_vars)
      throw std::invalid_argument("Matriz estequiométrica incompatível com o número de espécies líquidas.");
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

struct OpenCO2ReservoirEvaluator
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
  double lnphi_co2_reservoir;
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

  auto variable_label(std::size_t idx) const -> String
  {
    if (idx < n_liq_vars) return "n_liq(" + components_Liq[idx] + ")";
    if (idx < n_liq_vars + n_vap_vars) return "n_vap(" + components_Vap[idx - n_liq_vars] + ")";
    return "extent(" + std::to_string(idx - n_liq_vars - n_vap_vars + 1) + ")";
  }

  auto equation_label(std::size_t idx) const -> String
  {
    if (idx < n_liq_vars)
    {
      if (static_cast<int>(idx) == indices.electroneutrality_index) return "electroneutrality";
      if (static_cast<int>(idx) == co2_index) return "reservoir_eq(CO2)";
      return "species_balance(" + components_Liq[idx] + ")";
    }
    if (idx == n_liq_vars + 0) return "internal_vapor_zero(" + components_Vap[indices.vapor_water_index] + ")";
    if (idx == n_liq_vars + 1) return "internal_vapor_zero(" + components_Vap[indices.vapor_co2_index] + ")";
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
      [&](std::size_t a, std::size_t b){ return std::abs(values[a]) > std::abs(values[b]); });
    os << prefix;
    const auto count = std::min(top_k, indices_by_value.size());
    for (std::size_t rank = 0; rank < count; ++rank)
    {
      const auto idx = indices_by_value[rank];
      os << (rank == 0 ? " " : "; ") << labeler(idx) << "=" << std::scientific << values[idx];
    }
    os << '\n';
  }

  auto evaluate_state_properties(const Vec<double>& nL, const Vec<double>& nV,
    bool need_derivatives, PhaseChemicalStateProperties& props, bool) -> void
  {
    props.activities.assign(n_liq_vars, 0.0);
    props.DactivitiesDn.assign(n_liq_vars * n_liq_vars, 0.0);
    props.ln_fug_liq.assign(n_liq_vars, 0.0);
    props.ln_fug_vap.assign(n_vap_vars, 0.0);
    props.DlnFugDn_liq.assign(n_liq_vars * n_liq_vars, 0.0);
    props.DlnFugDn_vap.assign(n_vap_vars * n_vap_vars, 0.0);

    local_open_co2::calculate_fugCoeff_from_moles(0, need_derivatives, nL, T, P, props.ln_fug_liq,
      dummy_dt_liq, dummy_dp_liq, dummy_dx_liq, props.DlnFugDn_liq,
      parameters_Liq, sigma_function_of_T, SigmaComponents_Liq, kij_function_of_T, components_Liq);
    local_open_co2::compute_liquid_activities(props.activities, props.DactivitiesDn, components_Liq, nL, need_derivatives,
      lnphi_pure_water, infinite_dilution_ln_fugacity, co2_index, water_index, T, P,
      parameters_Liq, sigma_function_of_T, SigmaComponents_Liq, kij_function_of_T);
    props.liquid_charge = charge_of_species_in_solver_order(components_Liq, nL);
  }

  auto build_residuals(const Vec<double>& current, Vec<double>& res, bool log_if_error) -> void
  {
    Vec<double> nL(n_liq_vars, 0.0), nV(n_vap_vars, 0.0);
    for (std::size_t i = 0; i < n_liq_vars; ++i) nL[i] = current[i];
    for (std::size_t i = 0; i < n_vap_vars; ++i) nV[i] = current[n_liq_vars + i];

    PhaseChemicalStateProperties props;
    evaluate_state_properties(nL, nV, false, props, log_if_error);
    update_phase_mole_fractions(nL, x_liq);
    update_phase_mole_fractions(nV, y_vap);
    const auto safe_log = [](double v){ return std::log(std::max(v, 1e-30)); };

    for (std::size_t sp = 0; sp < n_liq_vars; ++sp)
    {
      if (static_cast<int>(sp) == indices.electroneutrality_index)
      {
        res[sp] = props.liquid_charge;
        continue;
      }
      if (static_cast<int>(sp) == co2_index)
      {
        res[sp] = safe_log(x_liq[co2_index]) + props.ln_fug_liq[co2_index] - lnphi_co2_reservoir;
        continue;
      }
      double produced = total_species[sp];
      for (std::size_t rxn = 0; rxn < n_rxn; ++rxn) produced += stoich_matrix[rxn][sp] * current[n_liq_vars + n_vap_vars + rxn];
      res[sp] = produced - nL[sp];
    }

    res[n_liq_vars + 0] = nV[indices.vapor_water_index];
    res[n_liq_vars + 1] = nV[indices.vapor_co2_index];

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
        const auto point = make_positive_centered_difference_point(current[j]);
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
        throw std::runtime_error("Passo invalido ao construir jacobiano numerico.");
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
        const int idx_hplus = find_species_index_in_solver_order(components_Liq, "H+");
        const int idx_oh = find_species_index_in_solver_order(components_Liq, "OH-");
        const int idx_hco3 = find_species_index_in_solver_order(components_Liq, "HCO3-");
        const int idx_co3 = find_species_index_in_solver_order(components_Liq, "CO3-2");
        const int idx_na = find_species_index_in_solver_order(components_Liq, "Na+");
        if (idx_hplus >= 0) J[sp][idx_hplus] = 1.0;
        if (idx_na >= 0) J[sp][idx_na] = 1.0;
        if (idx_oh >= 0) J[sp][idx_oh] = -1.0;
        if (idx_hco3 >= 0) J[sp][idx_hco3] = -1.0;
        if (idx_co3 >= 0) J[sp][idx_co3] = -2.0;
        continue;
      }
      if (static_cast<int>(sp) == co2_index)
      {
        const auto finite_or_zero = [](double value) -> double { return std::isfinite(value) ? value : 0.0; };
        for (std::size_t j = 0; j < n_liq_vars; ++j)
        {
          const double xk = n_tot_liq > 0.0 ? nL[co2_index] / n_tot_liq : 0.0;
          const double dlnx = xk <= analytic_activity_floor ? 0.0 :
            ((j == static_cast<std::size_t>(co2_index) ? 1.0 / std::max(nL[co2_index], 1e-30) : 0.0)
             - 1.0 / std::max(n_tot_liq, 1e-30));
          J[sp][j] = dlnx + finite_or_zero(props.DlnFugDn_liq[j + co2_index * n_liq_vars]);
        }
        continue;
      }
      J[sp][sp] = -1.0;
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
    J[eq_water][n_liq_vars + indices.vapor_water_index] = 1.0;

    const std::size_t eq_co2 = n_liq_vars + 1;
    J[eq_co2][n_liq_vars + indices.vapor_co2_index] = 1.0;

    for (std::size_t j = 0; j < n_liq_vars; ++j)
    {
      for (std::size_t rxn = 0; rxn < n_rxn; ++rxn)
      {
        for (std::size_t sp = 0; sp < n_liq_vars; ++sp)
        {
          double dln_activity_dn = 0.0;
          if (props.activities[sp] > analytic_activity_floor)
            dln_activity_dn = finite_or_zero(props.DactivitiesDn[j + sp * n_liq_vars]) / props.activities[sp];
          J[n_liq_vars + n_vap_vars + rxn][j] -= stoich_matrix[rxn][sp] * dln_activity_dn;
        }
      }
    }
  }
};

auto solve_water_co2_phase_chemical_equilibrium_open_co2_reservoir(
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
  double lnphi_co2_reservoir,
  int max_outer_iterations,
  int max_inner_iterations,
  double tolerance,
  std::ostream& os,
  const PhaseChemicalEquilibriumOptions& options) -> PhaseChemicalEquilibriumResult
{
  PhaseChemicalEquilibriumResult result{};
  const std::size_t n_liq_vars = n_liq.size();
  const std::size_t n_vap_vars = n_vap.size();
  const std::size_t n_rxn = reaction_coordinates.size();
  const std::size_t n_total_vars = n_liq_vars + n_vap_vars + n_rxn;
  equation_residuals.assign(n_total_vars, 0.0);
  variable_residuals.assign(n_total_vars, 0.0);

  auto indices = validate_problem(reaction_coordinates, lnK, stoich_matrix, components_Liq, components_Vap,
    water_index, co2_index, n_liq_vars, n_vap_vars);

  OpenCO2ReservoirEvaluator evaluator{
    T, P, lnK, stoich_matrix, x_liq, y_vap, total_species, parameters_Liq, parameters_Vap,
    SigmaComponents_Liq, SigmaComponents_Vap, sigma_function_of_T, kij_function_of_T,
    components_Liq, components_Vap, infinite_dilution_ln_fugacity, lnphi_pure_water,
    lnphi_co2_reservoir, co2_index, water_index, os, indices, n_liq_vars, n_vap_vars, n_rxn, n_total_vars
  };

  Vec<double> state(n_total_vars, 0.0);
  for (std::size_t i = 0; i < n_liq_vars; ++i) state[i] = n_liq[i];
  for (std::size_t i = 0; i < n_vap_vars; ++i) state[n_liq_vars + i] = n_vap[i];
  for (std::size_t i = 0; i < n_rxn; ++i) state[n_liq_vars + n_vap_vars + i] = reaction_coordinates[i];
  Vec<double> prev_state = state;

  for (int outer = 0; outer < max_outer_iterations; ++outer)
  {
    int count_inner_iterations = 0;
    for (int inner = 0; inner < max_inner_iterations; ++inner)
    {
      ++count_inner_iterations;
      evaluator.build_residuals(state, equation_residuals, true);
      const double norm_eq = norm(equation_residuals, 2);
      if (norm_eq < tolerance) break;

      Vec<Vec<double>> J;
      if (options.use_numerical_jacobian) evaluator.build_numerical_jacobian(state, J);
      else evaluator.build_analytic_jacobian(state, J);

      Vec<double> rhs(n_total_vars, 0.0);
      for (std::size_t i = 0; i < n_total_vars; ++i) rhs[i] = -equation_residuals[i];
      Vec<double> delta = solve_dense_linear_system(std::move(J), std::move(rhs));

      const double min_moles = 1e-20;
      const double max_state = 1e6;
      Vec<double> trial_state(state.size());
      Vec<double> trial_residuals(n_total_vars, 0.0);
      double step_scale = 1.0;
      double feasible_scale = 1.0;
      double max_rel_change = 0.0;
      for (std::size_t i = 0; i < n_total_vars; ++i)
      {
        const double denom = std::max(std::abs(state[i]), 1.0);
        max_rel_change = std::max(max_rel_change, std::abs(delta[i]) / denom);
        if (i < n_liq_vars + n_vap_vars && delta[i] < 0.0)
        {
          const double headroom = std::max(state[i] - min_moles, 0.0);
          feasible_scale = std::min(feasible_scale, 0.99 * headroom / (-delta[i]));
        }
      }
      if (max_rel_change > 1.0) step_scale = std::min(step_scale, 0.5 / max_rel_change);
      if (!options.use_numerical_jacobian && max_rel_change > 0.25)
        step_scale = std::min(step_scale, 0.10 / max_rel_change);
      if (std::isfinite(feasible_scale) && feasible_scale > 0.0)
        step_scale = std::min(step_scale, feasible_scale);
      step_scale = std::max(step_scale, 1e-12);

      auto apply_step_with_clipping = [&](double scale, Vec<double>& dest)
      {
        dest = state;
        for (std::size_t i = 0; i < n_total_vars; ++i)
        {
          dest[i] += scale * delta[i];
          if (i < n_liq_vars + n_vap_vars) dest[i] = std::max(dest[i], min_moles);
        }
      };

      const double current_norm_eq = norm_eq;
      bool accepted_step = false;
      double applied_scale = step_scale;
      Vec<double> previous_state = state;
      double best_norm = std::numeric_limits<double>::infinity();
      Vec<double> best_state = state;
      int attempted_line_search_iterations = 0;

      for (int ls_iter = 0; ls_iter < 32; ++ls_iter)
      {
        attempted_line_search_iterations = ls_iter + 1;
        apply_step_with_clipping(applied_scale, trial_state);
        const auto invalid_state = std::any_of(trial_state.begin(), trial_state.end(),
          [&](double v){ return !std::isfinite(v) || std::abs(v) > max_state; });
        if (invalid_state)
        {
          applied_scale *= 0.5;
          continue;
        }

        try
        {
          evaluator.build_residuals(trial_state, trial_residuals, false);
        }
        catch (const std::exception&)
        {
          applied_scale *= 0.5;
          continue;
        }

        const double trial_norm = norm(trial_residuals, 2);
        if (trial_norm < best_norm)
        {
          best_norm = trial_norm;
          best_state = trial_state;
        }
        const double sufficient_reduction_factor = options.use_numerical_jacobian ? 0.9 : 0.999;
        const double min_scale = options.use_numerical_jacobian ? 1e-6 : 1e-12;
        if (trial_norm <= current_norm_eq * sufficient_reduction_factor || applied_scale < min_scale)
        {
          accepted_step = true;
          break;
        }
        applied_scale *= 0.5;
      }

      state = accepted_step ? trial_state : best_state;
      for (std::size_t i = 0; i < n_total_vars; ++i) variable_residuals[i] = std::abs(state[i] - previous_state[i]);

      evaluator.build_residuals(state, equation_residuals, true);
      const double inner_var_norm = norm(variable_residuals, 2);
      const double inner_eq_norm = norm(equation_residuals, 2);
      const bool equations_converged = inner_eq_norm < tolerance;
      const bool step_is_small = inner_var_norm < tolerance;
      const bool equations_improved = inner_eq_norm < current_norm_eq * 0.5;
      os << "[EquilibrioOpenCO2] outer=" << outer + 1
         << ", inner=" << inner + 1
         << ", ls_iters=" << attempted_line_search_iterations
         << ", accepted_step=" << (accepted_step ? 1 : 0)
         << ", applied_scale=" << applied_scale
         << ", norm_var_post=" << inner_var_norm
         << ", norm_eq_post=" << inner_eq_norm << '\n';
      evaluator.log_top_entries(equation_residuals,
        [&](std::size_t idx){ return evaluator.equation_label(idx); },
        "[EquilibrioOpenCO2] top_residuals_post_step:", 3);
      if (equations_converged || (count_inner_iterations > 1 && step_is_small && equations_improved))
        break;
    }

    for (std::size_t i = 0; i < n_liq_vars; ++i) n_liq[i] = state[i];
    for (std::size_t i = 0; i < n_vap_vars; ++i) n_vap[i] = state[n_liq_vars + i];
    for (std::size_t i = 0; i < n_rxn; ++i) reaction_coordinates[i] = state[n_liq_vars + n_vap_vars + i];
    update_phase_mole_fractions(n_liq, x_liq);
    update_phase_mole_fractions(n_vap, y_vap);

    Vec<double> diff_state(n_total_vars, 0.0);
    for (std::size_t i = 0; i < n_total_vars; ++i) diff_state[i] = state[i] - prev_state[i];
    const double norm_vars = norm(diff_state, 2);
    const double norm_eq = norm(equation_residuals, 2);
    result.liquid_charge = charge_of_species_in_solver_order(components_Liq, n_liq);
    prev_state = state;

    if (norm_vars < tolerance && norm_eq < tolerance)
    {
      result.converged = true;
      result.outer_iterations = outer + 1;
      result.inner_iterations = max_inner_iterations;
      result.variable_norm = norm_vars;
      result.equation_norm = norm_eq;
      return result;
    }
  }

  result.converged = false;
  result.outer_iterations = max_outer_iterations;
  result.inner_iterations = max_inner_iterations;
  result.variable_norm = norm(variable_residuals, 2);
  result.equation_norm = norm(equation_residuals, 2);
  result.liquid_charge = charge_of_species_in_solver_order(components_Liq, n_liq);
  return result;
}
} // namespace local_open_co2

// Pressão de saturação da água (bar) em função de Ts [K].
// Fórmulas (IAPWS-IF97, Saturation-Pressure Eq.):
// θ = Ts/T* + n9 / ((Ts/T*) - n10)  com  p* = 1 MPa, T* = 1 K  (=> Ts/T* = Ts)
// A = θ^2 + n1 θ + n2
// B = n3 θ^2 + n4 θ + n5
// C = n6 θ^2 + n7 θ + n8
// (ps / p*) = [ 2 C / ( -B + sqrt(B^2 - 4 A C) ) ]^4
// Retorna ps em bar.
// Faixa de validade (IAPWS-IF97, Região 1): 273.15 K ≤ T ≤ 647.096 K
auto water_psat_bar(double Ts_K, double &psat_bar) -> void
{
    static constexpr double n_psat[10] = {
        0.11670521452767e4,   // n1
      -0.72421316703206e6,   // n2
      -0.17073846940092e2,   // n3
        0.12020824702470e5,   // n4
      -0.32325550322333e7,   // n5
        0.14915108613530e2,   // n6
      -0.48232657361591e4,   // n7
        0.40511340542057e6,   // n8
      -0.23855557567849e0,   // n9
        0.65017534844798e3    // n10
    };  

    if (Ts_K <= 0.0)
        throw std::invalid_argument("water_psat_bar: Ts deve ser > 0 K.");


    // p* = 1 MPa, T* = 1 K  -> Ts/T* = Ts
    auto theta = Ts_K + n_psat[8] / (Ts_K - n_psat[9]);

    auto A = theta*theta + n_psat[0]*theta + n_psat[1];
    auto B = n_psat[2]*theta*theta + n_psat[3]*theta + n_psat[4];
    auto C = n_psat[5]*theta*theta + n_psat[6]*theta + n_psat[7];

    auto disc = B*B - 4.0*A*C;
    auto sqrt_disc = std::sqrt(disc < 0.0 && disc > -1e-18 ? 0.0 : disc);

    auto frac  = (2.0*C) / (-B + sqrt_disc);
    auto ps_MP = std::pow(frac, 4.0); // ps / p*  (p* = 1 MPa) => ps em MPa

    psat_bar = ps_MP * 10.0; // MPa -> bar
}

// Verifica p_s(T) em 3 pontos de referência (tabela IF97).
// Imprime uma tabelinha com erro absoluto e relativo.
// Tol. padrão bem apertada (resultados IF97 costumam bater ~1e-10 relativo).
auto verify_water_psat(std::ostream& os = std::cout,
                              double tol_rel = 1e-8,
                              double tol_abs = 0.0) -> void
{
    struct Case { double T_K; double ps_ref_MPa; };
    const std::vector<Case> tests = {
        {300.0, 0.353658941e-2}, // 0.00353658941 MPa
        {500.0, 0.263889776e+1}, // 2.63889776 MPa
        {600.0, 0.123443146e+2}  // 12.3443146 MPa
    };

    os << "\n===== Verificacao p_s(T) (IAPWS-IF97) =====\n";
    os << "T [K]    p_ref [MPa]      p_calc [MPa]      abs_err        rel_err      Status\n";
    os << "-------------------------------------------------------------------------------\n";

    bool all_ok = true;
    static double ps_calc_MPa;
    for (const auto& tc : tests)
    {
        water_psat_bar(tc.T_K, ps_calc_MPa); // returns psat in bar
        ps_calc_MPa *= 0.1; // bar -> MPa
        auto abs_err = std::fabs(ps_calc_MPa - tc.ps_ref_MPa);
        auto rel_err = abs_err / std::max(tc.ps_ref_MPa, 1e-16);
        const bool ok = (abs_err <= tol_abs) || (rel_err <= tol_rel);
        all_ok &= ok;

        os << std::fixed << std::setprecision(1)
           << std::setw(6) << tc.T_K << "  "
           << std::scientific << std::setprecision(9)
           << std::setw(14) << tc.ps_ref_MPa << "  "
           << std::setw(14) << ps_calc_MPa   << "  "
           << std::setw(12) << abs_err       << "  "
           << std::setw(12) << rel_err
           << (ok ? "   OK" : "   FAIL") << '\n';
    }

    os << "-------------------------------------------------------------------------------\n";
    os << (all_ok ? ">> Todos os testes passaram.\n"
                  : ">> Pelo menos um teste falhou.\n");
}

// Calcula densidade da água (g/cm^3) pela relação IF97 (Região 1)
auto water_density_gcm3(double T, double P, double& rho) -> void
{
    /*
    Calcula a densidade da água (g/cm^3) pela relação IF97 (Região 1).
    Faixa de validade (IAPWS-IF97, Região 1):
    273.15 K ≤ T ≤ 623.15 K
    p_s(T) ≤ p ≤ 100 MPa

    Fórmulas usadas:
      v x p / (R T) = π x γ_π,
      π = p / p(star),   τ = T(star)/T,  p(star) = 16.53 MPa,  T(star) = 1386 K,
      γ_π = Σ_{i=1..34} [- n_i * I_i * (7.1 - π)^(I_i-1) * (τ - 1.222)^(J_i)].
  
    Entradas:
      T_K  : temperatura em K
      P_Pa : pressão em Pa  (é convertida internamente para MPa)
  
    Saída:
      densidade em g/cm^3
    */
    static double IW[34] = {
      0,0,0,0,0,0,0,0,
      1,1,1,1,1,1,
      2,2,2,2,2,
      3,3,3,
      4,4,4,
      5,
      8,8,
      21,23,29,30,31,32    
    };

    static double JW[34] = {
      -2,-1, 0, 1, 2, 3, 4, 5,
      -9,-7,-1, 0, 1, 3,
      -3, 0, 1, 3, 17,
      -4, 0, 6,
      -5,-2,10,
      -8,
      -11,-6,
      -29,-31,-38,-39,-40,-41      
    };

    static double nW[34] = {
      0.14632971213167,
      -0.84548187169114,
      -0.37563603672040e1,
      0.338515169168385e1,
      -0.95791963387872e0,
      0.15772038513228e0,
      -0.16616417199501e-1,
      0.81214629983568e-3,
      0.28319080123804e-3,
      -0.60706301565874e-3,
      -0.18990068218419e-1,
      -0.32529748770505e-1,
      -0.21841717175414e-1,
      -0.52838357969930e-4,
      -0.47184321073267e-3,
      -0.30001780793026e-3,
      0.47661393906987e-4,
      -0.44141845330846e-5,
      -0.72694996297594e-15,
      -0.31679644845054e-4,
      -0.28270797985312e-5,
      -0.85205128120103e-9,
      -0.22425281908000e-5,
      -0.65171222895601e-6,
      -0.14341729937924e-12,
      -0.40516996860117e-6,
      -0.12734301741641e-8,
      -0.17424871230634e-9,
      -0.68762131295531e-18,
      0.14478307828521e-19,
      0.26335781662795e-22,
      -0.11947622640071e-22,
      0.18228094581404e-23,
      -0.93537087292458e-25
    }; 

    // Conversões e variáveis adimensionais
    auto p_MPa = P * 1.0e-6;            // Pa -> MPa
    auto pi     = p_MPa / 16.53;           // π
    auto tau    = 1386.0 / T;            // τ

    // Derivada do potencial de Gibbs adimensional em relação a π
    auto gamma_pi = 0.0;
    for (auto i = 0; i < 34; ++i) {
      if (IW[i] == 0.0) continue; // evita pow(...,-1) e 0*inf -> NaN

      // termo: -n_i * I_i * (7.1 - π)^(I_i - 1) * (τ - 1.222)^(J_i)
      auto term =
          -nW[i] * IW[i]
          * std::pow(7.1 - pi, IW[i] - 1.0)
          * std::pow(tau - 1.222, JW[i]);
      gamma_pi += term;
    }

    // Constantes em SI
    static constexpr double R_univ  = 8.31446261815324;   // J/(mol·K)
    static constexpr double M_H2O   = 0.018015268;        // kg/mol  (massa molar da água)
    auto R_spec = R_univ / M_H2O;                 // J/(kg·K)

    // Volume específico: m^3/kg
    auto v_m3kg = (R_spec * T / P) * (pi * gamma_pi);  // m^3/kg

    // Densidade: kg/m^3  -> g/cm^3
    auto rho_kg_m3 = 1.0 / v_m3kg;
    auto rho_g_cm3 = rho_kg_m3 / 1000.0;
    rho = rho_g_cm3;
}

static inline double water_specific_volume_from_rho(double rho_gcm3)
{
    // rho_gcm3 [g/cm^3] -> rho_kgm3 [kg/m^3] -> v [m^3/kg]
    auto rho_kgm3 = rho_gcm3 * 1000.0;
    return 1.0 / rho_kgm3;
}

// Verifica 3 pontos de teste da correlação (tabela do paper).
// Retorna true se todos passarem. Imprime uma tabela com erros.
auto verify_water_density(std::ostream& os = std::cout,
                          double tol_rel = 5e-6,   // 5 ppm
                          double tol_abs = 5e-9) -> void   // m^3/kg 
{
    struct Case { double T_K, P_MPa, v_ref; };
    const std::vector<Case> tests = {
        // T=300 K, p=3 MPa, v = 0.100215168 × 10^-2 m^3/kg
        {300.0,  3.0, 0.100215168e-2},
        // T=300 K, p=80 MPa, v = 0.971180894 × 10^-3 m^3/kg
        {300.0, 80.0, 0.971180894e-3},
        // T=500 K, p=3 MPa, v = 0.120241800 × 10^-2 m^3/kg
        {500.0,  3.0, 0.120241800e-2}
    };

    os << "\n===== Verificacao densidade/volume especifico da agua =====\n";
    os << "T(K)   P(MPa)        v_ref [m^3/kg]   v_calc [m^3/kg]   abs_err      rel_err\n";
    os << "-----------------------------------------------------------------------------\n";

    bool all_ok = true;
    static double rho_g;

    for (const auto& tc : tests)
    {
        auto P_Pa   = tc.P_MPa * 1e6;               // MPa -> Pa
        water_density_gcm3(tc.T_K, P_Pa, rho_g);
        auto v_calc = water_specific_volume_from_rho(rho_g);

        auto abs_err = std::fabs(v_calc - tc.v_ref);
        auto rel_err = abs_err / std::max(tc.v_ref, 1e-16);

        const bool ok = (abs_err <= tol_abs) || (rel_err <= tol_rel);
        all_ok = all_ok && ok;

        os << std::fixed << std::setprecision(1)
           << std::setw(5) << tc.T_K << "  "
           << std::setw(6) << tc.P_MPa << "  ";

        os << std::scientific << std::setprecision(9)
           << std::setw(16) << tc.v_ref << "  "
           << std::setw(16) << v_calc   << "  "
           << std::setw(10) << abs_err  << "  "
           << std::setw(10) << rel_err
           << (ok ? "   OK" : "   FAIL") << '\n';
    }

    os << "-----------------------------------------------------------------------------\n";
    os << (all_ok ? ">> Todos os testes passaram.\n" : ">> Pelo menos um teste falhou.\n");
}

// Impõe x_H2O^L >= 0.5:  0.5*(nH2O + nCO2) - nH2O <= 0
static void xH2O_ge_50pct(unsigned m, double* result, unsigned n,
  const double* var, double* grad, void* data)
{
  (void)m; (void)n;

  // var[0] = n_H2O^L ; var[1] = n_CO2^L   (seu caso com 2 voláteis)
  auto nH2O_L = var[0];
  auto nCO2_L = var[1];

  // c(var) <= 0  <=>  x_H2O^L >= 0.5 com 2 voláteis (H2O, CO2)
  // x_H2O^L = nH2O_L / (nH2O_L + nCO2_L)
  result[0] = 0.5*(nH2O_L + nCO2_L) - nH2O_L; // grad[0] = -0.5; grad[1] = 0.5


  if (grad) {
    // zera gradiente
    for (unsigned k = 0; k < n; ++k) grad[k] = 0.0;
    // dc/dn_H2O = 0.5 - 1 = -0.5
    // dc/dn_CO2 = 0.5
    grad[0] = -0.5;
    if (n >= 2) grad[1] = 0.5;
    // (demais variáveis inexistentes aqui)
  }
}

// Gera "saida_otimizacao_YYYY-MM-DD_HH-MM-SS.txt"
auto make_timestamped_filename = [](const String& prefix = "otimizacao",
  const String& ext = ".txt") {
  using Clock = std::chrono::system_clock;
  auto now = Clock::now();
  std::time_t tt = Clock::to_time_t(now);
  std::tm tm{};
#if defined(_WIN32) || defined(_WIN64)
  localtime_s(&tm, &tt);   // thread-safe no Windows
#else
  localtime_r(&tt, &tm);   // thread-safe no Linux/macOS
#endif
  std::ostringstream oss;
  // Use '-' em vez de ':' para ser válido no Windows
  oss << prefix << "_" << std::put_time(&tm, "%Y-%m-%d_%H-%M-%S") << ext;
  return oss.str();
};

static double gibbs_objective_noIons(const Vec<double> &var, Vec<double> &grad, void *data)
{
  auto *md = static_cast<MinimizationData*>(data);
  const int ncompEqui = md->ncomp_Vap;   // voláteis (H2O, CO2, ...)
  const int ncompLiq  = md->ncomp_Liq;   

  static Vec<double> n_liq, n_vap, x_liq, x_vap, mu_liq, mu_vap, dmuL, dmuV;
  if ((int)n_liq.size() != ncompLiq) { n_liq.assign(ncompLiq,0.0); x_liq.assign(ncompLiq,0.0); mu_liq.assign(ncompLiq,0.0); dmuL.assign(ncompLiq*ncompLiq,0.0); }
  if ((int)n_vap.size() != ncompEqui) { n_vap.assign(ncompEqui,0.0); x_vap.assign(ncompEqui,0.0); mu_vap.assign(ncompEqui,0.0); dmuV.assign(ncompEqui*ncompEqui,0.0); }

  // líquido: voláteis = variáveis
  double sum_liq = 0.0, sum_vap = 0.0;
  for (auto i=0; i<ncompEqui; ++i) { n_liq[i] = var[i]; sum_liq += n_liq[i]; }

  // vapor por balanço global
  for (auto i=0; i<ncompEqui; ++i) {
    auto nT_i = md->n_total[i] + md->n_total[i + ncompLiq];
    n_vap[i] = nT_i - n_liq[i];
    sum_vap += n_vap[i];
    if (n_vap[i] < -1e-14 || n_liq[i] < -1e-14)
      return 1e50 + 1e20*(std::max(0.0,-n_vap[i]) + std::max(0.0,-n_liq[i]));
  }

  // frações
  auto eps = 1e-40;
  for (auto i=0; i<ncompLiq;  ++i) x_liq[i] = n_liq[i] / std::max(sum_liq, eps);
  for (auto i=0; i<ncompEqui; ++i) x_vap[i] = n_vap[i] / std::max(sum_vap, eps);
  if (x_liq[md->WaterIndex] < 0.5 || x_vap[md->WaterIndex] > 0.5) return 1.e20;

  // μ absolutos
  calculate_absolute_chemical_potentials(
    mu_liq, dmuL, sum_liq, 0, md->G_std_Liq, x_liq, ncompLiq, md->parameters_Liq,
    md->T, md->P, md->Pr, md->sigma_function_of_T, md->SigmaComponents_Liq,
    md->kij_function_of_T, md->species_names_Liq
  );
  calculate_absolute_chemical_potentials(
    mu_vap, dmuV, sum_vap, 1, md->G_std_Vap, x_vap, ncompEqui, md->parameters_Vap,
    md->T, md->P, md->Pr, md->sigma_function_of_T, md->SigmaComponents_Vap,
    md->kij_function_of_T, md->species_names_Vap
  );

  // G total
  double G = 0.0;
  for (auto i=0; i<ncompLiq;  ++i) G += n_liq[i]*mu_liq[i];
  for (auto i=0; i<ncompEqui; ++i) G += n_vap[i]*mu_vap[i];

  // gradiente apenas p/ voláteis: ∂G/∂n_i^L = μ_i^L - μ_i^V
  if (!grad.empty()) {
    grad.assign(ncompEqui, 0.0);
    for (int j=0; j<ncompEqui; ++j) grad[j] = mu_liq[j] - mu_vap[j];
  }

if (md->print_log)
{
  static long long iter = 0;
  static bool header_once = false;
  static String last_algo = "";

  // resíduos físicos (voláteis): r[j] = mu_liq[j] - mu_vap[j]
  Vec<double> r(ncompEqui, 0.0);
  for (int j = 0; j < ncompEqui; ++j) r[j] = mu_liq[j] - mu_vap[j];

  // larguras e separador
  const int  W_ITER = 8;     // 1ª coluna
  const int  W_ALGO = 16;    // 2ª coluna
  const int  W_NUM  = 25;    // demais colunas
  const char SEP    = ' ';   // 1 espaço entre colunas

  // helpers (imprimem a célula e um separador)
  auto col_str = [&](std::ostream& os, String s, int w, bool left=true) {
    if ((int)s.size() > w) s = (w >= 3) ? s.substr(0, w - 3) + "..." : s.substr(0, w);
    os << (left ? std::left : std::right)
       << std::setw(w) << std::setfill(' ') << s
       << SEP;
  };
  auto col_num = [&](std::ostream& os, double v, int w) {
    std::ostringstream ss; ss.setf(std::ios::scientific); ss << std::setprecision(10) << v;
    os << std::right << std::setw(w) << std::setfill(' ') << ss.str() << SEP;
  };
  auto col_int = [&](std::ostream& os, long long v, int w, bool left=true) {
    os << (left ? std::left : std::right)
       << std::setw(w) << std::setfill(' ') << v
       << SEP;
  };

  String log_name = "nlopt_log" + (md->out_filename.empty() ? "" : ("_" + md->out_filename));  std::ofstream fout;

  // cabeçalho (apenas 1x)
  if (!header_once)
  {
    md->bestFobj = 1.e20; md->bestIter = -1;

    fout.open(log_name, std::ios::out);
    fout.setf(std::ios::scientific); fout << std::setprecision(10);

    fout << "# Optimizing case:\t" << (md->out_filename.empty() ? "(unset)" : md->out_filename) << "\n";
    fout << "# T(K)\t" << md->T << "\tP(Pa)\t" << md->P << "\n";
    fout << "# species_liq:"; for (auto i = 0; i < ncompLiq; ++i)  fout << (i ? "," : "\t") << md->species_names_Liq[i];
    fout << "\n# species_vap:"; for (auto i = 0; i < ncompEqui; ++i) fout << (i ? "," : "\t") << md->species_names_Vap[i];
    fout << "\n# mu_residue = mu_liq - mu_vap (should tend to zero)\n\n";

    // cabeçalho de colunas (iter antes de algo)
    col_str(fout, "Iter", W_ITER, /*left=*/true);   // texto à esquerda
    col_str(fout, "Algorithm", W_ALGO, /*left=*/true);   // texto à esquerda

    // daqui pra frente, cabeçalhos numéricos à DIREITA
    for (auto i = 0; i < ncompLiq;  ++i)
      col_str(fout, "x_liq(" + md->species_names_Liq[i] + ")", W_NUM, /*left=*/false);

    for (auto i = 0; i < ncompEqui; ++i)
      col_str(fout, "x_vap(" + md->species_names_Vap[i] + ")", W_NUM, /*left=*/false);

    col_str(fout, "obj", W_NUM, /*left=*/false);

    for (int j = 0; j < ncompEqui; ++j)
      col_str(fout, "mu_residue(" + md->species_names_Vap[j] + ")", W_NUM, /*left=*/false);

    fout << '\n';
    fout.close();

    header_once = true;
    last_algo   = md->algo_name;
    iter        = 0; // inicia em 0
  }

  // se o algoritmo mudou: separa, reseta iter
  if (md->algo_name != last_algo)
  {
    fout.open(log_name, std::ios::app);
    fout << '\n';
    fout.close();
    iter = 0;
    last_algo = md->algo_name;
  }

  // decide se imprime
  bool print_now = (iter == 0) || (md->print_interval <= 1) || ((iter % md->print_interval) == 0);
  if (!print_now) { ++iter; return G; }

  // atualiza melhor (opcional)
  if (G < md->bestFobj) { md->bestFobj = G; md->bestIter = (int)iter; }

  // linha de dados
  fout.open(log_name, std::ios::app);
  fout.setf(std::ios::scientific); fout << std::setprecision(10);

  col_int(fout, iter,        W_ITER, /*left=*/true);   // sem espaços antes da 1ª coluna
  col_str(fout, md->algo_name, W_ALGO, /*left=*/true); // “algo” separado de “iter” pelo SEP
  for (auto i = 0; i < ncompLiq;  ++i) col_num(fout, x_liq[i], W_NUM);
  for (auto i = 0; i < ncompEqui; ++i) col_num(fout, x_vap[i], W_NUM);
  col_num(fout, G, W_NUM);
  for (int j = 0; j < ncompEqui; ++j) col_num(fout, r[j], W_NUM);

  fout << '\n';
  fout.close();

  ++iter;
}

  return G;
}

void sigma_function_of_T(int ncomp_changing_sigma, double T, 
  const Vec<Pair<String,int>> &components, Vec<double> &sigma0, Vec<double> &sigma, 
  Vec<double> &sigmaT, Vec<double> &sigmaTT)
{
  static auto a1 = 10.11,a2 = -0.01775,b1 = -1.417,b2 = -0.01146; // parameters for water2B
  const auto exp_a2T = std::exp(a2 * T);
  const auto exp_b2T = std::exp(b2 * T);
  for (auto i = 0; i < ncomp_changing_sigma; i++)
  {
    const auto index = components[i].second;
    if (components[i].first == "H2O")
    {
      sigma[index] = sigma0[index] + a1 * exp_a2T + b1 * exp_b2T;
      sigmaT[index] = a1 * a2 * exp_a2T + b1 * b2 * exp_b2T;
      sigmaTT[index] = a1 * a2 * a2 * exp_a2T + b1 * b2 * b2 * exp_b2T;        
    }  
    else
    {
      sigma[index] = sigma0[index];
      sigmaT[index] = 0.0;
      sigmaTT[index] = 0.0;
    }
  }
}

void kij_function_of_T(double T,const  Vec<String> &components, Vec<double> &kij, 
  Vec<double> &kijT, Vec<double> &kijTT, int n)
{
  static double a, b, Tstar = 298.15; // Modeling the CO2 Solubility in Aqueous Electrolyte Solutions Using ePC-SAFT (2020) Daniel Pabsch, Christoph Held,* and Gabriele Sadowski
   
  for (auto i = 0; i < n - 1; i++)
  {
    for (auto j = i+1; j < n; j++)
    {
      if (((components[i] == "H2O") && (components[j] == "CO2")) 
        || ((components[i] == "CO2") && (components[j] == "H2O"))) 
      {
        a = 0.0122;
        b = 0.0003016;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      } 
      else if (((components[i] == "H2O") && (components[j] == "Na+"))
        || ((components[i] == "Na+") && (components[j] == "H2O"))) 
      {
        a = 0.;//0.000455; // deveria ser 2.37999 segundo held(2014) epc-saft  revised
        b = 0.;//-0.007981;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }       
      else if (((components[i] == "H2O") && (components[j] == "K+"))
        || ((components[i] == "K+") && (components[j] == "H2O"))) 
      {
        a = 0.;//0.199; 
        b = 0.;//-4.012e-3;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      } 
      else if (((components[i] == "H2O") && (components[j] == "Mg+2"))
        || ((components[i] == "Mg+2") && (components[j] == "H2O"))) 
      {
        a = 0.;//-0.25; 
        b = 0.;//0.;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }                    
      else if (((components[i] == "H2O") && (components[j] == "Cl-"))
        || ((components[i] == "Cl-") && (components[j] == "H2O")))
      {
        a = 0.;//-0.25;
        b = 0.0;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }
      else if (((components[i] == "CO2") && (components[j] == "Na+"))
        || ((components[i] == "Na+") && (components[j] == "CO2"))) 
      {
        a = 0.;//0.178;
        b = 0.;//-0.005642;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }   
      else if (((components[i] == "CO2") && (components[j] == "K+"))
        || ((components[i] == "K+") && (components[j] == "CO2")))
      {
        a = 0.;//0.297;
        b = 0.;//2.210e-3;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }           
      else if (((components[i] == "CO2") && (components[j] == "Mg+2"))
        || ((components[i] == "Mg+2") && (components[j] == "CO2")))
      {
        a = 0.;//-0.619;
        b = 0.;//5.691e-3;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }              
      else if (((components[i] == "CO2") && (components[j] == "Cl-"))
        || ((components[i] == "Cl-") && (components[j] == "CO2")))
      {
        a = 0.;//0.699;
        b = 0.;//-0.00675;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }
      else if (((components[i] == "Na+") && (components[j] == "Cl-"))
        || ((components[i] == "Cl-") && (components[j] == "Na+"))) 
      {
        a = 0.317;
        b = 0.0;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }      
      else if (((components[i] == "K+") && (components[j] == "Cl-"))
        || ((components[i] == "Cl-") && (components[j] == "K+")))
      {
        a = 0.064;
        b = 0.0;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }  
      else if (((components[i] == "Mg+2") && (components[j] == "Cl-"))
        || ((components[i] == "Cl-") && (components[j] == "Mg+2")))
      {
        a = 0.817;
        b = 0.0;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }
      else if (((components[i] == "Na+") && (components[j] == "HCO3-"))
        || ((components[i] == "HCO3-") && (components[j] == "Na+")))
      {
        a = -0.514;
        b = 0.0;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }      
      else if (((components[i] == "H+") && (components[j] == "Cl-"))
        || ((components[i] == "Cl-") && (components[j] == "H+")))
      {
        a = 0.654;
        b = 0.0;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }
      else if (((components[i] == "Na+") && (components[j] == "OH-"))
        || ((components[i] == "OH-") && (components[j] == "Na+")))
      {
        a = 0.649;
        b = 0.0;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }
      else if (((components[i] == "K+") && (components[j] == "OH-"))
        || ((components[i] == "OH-") && (components[j] == "K+")))
      {
        a = 1.0;
        b = 0.0;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }                          
      //else std::cout << "No binary interaction parameters could be calculated between the components: " 
      //  << components[i] << " - " << components[j] << std::endl;

    }
  }

}

void compute_lnK(int nReactions, double T, double P, DVec& lnK)
{

  // Usa os mesmos valores de lnK adotados no caso de referência com
  // minimização da energia de Gibbs (Water + CO2). Esses valores foram
  // extraídos do SUPCRIT92 em base log10; aqui convertemos para ln.
  // Reações:
  // (1) H2O + CO2(aq)  <->  HCO3- + H+
  // (2) HCO3-          <->  CO3^2- + H+
  // (3) H2O            <->  H+ + OH-

  /*lnK.assign(nReactions, 0.0);
  constexpr double ln10 = 2.302585092994045684; // ln(10)
  lnK[0] = -6.298 * ln10;  // reação (1)
  lnK[1] = -10.250 * ln10; // reação (2)
  lnK[2] = -13.678 * ln10; // reação (3)*/

  // Formas usadas (Duan et al., 2008):
  // Para K1 e K2 (Eq. tipo 25 no paper; T em K, P e Ps em bar):
  // lnK = a1 + a2 T + a3/T + a4/T^2 + a5 ln T
  //     + (a6/T + a7/T^2 + a8/T ln T) (P - Ps)
  //     + (a9/T + a10/T^2 + a11/T ln T) (P - Ps)^2
  //
  // Para Kw (equação em base 10; T em K, ρw em g/cm^3):
  // log10 Kw = A + B/T + C/T^2 + D/T^3 + (E + F/T + G/T^2) log10 ρw
  // (convertido para ln multiplicando por ln 10)
  //
  // Observações do artigo (Duan et al., 2008):
  // • A forma acima corresponde à Eq. (25) (no paper) para K1 e K2.
  // • Algumas funções auxiliares do paper envolvem ρw(T,P) e p^sat(T).
  // ============================================================================

  // segurança: precisamos de 3 posições
  if (nReactions < 3) nReactions = 3;
  lnK.resize(nReactions, 0.0);

  // Conversões/unidades
  auto Pbar = P / 1.0e5; // Pa -> bar

  // ---------------- utilitários: água ----------------
  static double density_water_gcm3;     
  water_density_gcm3(T,P,density_water_gcm3);

  static double saturation_pressure_water_bar;
  water_psat_bar(T,saturation_pressure_water_bar);

  // ---------------- lnK para K1 e K2 ----------------
  auto lnK_eq25 = [&](const double a[]) -> double {
    auto invT  = 1.0 / T;
    auto invT2 = invT * invT;
    auto lnT   = std::log(T);
    auto dP    = Pbar - saturation_pressure_water_bar;
    auto base  = a[0] + a[1]*T + a[2]*invT + a[3]*invT2 + a[4]*lnT;
    auto linP  = (a[5]*invT + a[6]*invT2 + a[7]*invT*lnT) * dP;
    auto quadP = (a[8]*invT + a[9]*invT2 + a[10]*invT*lnT) * dP * dP;
    return base + linP + quadP;
  };

  // Coeficientes K1 (na ordem a1..a11)
  static const double A_K1[11] = {
    233.5159304, 0.0, -11974.38348, 0.0, -36.50633536,
    -45.08004597, 2131.318848, 6.714256299,
    0.008393915212, -0.4015441404, -0.00124018735
  };
  lnK[0] = lnK_eq25(A_K1);

  // Coeficientes K2 (na ordem a1..a11)
  static const double A_K2[11] = {
    -151.1815202, -0.0886955777, -1362.259146, 0.0, 27.79798156,
    -29.51448102, 1389.015354, 4.419625804,
    0.003219993525, -0.1644471261, -0.0004736672395
  };
  lnK[1] = lnK_eq25(A_K2);

  // ---------------- lnK para Kw ----------------
  // Kw é o produto iônico da água em (mol/kg)², ou seja, é o produto das
  // concentrações molais de H+ e OH- em água pura.
  auto log10_Kw = [&]() -> double {
    // ρw em g/cm^3
    auto rho_w = density_water_gcm3;
    // proteção numérica
    rho_w = std::max(rho_w, 1.0e-12);

    auto A = -4.098;
    auto B = -3245.2;
    auto C =  2.2362e5;
    auto D = -3.984e7;
    auto E =  13.957;
    auto F = -1262.3;
    auto G =  8.5641e5;

    auto invT  = 1.0 / T;
    auto invT2 = invT * invT;
    auto invT3 = invT2 * invT;

    return A + B*invT + C*invT2 + D*invT3
          + (E + F*invT + G*invT2) * std::log10(rho_w);
  };

  constexpr double ln10 = 2.302585092994045684; // ln(10)
  lnK[2] = ln10 * log10_Kw(); // converte para ln

  // testar para T = 308.3 K e 3.8 bar se os valores calculados são os mesmos do SUPCRIT92
  /*auto um = -6.298 * ln10;  // reação (1)
  auto dois = -10.250 * ln10; // reação (2)
  auto tres = -13.678 * ln10; // reação (3)*/


}

// -----------------------------------------------------------------------------
// Chutes iniciais para espécies do sistema carbonato em fase líquida
// Saída em mol (mesmas “unidades extensivas” das suas variáveis de decisão).
// Reações (mesma convenção do seu compute_lnK):
// (1) H2O + CO2(aq)  <->  HCO3- + H+        (K1)
// (2) HCO3-          <->  CO3^2- + H+       (K2)
// (3) H2O            <->  H+ + OH-          (Kw)
// -----------------------------------------------------------------------------
struct CarbonateInitialGuess {
    double n_H2O;    // H2O
    double n_CO2aq;  // CO2(aq) ~ H2CO3  
    double n_Hplus;   // H+
    double n_OH;      // OH-
    double n_HCO3;    // HCO3-
    double n_CO3;     // CO3--
    double n_Na;      // Na+
};

// Gera chutes a partir de T [K], P [Pa], n_H2O^L e n_CO2^L (mols na fase líquida).
// Estratégia:
//  1) Volume líquido efetivo V_L ≈ n_H2O^L / 55.508  [L] (55.508 mol/L ≈ água pura).
//  2) CT_moles = n_CO2^L  (assume inicialmente todo carbono dissolvido está no "pool" aquoso).
//  3) CT_conc = CT_moles / V_L  [mol/L].
//  4) H = sqrt(max(K1*CT_conc, Kw))                       (pH ácido por CO2 ou água pura).
//  5) Frações de espécie no pool de carbono: α0, α1, α2 com D = H^2 + K1 H + K1 K2.
//     [H2CO3]=α0 CT_conc, [HCO3-]=α1 CT_conc, [CO3--]=α2 CT_conc.
//  6) [OH-] = Kw / H.
//  7) Converte tudo para mol: n_i = [i] * V_L.
// Observação: é só um CHUTE. O resolvedor vai ajustar via balanços/neutralidade.
static inline CarbonateInitialGuess
make_initial_carbonate_guesses(double T, double P,
                               double nH2O_L, double nCO2_L)
{
    constexpr double min_moles = 1.e-16; // limite inferior para todos os componentes
    const auto min_moles_ld = static_cast<long double>(min_moles);

    CarbonateInitialGuess g{};

    auto compute_charge = [](const CarbonateInitialGuess& gg)
    {
        return static_cast<long double>(gg.n_Hplus)
          - static_cast<long double>(gg.n_OH)
          - static_cast<long double>(gg.n_HCO3)
          - 2.0L * static_cast<long double>(gg.n_CO3);
    };

    // Proteções básicas
    nH2O_L  = std::max(nH2O_L,  min_moles);
    nCO2_L  = std::max(nCO2_L,  0.0);

    // 1) Volume líquido efetivo (L) usando a “concentração molar” da água
    //    55.508 mol/L ≈ 1 kg de água por litro (25 °C). Bom o suficiente para chute.
    auto c_water_molar = 55.508;  // mol/L
    auto V_L = std::max(nH2O_L / c_water_molar, min_moles); // L

    // 2) & 3) Carbono inorgânico total (mols) e sua concentração
    auto CT_moles = nCO2_L;                 // palpite: todo CO2_liq está no pool
    auto CT_conc  = CT_moles / V_L;        // mol/L

    // 4) Constantes de equilíbrio (ln K) obtidas da função de referência
    DVec lnK(3, 0.0);
    compute_lnK(/*nReactions*/3, T, P, lnK);
    auto K1 = std::exp(lnK[0]);
    auto K2 = std::exp(lnK[1]);
    auto Kw = std::exp(lnK[2]); 

    // pH chute: controla acidez. Usa “água pura” ou “CO2 ácido”, o que for maior.
    auto H = std::sqrt(std::max(K1 * CT_conc, Kw));    // [H+] em mol/L
    // Guardas por robustez numérica (apenas para evitar NaN/overflow no chute)
    H = std::min(std::max(H, 1e-20), 1e2);

    // 5) Frações de espécie do sistema carbonato (em concentração)
    auto D  = H*H + K1*H + K1*K2;
    auto a0 = 1.0, a1 = 0.0, a2 = 0.0;
    if (D > 0.0) {
        a0 = (H*H)   / D;        // fração de H2CO3 (CO2(aq))
        a1 = (K1*H)  / D;        // fração de HCO3-
        a2 = (K1*K2) / D;        // fração de CO3--

        // normaliza para lidar com arredondamentos na soma (a0+a1+a2)
        auto sum_a = a0 + a1 + a2;
        if (sum_a > 0.0) {
            a0 /= sum_a;
            a1 /= sum_a;
            a2 /= sum_a;
        }
    }

    // 6) Hidróxido pela autoprotólise
    auto OH_conc = Kw / H;

    // 7) Converte para mol (usa V_L)
    g.n_CO2aq = std::max(min_moles, a0 * CT_moles);   // mol
    g.n_HCO3  = std::max(min_moles, a1 * CT_moles);   // mol
    g.n_CO3   = std::max(min_moles, a2 * CT_moles);   // mol
    g.n_Hplus = std::max(min_moles, H * V_L);         // mol

    // Corrige qualquer desvio de carbono (garante C_total = nCO2_L)
    const auto carbon_pool = g.n_CO2aq + g.n_HCO3 + g.n_CO3;
    if (carbon_pool > 0.0) {
        const long double scale = static_cast<long double>(nCO2_L) /
                                  static_cast<long double>(carbon_pool);
        g.n_CO2aq = static_cast<double>(static_cast<long double>(g.n_CO2aq) * scale);
        g.n_HCO3  = static_cast<double>(static_cast<long double>(g.n_HCO3)  * scale);
        g.n_CO3   = static_cast<double>(static_cast<long double>(g.n_CO3)   * scale);
    }

    // Balanços totais de H e O (mol) a partir das quantidades iniciais de H2O e CO2
    const long double H_total = 2.0L * static_cast<long double>(nH2O_L);
    const long double O_total = static_cast<long double>(nH2O_L) +
                                2.0L * static_cast<long double>(nCO2_L);

    // Correções finais garantindo balanço elementar e eletroneutralidade dentro do chute
    // inicial. Trabalhamos em long double para reduzir cancelamentos.
    auto element_totals_ld = [](const CarbonateInitialGuess& gg,
                                long double& C, long double& H, long double& O)
    {
        C = static_cast<long double>(gg.n_CO2aq)
          + static_cast<long double>(gg.n_HCO3)
          + static_cast<long double>(gg.n_CO3);

        H = 2.0L * static_cast<long double>(gg.n_H2O)
          + static_cast<long double>(gg.n_Hplus)
          + static_cast<long double>(gg.n_OH)
          + static_cast<long double>(gg.n_HCO3);

        O = static_cast<long double>(gg.n_H2O)
          + 2.0L * static_cast<long double>(gg.n_CO2aq)
          + 3.0L * static_cast<long double>(gg.n_HCO3)
          + 3.0L * static_cast<long double>(gg.n_CO3)
          + static_cast<long double>(gg.n_OH);
    };

    long double Cg{}, Hg{}, Og{};
    element_totals_ld(g, Cg, Hg, Og);
    auto charge = compute_charge(g);

    // 1) Carbono: ajuste em CO2(aq) (espécie majoritária do carbono)
    const long double dC = static_cast<long double>(nCO2_L) - Cg;
    g.n_CO2aq = static_cast<double>(std::max(min_moles_ld,
        static_cast<long double>(g.n_CO2aq) + dC));

    // 2) Oxigênio: ajuste na água líquida (maior reservatório de O)
    element_totals_ld(g, Cg, Hg, Og);
    charge = compute_charge(g);
    const long double dO = O_total - Og;
    g.n_H2O = static_cast<double>(std::max(min_moles_ld,
        static_cast<long double>(g.n_H2O) + dO));

    // 3) Hidrogênio e carga: ajuste conjunto em H+ e OH- para fechar balanços
    element_totals_ld(g, Cg, Hg, Og);
    charge = compute_charge(g);

    const long double hydrogen_residual = H_total - Hg;
    const long double charge_residual   = -charge;

    // Resolve o sistema:
    //   ΔH+ + ΔOH- = residual de H
    //   ΔH+ - ΔOH- = residual de carga
    const long double dHplus = 0.5L * (hydrogen_residual + charge_residual);
    const long double dOH    = 0.5L * (hydrogen_residual - charge_residual);

    g.n_Hplus = static_cast<double>(std::max(min_moles_ld,
        static_cast<long double>(g.n_Hplus) + dHplus));
    g.n_OH    = static_cast<double>(std::max(min_moles_ld,
        static_cast<long double>(g.n_OH) + dOH));

    // Ajuste final usando a mesma aritmética em double do balanço impresso,
    // garantindo residuais numéricos nulos (até o limite de máquina) e mantendo
    // a eletroneutralidade.
    element_totals_ld(g, Cg, Hg, Og);
    charge = compute_charge(g);
    
    const auto carbon_residual = nCO2_L - (g.n_CO2aq + g.n_HCO3 + g.n_CO3);
    g.n_CO2aq = std::max(min_moles, g.n_CO2aq + carbon_residual);

    const auto oxygen_residual = (nH2O_L + 2.0 * nCO2_L)
        - (g.n_H2O + 2.0 * g.n_CO2aq + 3.0 * g.n_HCO3 + 3.0 * g.n_CO3 + g.n_OH);
    g.n_H2O = std::max(min_moles, g.n_H2O + oxygen_residual);

    const auto hydrogen_residual_final = (2.0 * nH2O_L)
        - (2.0 * g.n_H2O + g.n_Hplus + g.n_OH + g.n_HCO3);
    const auto charge_residual_final = -(g.n_Hplus - g.n_OH - g.n_HCO3 - 2.0 * g.n_CO3);

    const auto dHplus_final = 0.5 * (hydrogen_residual_final + charge_residual_final);
    const auto dOH_final    = 0.5 * (hydrogen_residual_final - charge_residual_final);

    g.n_Hplus = std::max(min_moles, g.n_Hplus + dHplus_final);
    g.n_OH    = std::max(min_moles, g.n_OH + dOH_final);

    // Garante limite inferior também para HCO3- e CO3-- após os ajustes finais
    g.n_HCO3  = std::max(min_moles, g.n_HCO3);
    g.n_CO3   = std::max(min_moles, g.n_CO3);

    return g;
}

static inline std::size_t find_species_index(const Vec<String>& species_names,
                                             const String& species_name)
{
  const auto it = std::find(species_names.begin(), species_names.end(), species_name);
  if (it == species_names.end()) return std::numeric_limits<std::size_t>::max();
  return static_cast<std::size_t>(std::distance(species_names.begin(), it));
}

static inline auto expected_liquid_phase_for_solver_species(const String& species_name) -> Phase
{
  if (species_name == "H2O") return Phase::l;
  if (species_name == "CO2") return Phase::aq;
  if (species_name == "H+" || species_name == "OH-" || species_name == "HCO3-"
      || species_name == "CO3-2" || species_name == "Na+")
  {
    return Phase::aq;
  }
  throw std::runtime_error("Fase liquida esperada desconhecida para a especie do solver: " + species_name);
}

static inline auto canonical_species_key_for_alignment(const String& species_token,
                                                       bool require_phase) -> String
{
  const auto parsed = parse_species_token(species_token);
  const auto phase = require_phase ? parsed.phase : expected_liquid_phase_for_solver_species(parsed.original);
  const auto charge = parsed.has_charge ? parsed.charge : 0;
  return format_species_nocaret(parsed.name, charge, phase);
}

static inline double compute_charge_salt(const Vec<String>& species_names,
                                         const Vec<double>& n_liq)
{
  const auto idxH = find_species_index(species_names, "H+");
  const auto idxOH = find_species_index(species_names, "OH-");
  const auto idxHCO3 = find_species_index(species_names, "HCO3-");
  const auto idxCO3 = find_species_index(species_names, "CO3-2");
  const auto idxNa = find_species_index(species_names, "Na+");

  if (idxH == std::numeric_limits<std::size_t>::max()
      || idxOH == std::numeric_limits<std::size_t>::max()
      || idxHCO3 == std::numeric_limits<std::size_t>::max()
      || idxCO3 == std::numeric_limits<std::size_t>::max()
      || idxNa == std::numeric_limits<std::size_t>::max())
  {
    return std::numeric_limits<double>::quiet_NaN();
  }

  return n_liq[idxH] + n_liq[idxNa] - n_liq[idxOH] - n_liq[idxHCO3] - 2.0 * n_liq[idxCO3];
}

static inline double compute_charge_scale_salt(const Vec<String>& species_names,
                                               const Vec<double>& n_liq)
{
  const auto idxH = find_species_index(species_names, "H+");
  const auto idxOH = find_species_index(species_names, "OH-");
  const auto idxHCO3 = find_species_index(species_names, "HCO3-");
  const auto idxCO3 = find_species_index(species_names, "CO3-2");
  const auto idxNa = find_species_index(species_names, "Na+");

  if (idxH == std::numeric_limits<std::size_t>::max()
      || idxOH == std::numeric_limits<std::size_t>::max()
      || idxHCO3 == std::numeric_limits<std::size_t>::max()
      || idxCO3 == std::numeric_limits<std::size_t>::max()
      || idxNa == std::numeric_limits<std::size_t>::max())
  {
    return 1.0;
  }

  return std::abs(n_liq[idxNa]) + std::abs(n_liq[idxH]) + std::abs(n_liq[idxOH])
      + std::abs(n_liq[idxHCO3]) + 2.0 * std::abs(n_liq[idxCO3]);
}

struct CarbonateElementTotals
{
  double C{0.0};
  double H{0.0};
  double O{0.0};
};

struct PhysicalStateCheck
{
  bool ok{true};
  String reason;
  double charge{0.0};
  double max_element_imbalance{0.0};
};

static inline auto compute_carbonate_element_totals_salt(const Vec<double>& n) -> CarbonateElementTotals
{
  CarbonateElementTotals t{};
  if (n.size() > 0) { t.H += 2.0 * n[0]; t.O += n[0]; }
  if (n.size() > 1) { t.C += n[1]; t.O += 2.0 * n[1]; }
  if (n.size() > 2) { t.H += n[2]; }
  if (n.size() > 3) { t.H += n[3]; t.O += n[3]; }
  if (n.size() > 4) { t.C += n[4]; t.H += n[4]; t.O += 3.0 * n[4]; }
  if (n.size() > 5) { t.C += n[5]; t.O += 3.0 * n[5]; }
  return t;
}

static inline auto compute_carbonate_vapor_element_totals_salt(const Vec<String>& species_names_vap,
                                                               const Vec<double>& n_vap) -> CarbonateElementTotals
{
  CarbonateElementTotals t{};
  const auto ncomp = std::min(species_names_vap.size(), n_vap.size());
  for (std::size_t i = 0; i < ncomp; ++i)
  {
    if (species_names_vap[i] == "H2O")
    {
      t.H += 2.0 * n_vap[i];
      t.O += n_vap[i];
    }
    else if (species_names_vap[i] == "CO2")
    {
      t.C += n_vap[i];
      t.O += 2.0 * n_vap[i];
    }
  }
  return t;
}

static inline auto validate_carbonate_liquid_state_salt(
  const Vec<String>& species_names,
  const Vec<double>& n_liq,
  const CarbonateElementTotals& reference_totals,
  double element_tolerance,
  double charge_tolerance) -> PhysicalStateCheck
{
  PhysicalStateCheck check{};
  for (std::size_t i = 0; i < n_liq.size(); ++i)
  {
    if (!std::isfinite(n_liq[i]) || n_liq[i] < 0.0)
    {
      check.ok = false;
      check.reason = "moles nao finitos ou negativos em " + species_names[i];
      return check;
    }
  }

  const auto water_idx = find_species_index(species_names, "H2O");
  if (water_idx == std::numeric_limits<std::size_t>::max() || !(n_liq[water_idx] > 0.0))
  {
    check.ok = false;
    check.reason = "fase liquida sem agua positiva";
    return check;
  }

  const auto totals = compute_carbonate_element_totals_salt(n_liq);
  const auto diff_c = totals.C - reference_totals.C;
  const auto diff_h = totals.H - reference_totals.H;
  const auto diff_o = totals.O - reference_totals.O;
  check.max_element_imbalance = std::max({std::abs(diff_c), std::abs(diff_h), std::abs(diff_o)});
  if (!(check.max_element_imbalance <= element_tolerance))
  {
    check.ok = false;
    std::ostringstream oss;
    oss << "balanco elementar fora da tolerancia: dC=" << diff_c
        << ", dH=" << diff_h << ", dO=" << diff_o;
    check.reason = oss.str();
    return check;
  }

  check.charge = compute_charge_salt(species_names, n_liq);
  if (!std::isfinite(check.charge) || std::abs(check.charge) > charge_tolerance)
  {
    check.ok = false;
    std::ostringstream oss;
    oss << "carga liquida fora da tolerancia: q=" << check.charge
        << ", tol=" << charge_tolerance;
    check.reason = oss.str();
    return check;
  }

  return check;
}

static inline CarbonateInitialGuess
make_initial_carbonate_guesses_salt(double T, double P,
                                    double nH2O_L, double nCO2_L,
                                    double nNa_feed)
{
  constexpr double n_min = 1.e-12;
  constexpr double spectator_min = 1.e-20;
  constexpr double mw_water_kg_per_mol = 0.01801528;
  CarbonateInitialGuess g{};

  nH2O_L = std::max(nH2O_L, n_min);
  nCO2_L = std::max(nCO2_L, 0.0);
  nNa_feed = std::max(nNa_feed, 0.0);

  g.n_H2O = nH2O_L;
  g.n_Na = nNa_feed > 0.0 ? nNa_feed : spectator_min;

  const auto kg_H2O_liq = std::max(nH2O_L * mw_water_kg_per_mol, n_min);
  const auto CT_total_moles = nCO2_L + nNa_feed;
  const auto CT_total_molal = CT_total_moles / kg_H2O_liq;
  const auto mNa = nNa_feed / kg_H2O_liq;

  DVec lnK(3, 0.0);
  compute_lnK(/*nReactions*/3, T, P, lnK);
  const auto K1 = std::exp(lnK[0]);
  const auto K2 = std::exp(lnK[1]);
  const auto Kw = std::exp(lnK[2]);

  const auto carbonate_speciation = [&](double mH,
                                        double& mCO2,
                                        double& mHCO3,
                                        double& mCO3,
                                        double& mOH) -> void
  {
    const auto safe_mH = std::max(mH, 1e-30);
    const auto inv_mH = 1.0 / safe_mH;
    const auto inv_mH2 = inv_mH * inv_mH;
    const auto denominator = 1.0 + K1 * inv_mH + K1 * K2 * inv_mH2;
    const auto inv_denominator = denominator > 0.0 ? 1.0 / denominator : 0.0;

    mCO2 = CT_total_molal * inv_denominator;
    mHCO3 = K1 * inv_mH * mCO2;
    mCO3 = K1 * K2 * inv_mH2 * mCO2;
    mOH = Kw * inv_mH;
  };

  const auto electroneutrality_residual = [&](double mH) -> double
  {
    double mCO2 = 0.0, mHCO3 = 0.0, mCO3 = 0.0, mOH = 0.0;
    carbonate_speciation(mH, mCO2, mHCO3, mCO3, mOH);
    return mH + mNa - mOH - mHCO3 - 2.0 * mCO3;
  };

  auto best_log10_mH = -7.0;
  auto best_abs_residual = std::numeric_limits<double>::infinity();
  auto has_bracket = false;
  constexpr double log10_mH_min = -16.0;
  constexpr double log10_mH_max = 2.0;
  constexpr int scan_points = 360;
  const auto log10_step = (log10_mH_max - log10_mH_min) / static_cast<double>(scan_points);
  auto bracket_lo = log10_mH_min;
  auto bracket_hi = log10_mH_max;
  auto prev_log10_mH = log10_mH_min;
  auto prev_residual = electroneutrality_residual(std::pow(10.0, prev_log10_mH));

  for (int i = 1; i <= scan_points; ++i)
  {
    const auto log10_mH = log10_mH_min + log10_step * static_cast<double>(i);
    const auto mH = std::pow(10.0, log10_mH);
    const auto residual = electroneutrality_residual(mH);
    const auto abs_residual = std::abs(residual);

    if (abs_residual < best_abs_residual)
    {
      best_abs_residual = abs_residual;
      best_log10_mH = log10_mH;
    }

    if (prev_residual == 0.0 || residual == 0.0 || prev_residual * residual < 0.0)
    {
      bracket_lo = prev_log10_mH;
      bracket_hi = log10_mH;
      has_bracket = true;
      break;
    }

    prev_log10_mH = log10_mH;
    prev_residual = residual;
  }

  auto log10_mH = best_log10_mH;
  if (has_bracket)
  {
    auto lo = bracket_lo;
    auto hi = bracket_hi;
    auto f_lo = electroneutrality_residual(std::pow(10.0, lo));

    for (int iter = 0; iter < 120; ++iter)
    {
      log10_mH = 0.5 * (lo + hi);
      const auto mH = std::pow(10.0, log10_mH);
      const auto f_mid = electroneutrality_residual(mH);
      if (std::abs(f_mid) < 1e-14) break;

      if (f_lo * f_mid <= 0.0)
      {
        hi = log10_mH;
      }
      else
      {
        lo = log10_mH;
        f_lo = f_mid;
      }
    }
  }

  const auto mH = std::pow(10.0, log10_mH);
  double mCO2 = 0.0, mHCO3 = 0.0, mCO3 = 0.0, mOH = 0.0;
  carbonate_speciation(mH, mCO2, mHCO3, mCO3, mOH);

  g.n_CO2aq = std::max(n_min, mCO2 * kg_H2O_liq);
  g.n_HCO3 = std::max(n_min, mHCO3 * kg_H2O_liq);
  g.n_CO3 = std::max(n_min, mCO3 * kg_H2O_liq);
  g.n_Hplus = std::max(n_min, mH * kg_H2O_liq);
  g.n_OH = std::max(n_min, mOH * kg_H2O_liq);

  const auto carbon_total_guess = g.n_CO2aq + g.n_HCO3 + g.n_CO3;
  if (carbon_total_guess > 0.0)
  {
    const auto carbon_scale = CT_total_moles / carbon_total_guess;
    g.n_CO2aq *= carbon_scale;
    g.n_HCO3 *= carbon_scale;
    g.n_CO3 *= carbon_scale;
  }

  // Refecha o estado inicial apos aplicar pisos numericos para preservar
  // balancos elementares e eletroneutralidade antes do solver reativo.
  const CarbonateElementTotals reference_totals{
    CT_total_moles,
    2.0 * nH2O_L + nNa_feed,
    nH2O_L + 2.0 * nCO2_L + 3.0 * nNa_feed
  };

  auto guess_totals = compute_carbonate_element_totals_salt(
    Vec<double>{g.n_H2O, g.n_CO2aq, g.n_Hplus, g.n_OH, g.n_HCO3, g.n_CO3, g.n_Na});

  const auto carbon_residual = reference_totals.C - guess_totals.C;
  g.n_CO2aq = std::max(n_min, g.n_CO2aq + carbon_residual);

  guess_totals = compute_carbonate_element_totals_salt(
    Vec<double>{g.n_H2O, g.n_CO2aq, g.n_Hplus, g.n_OH, g.n_HCO3, g.n_CO3, g.n_Na});

  const auto oxygen_residual = reference_totals.O - guess_totals.O;
  g.n_H2O = std::max(n_min, g.n_H2O + oxygen_residual);

  guess_totals = compute_carbonate_element_totals_salt(
    Vec<double>{g.n_H2O, g.n_CO2aq, g.n_Hplus, g.n_OH, g.n_HCO3, g.n_CO3, g.n_Na});

  const auto hydrogen_residual = reference_totals.H - guess_totals.H;
  const auto charge_residual = -compute_charge_salt(
    Vec<String>{"H2O", "CO2", "H+", "OH-", "HCO3-", "CO3-2", "Na+"},
    Vec<double>{g.n_H2O, g.n_CO2aq, g.n_Hplus, g.n_OH, g.n_HCO3, g.n_CO3, g.n_Na});

  const auto dHplus = 0.5 * (hydrogen_residual + charge_residual);
  const auto dOH = 0.5 * (hydrogen_residual - charge_residual);
  g.n_Hplus = std::max(n_min, g.n_Hplus + dHplus);
  g.n_OH = std::max(n_min, g.n_OH + dOH);

  return g;
}

// --- Testes de robustez (somente helpers locais ao main.cpp) ---

enum class CarbonateReactionKind
{
    Unknown,
    K1,
    K2,
    Kw
};

static auto has_species_amount(const Vec<SpeciesAmount>& species,
                               const String& name,
                               Phase phase,
                               int charge,
                               double nu = 1.0) -> bool
{
    return std::any_of(species.begin(), species.end(),
      [&](const SpeciesAmount& sp)
      {
        return sp.name == name
            && sp.phase == phase
            && sp.charge == charge
            && std::abs(sp.nu - nu) < 1e-12;
      });
}

static auto classify_carbonate_reaction(const Reaction& reaction) -> CarbonateReactionKind
{
    const auto& reactants = reaction.reactants;
    const auto& products = reaction.products;

    const bool is_kw =
      reactants.size() == 1 &&
      products.size() == 2 &&
      has_species_amount(reactants, "H2O", Phase::l, 0) &&
      has_species_amount(products, "H", Phase::aq, +1) &&
      has_species_amount(products, "OH", Phase::aq, -1);

    if (is_kw) return CarbonateReactionKind::Kw;

    const bool is_k1 =
      reactants.size() == 2 &&
      products.size() == 2 &&
      has_species_amount(reactants, "CO2", Phase::aq, 0) &&
      has_species_amount(reactants, "H2O", Phase::l, 0) &&
      has_species_amount(products, "HCO3", Phase::aq, -1) &&
      has_species_amount(products, "H", Phase::aq, +1);

    if (is_k1) return CarbonateReactionKind::K1;

    const bool is_k2 =
      reactants.size() == 1 &&
      products.size() == 2 &&
      has_species_amount(reactants, "HCO3", Phase::aq, -1) &&
      has_species_amount(products, "CO3", Phase::aq, -2) &&
      has_species_amount(products, "H", Phase::aq, +1);

    if (is_k2) return CarbonateReactionKind::K2;

    return CarbonateReactionKind::Unknown;
}

// Mapeia cada reação do banco para o lnK correto gerado por compute_lnK(T,P).
// Seu compute_lnK retorna [K1, K2, Kw] nessa ordem (ver comentário no código).
// O banco pode listar em outra ordem (ex.: Kw, K1, K2).
static DVec
assemble_lnK_aligned_to_db(const ReactionSet& rs, double T, double P)
{
    // usa os valores de referência (ordem: K1, K2, Kw)
    DVec lnK_3(3, 0.0);
    compute_lnK(/*nReactions*/3, T, P, lnK_3);

    auto K1 = lnK_3[0];
    auto K2 = lnK_3[1];
    auto Kw = lnK_3[2];

    DVec lnK_db(rs.reactions.size(), 0.0);

    for (auto i = 0; i < rs.reactions.size(); ++i) {
        const auto reaction_kind = classify_carbonate_reaction(rs.reactions[i]);

        if (reaction_kind == CarbonateReactionKind::Kw) lnK_db[i] = Kw;
        else if (reaction_kind == CarbonateReactionKind::K1) lnK_db[i] = K1;
        else if (reaction_kind == CarbonateReactionKind::K2) lnK_db[i] = K2;
        else {
            throw std::runtime_error(
              "Nao reconheci a reacao para alinhar lnK (id=" +
              std::to_string(rs.reactions[i].id) +
              "): " + rs.reactions[i].equation);
        }
    }
    return lnK_db;
}

// Compara duas matrizes nu, retornando max|diff|
static double max_abs_diff(const Vec<DVec>& A,
                           const Vec<DVec>& B)
{
    if (A.size() != B.size() || (A.size() && A[0].size() != B[0].size()))
        return std::numeric_limits<double>::infinity();
    double m = 0.0;
    for (size_t i=0;i<A.size();++i)
        for (size_t j=0;j<A[0].size();++j)
            m = std::max(m, std::abs(A[i][j] - B[i][j]));
    return m;
}

// Executa os testes de robustez do banco + matriz + pipeline lnK→μ̂°
static void run_robustness_tests(std::ostream& os,
                                 const ReactionSet& rs,
                                 double T, double P, bool verbose)
{
    os << "==================== TESTES DE ROBUSTEZ (Banco + Estequiometria + lnK) ====================\n";

    // 1) Espécies automáticas vs colunas da matriz
    auto cols_auto = unique_species_with_charge_phase(rs);        // nomes "NAME^z(phase)"
    auto sys_auto  = build_stoichiometric_matrix(rs, verbose, os); // imprime matriz

    // Reconstroi com colunas explícitas e compara
    auto sys_cols  = build_stoichiometric_matrix(rs, cols_auto, verbose, os);
    double madd = max_abs_diff(sys_auto.nu, sys_cols.nu);
    os << "[CHECK] nu(auto) vs nu(cols_auto): max|diff| = " << std::scientific << madd
       << (madd < 1e-14 ? "  (OK)\n" : "  (ALERTA)\n");

    // 2) Solver SVD sobre A x = C com C=0 só para imprimir valores singulares e norma do resíduo
    {
        DVec C(sys_auto.nu.size(), 0.0);
        os << "\n--- SVD/condicionamento de nu ---\n";
        (void)solve_linear_svd(sys_auto.nu, C, verbose, os); // imprime singulares e ||Ax-C||
    }

    // 3) Pipeline lnK → μ̂° → reconstrução de lnK (validação interna imprime métricas)
    {
        auto lnK_db = assemble_lnK_aligned_to_db(rs, T, P);
        os << "\n--- Pipeline lnK→mu_hat e validacao da reconstrucao ---\n";
        (void)compute_apparent_mu_from_lnK(rs, lnK_db, T, verbose, os);
    }

    os << "===========================================================================================\n\n";
}

int main() {

  enum class SolutionMode
  {
    ReactiveFlashLMA,
    GibbsMinimization
  };

  const auto solution_mode_to_string = [](SolutionMode mode) -> const char*
  {
    switch (mode)
    {
      case SolutionMode::ReactiveFlashLMA: return "ReactiveFlashLMA";
      case SolutionMode::GibbsMinimization: return "GibbsMinimization";
    }
    return "Unknown";
  };

  //verify_water_psat(); // verificar se a função de pressão de saturação da água está correta
  //verify_water_density(); // verificar se a função de densidade da água está correta
  //return 0;

  // ======== Saída SOMENTE em arquivo ========
  const String filename = make_timestamped_filename();
  std::ofstream out(filename, std::ios::out);
  if (!out) return 2;

  // ---------- Cabeçalho com timestamp -------
  std::time_t start_time = std::time(nullptr);
  char ts0[64];
  std::strftime(ts0, sizeof(ts0), "%Y-%m-%d %H:%M:%S", std::localtime(&start_time));
  out << "==================== RELATORIO DE OTIMIZACAO ====================\n";
  out << "Inicio: " << ts0 << "\n";
  out << "=================================================================\n\n";
  out << std::fixed << std::setprecision(10);

  {
    double psat_298 = 0.0, psat_323 = 0.0, psat_373 = 0.0;
    water_psat_bar(298.15, psat_298);
    water_psat_bar(323.15, psat_323);
    water_psat_bar(373.15, psat_373);
    out << "[Sanity] water_psat_bar(298.15 K) = " << psat_298 << " bar\n";
    out << "[Sanity] water_psat_bar(323.15 K) = " << psat_323 << " bar\n";
    out << "[Sanity] water_psat_bar(373.15 K) = " << psat_373 << " bar\n\n";
  }

  // ---- Configurações gerais ----
  auto penalizeObjFunc = false;

  const auto read_env_int = [](const char* name, int default_value) -> int
  {
    const char* raw = std::getenv(name);
    if (raw == nullptr || *raw == '\0') return default_value;
    try
    {
      return std::stoi(raw);
    }
    catch (...)
    {
      return default_value;
    }
  };

  const auto read_env_bool = [](const char* name, bool default_value) -> bool
  {
    const char* raw = std::getenv(name);
    if (raw == nullptr || *raw == '\0') return default_value;
    const String value(raw);
    return value == "1" || value == "true" || value == "TRUE" || value == "yes" || value == "YES";
  };

  const auto read_env_double = [](const char* name, double default_value) -> double
  {
    const char* raw = std::getenv(name);
    if (raw == nullptr || *raw == '\0') return default_value;
    try
    {
      return std::stod(raw);
    }
    catch (...)
    {
      return default_value;
    }
  };

  // Caminhos DB
  auto databasePath = "../../../../../databases/pcsaft/pabsch_et_al.yml";
  auto standardPropsPath = "../../../../../databases/pcsaft/standardProps.yaml";

  // ===== LIQ (não-reativo) =====
  auto waterIdx = 0;
  auto co2Idx = 1;
  Vec<String> species_names_Liq_init{"H2O", "CO2"};     
  auto ncomp_Liq_init = (int)species_names_Liq_init.size();

  Vec<String> changingSigma_Liq_init{"H2O"};
  auto ncompChangingSigma_Liq_init = (int)changingSigma_Liq_init.size();

  Vec<Pair<String,int>> SigmaComponents_Liq_init(ncompChangingSigma_Liq_init);
  getSigmaComponentsPair(ncomp_Liq_init, ncompChangingSigma_Liq_init,
      species_names_Liq_init, changingSigma_Liq_init, SigmaComponents_Liq_init);

  param parameters_Liq_init;                           // <<< pack #1
  parameters_Liq_init.set_elements_size_assoc(ncomp_Liq_init);
  Vec<String> pcsaft_type_Liq_init(ncomp_Liq_init);
  Map<String,PcsaftEOSModel> types_Liq_all{
    {"PCSAFT", PCSAFT}, {"A_PCSAFT", A_PCSAFT}, {"E_PCSAFT", E_PCSAFT}
  };
  read_pcsaft_database(ncomp_Liq_init, species_names_Liq_init,
      databasePath, types_Liq_all, pcsaft_type_Liq_init, parameters_Liq_init);

  // ===== LIQ (reativo) =====   // >>> novo
  auto HplusIdx = 2;
  auto NaIdx = 6;
  Vec<String> species_names_Liq_rxn{
    "H2O", "CO2", "H+", "OH-", "HCO3-", "CO3-2", "Na+"
  };
  auto ncomp_Liq_rxn = (int)species_names_Liq_rxn.size();

  Vec<String> changingSigma_Liq_rxn{"H2O"};  
  auto ncompChangingSigma_Liq_rxn = (int)changingSigma_Liq_rxn.size();

  Vec<Pair<String,int>> SigmaComponents_Liq_rxn(ncompChangingSigma_Liq_rxn);
  getSigmaComponentsPair(ncomp_Liq_rxn, ncompChangingSigma_Liq_rxn,
      species_names_Liq_rxn, changingSigma_Liq_rxn, SigmaComponents_Liq_rxn);

  param parameters_Liq_rxn;                         // <<< pack #2
  parameters_Liq_rxn.set_elements_size_ion(ncomp_Liq_rxn);
  parameters_Liq_rxn.ionic_model = IonicModel::DebyeHuckelBorn;
  Vec<String> pcsaft_type_Liq_rxn(ncomp_Liq_rxn);
  read_pcsaft_database(ncomp_Liq_rxn, species_names_Liq_rxn,
      databasePath, types_Liq_all, pcsaft_type_Liq_rxn, parameters_Liq_rxn);

  // ---- VAP ----
  Vec<String> species_names_Vap{"H2O", "CO2"};
  int ncomp_Vap = species_names_Vap.size();
  Vec<String> changingSigma_Vap {"H2O"};
  auto ncompChangindSigma_Vap = changingSigma_Vap.size();
  Vec<Pair<String,int>> SigmaComponents_Vap(ncompChangindSigma_Vap);
  getSigmaComponentsPair(ncomp_Vap, ncompChangindSigma_Vap, species_names_Vap,
      changingSigma_Vap, SigmaComponents_Vap);

  param parameters_Vap;
  parameters_Vap.set_elements_size_assoc(ncomp_Vap);
  Vec<String> pcsaft_type_Vap(ncomp_Vap);
  Map<String,PcsaftEOSModel> types_Vap{{"PCSAFT", PCSAFT},{"A_PCSAFT", A_PCSAFT},{"E_PCSAFT", E_PCSAFT}};
  read_pcsaft_database(ncomp_Vap, species_names_Vap, databasePath, types_Vap, pcsaft_type_Vap, parameters_Vap);

  const std::vector<double> T_K = {
    308.3, 308.3, 308.3, 308.3, 308.3, 308.3, 308.3, 308.3, 308.3, 308.3,
    308.3, 323.0, 323.0, 323.0, 323.0, 323.0, 323.0, 323.0, 323.0, 323.0,
    353.0, 353.0, 353.0, 353.0, 353.0, 353.0, 353.0, 353.0, 353.0
  };

  const std::vector<double> P_Pa = {
    1.0e6, 1.0e6, 1.0e6, 1.0e6, 4.32e6, 4.32e6, 4.32e6, 1.535e7, 1.535e7, 1.535e7,
    1.535e7, 1.0e6, 1.0e6, 1.0e6, 4.32e6, 4.32e6, 4.32e6, 1.535e7, 1.535e7, 1.535e7,
    1.0e6, 1.0e6, 1.0e6, 4.32e6, 4.32e6, 4.32e6, 1.535e7, 1.535e7, 1.535e7
  };

  const std::vector<double> molalidade_molkg = {
    0.00, 0.01, 0.10, 1.00, 0.01, 0.10, 1.00, 0.00, 0.01, 0.10,
    1.00, 0.01, 0.10, 1.00, 0.01, 0.10, 1.00, 0.01, 0.10, 1.00,
    0.01, 0.10, 1.00, 0.01, 0.10, 1.00, 0.01, 0.10, 1.00
  };

  Vec<double> pH_revi, pH_chute_solver;

  const std::vector<double> pH_exp = {
    3.46, 4.63, 5.77, 6.99, 4.00, 5.36, 6.42, 2.97, 3.82, 5.23,
    6.29, 4.85, 5.90, 7.17, 4.20, 5.49, 6.54, 3.99, 5.35, 6.43,
    5.16, 6.29, 7.56, 4.44, 5.71, 6.93, 4.15, 5.59, 6.68
  };

  const std::vector<double> pH_adv = {
    3.50, 4.30, 5.90, 6.80, 4.06, 5.259, 6.246, 3.00, 3.87, 5.12,
    6.02, 4.90, 5.95, 6.75, 3.20, 5.40, 6.29, 3.10, 5.10, 6.01,
    4.90, 6.00, 6.851, 4.20, 5.59, 6.42, 4.10, 5.19, 6.04
  };

  auto nCases = T_K.size();
  const int case_start_env = std::max(0, read_env_int("CASE_START", 0));
  const int case_count_env = std::max(1, read_env_int("CASE_COUNT", static_cast<int>(nCases)));
  const std::size_t case_begin = std::min<std::size_t>(case_start_env, nCases);
  const std::size_t case_end = std::min<std::size_t>(case_begin + static_cast<std::size_t>(case_count_env), nCases);
  const bool use_numerical_jacobian = read_env_bool("USE_NUMERICAL_JACOBIAN", false);
  const bool compare_jacobians = read_env_bool("COMPARE_JACOBIANS", false);
  const bool enable_thermo_debug = read_env_bool("ENABLE_THERMO_DEBUG", true);
  const int max_outer_iterations_env = std::max(1, read_env_int("MAX_OUTER_ITER", 100));
  const int max_inner_iterations_env = std::max(1, read_env_int("MAX_INNER_ITER", 100));
  const double z_co2_overall_env = std::clamp(read_env_double("Z_CO2_OVERALL", 0.1), 1.e-12, 1.0 - 1.e-12);

  // Verify if sizes are consistent
  if (pH_exp.size() != nCases || pH_adv.size() != nCases) 
  {
    out << "[ERRO] Inconsistent data sizes.\n";
    out.close();
    return 1;
  }

  out << "[Config] CASE_START = " << case_begin << ", CASE_END = " << case_end << "\n";
  out << "[Config] LIQ_RXN_IONIC_MODEL = DebyeHuckelBorn\n";
  out << "[Config] USE_NUMERICAL_JACOBIAN = " << use_numerical_jacobian << "\n";
  out << "[Config] COMPARE_JACOBIANS = " << compare_jacobians << "\n";
  out << "[Config] SOLVER_EXECUTION_MODE = "
      << (compare_jacobians
            ? "compare_full_numerical_vs_analytical"
            : (use_numerical_jacobian ? "solver_only_numerical" : "solver_only_analytical"))
      << "\n";
  out << "[Config] ENABLE_THERMO_DEBUG = " << enable_thermo_debug << "\n";
  out << "[Config] MAX_OUTER_ITER = " << max_outer_iterations_env << "\n";
  out << "[Config] MAX_INNER_ITER = " << max_inner_iterations_env << "\n\n";
  out << "[Config] Z_CO2_OVERALL = " << z_co2_overall_env << "\n\n";
  out << "[Config] CO2 reservoir mode = pure_vapor_fixed_fugacity\n\n";

  ThermoDebugLogData thermo_debug_data;
  thermo_debug_data.os = &out;
  EquilibriumDebugMonitor thermo_debug_monitor;
  thermo_debug_monitor.on_pcsaft_fallback = log_pcsaft_fallback;
  thermo_debug_monitor.user_data = &thermo_debug_data;
  set_equilibrium_debug_monitor(enable_thermo_debug ? &thermo_debug_monitor : nullptr);

  // ===== Escolha do caso(s) =====
  for (std::size_t k = case_begin; k < case_end; ++k)
  {
    thermo_debug_data.case_number = static_cast<int>(k + 1);
    const auto initial_guess_mode = SolutionMode::GibbsMinimization;
    const auto main_solution_mode = SolutionMode::ReactiveFlashLMA;

    // ===== Info gerais / Cabeçalho do caso =====
    const auto T  = T_K[k];
    const auto P  = P_Pa[k];
    const auto m_salt = molalidade_molkg[k];
    out << "Caso " << (k+1) << "\n";
    out << "  T = " << T  << " K\n";
    out << "  P = " << P << " Pa (" << P/1e5 << " bar)\n";

    out << "Componentes (Liq): ";
    for (auto i = 0; i < ncomp_Liq_rxn; ++i) {
      out << species_names_Liq_rxn[i] << (i+1<ncomp_Liq_rxn ? ", " : "\n");
    }
    out << "Componentes (Vap): ";
    for (auto i = 0; i < ncomp_Vap; ++i) {
      out << species_names_Vap[i] << (i+1<ncomp_Vap ? ", " : "\n");
    }
    out << "\n";
    out << "Modo do chute inicial: " << solution_mode_to_string(initial_guess_mode) << "\n";
    out << "Modo do solver principal: " << solution_mode_to_string(main_solution_mode) << "\n\n";

    // Cálculo do ln do coeficiente de fugacidade da água pura
    auto pure_water_ln_fugacity = compute_pure_water_ln_fugacity(
      species_names_Liq_rxn,
      parameters_Liq_rxn,
      T,
      P,
      sigma_function_of_T,
      SigmaComponents_Liq_rxn,
      kij_function_of_T); 

    // Cálculo do ln do coeficiente de fugacidade no limite de diluição infinita  
    auto infinite_dilution_ln_fugacities = compute_infinite_dilution_ln_fugacities(
      species_names_Liq_rxn,
      parameters_Liq_rxn,
      T,
      P,
      sigma_function_of_T,
      SigmaComponents_Liq_rxn,
      kij_function_of_T);          
    const auto pure_co2_vapor_lnphi = local_open_co2::compute_pure_co2_vapor_lnphi(
      species_names_Vap, parameters_Vap, T, P, sigma_function_of_T, SigmaComponents_Vap, kij_function_of_T);

    auto nEquiComp = ncomp_Vap;

    const auto z_CO2_overall = z_co2_overall_env;
    auto z_H2O_overall = 1.0 - z_CO2_overall;
    auto Ntot = 1.0;
    Vec<double> n_total(2*nEquiComp, 0.0);
    auto N_H2O_T = z_H2O_overall * Ntot;
    auto N_CO2_T = z_CO2_overall * Ntot;
    n_total[nEquiComp + 0] = N_H2O_T; // índices "fase vap" guardam N^T
    n_total[nEquiComp + 1] = N_CO2_T;

    Vec<double> G_std_Liq(nEquiComp,0.0), G_std_Vap(nEquiComp,0.0);
    Vec<double> EsteqCoeff_ions{1.0};
    MinimizationData min_data{
      /*penalizeObjFunc*/ false, /*print_log*/ true, /*bestFobj*/ 1e20, /*bestIter*/ 0,
      /*T*/ T, /*P*/ P, /*Pr*/ 1.e5, /*molality*/ m_salt,
      /*EsteqCoeff_ions*/ EsteqCoeff_ions, /*waterIdx*/ 0, /*n_total*/ n_total,
      /*ncomp_Liq*/ ncomp_Liq_init, /*ncomp_Vap*/ ncomp_Vap,
      parameters_Liq_init, parameters_Vap, G_std_Liq, G_std_Vap,
      SigmaComponents_Liq_init, SigmaComponents_Vap,
      species_names_Liq_init,  species_names_Vap,
      sigma_function_of_T, kij_function_of_T,
      /*has_electrolytes*/ true
    };
    min_data.out_filename = filename;

    // ======== Variáveis de decisão ========
    auto nvar = nEquiComp; // H2O^L, CO2^L
    Vec<double> n(nvar, 0.0);
    n[0] = N_H2O_T * 0.99; // chute inicial: quase tudo da água no líquido (99% do total)
    n[1] = N_CO2_T * 0.01; // chute inicial: quase nada do CO2 no líquido (1% do total)

    // bounds (só voláteis)
    Vec<double> lb(nvar, 1.e-12), ub(nvar, 0.0);
    ub[0] = N_H2O_T;
    ub[1] = N_CO2_T;
    Vec<double> ineq_tol{1.e-12}; // tolerância para desigualdades

    // --------------------- OTIMIZAÇÃO GLOBAL ------------------
    nlopt::opt optimizer(nlopt::GN_ORIG_DIRECT_L, nvar); // aceita restrição desigualdade
    optimizer.set_lower_bounds(lb);
    optimizer.set_upper_bounds(ub);
    min_data.print_interval = 100;
    min_data.algo_name = "k" + std::to_string(k) + "_" + optimizer.get_algorithm_name();
    min_data.algo_name = min_data.algo_name.substr(0, 10); // 10 primeiros caracteres
    optimizer.set_min_objective(gibbs_objective_noIons, &min_data);
    //optimizer.add_inequality_mconstraint(xH2O_ge_50pct, &min_data, ineq_tol); // restrição de mínimo 50% H2O na fase líquida
    optimizer.set_maxeval(1000);
    auto tol_abs = 1.e-3;
    optimizer.set_xtol_abs(tol_abs);
    optimizer.set_ftol_abs(tol_abs);

    auto G = 0.0;
    Vec<double> x_liq(ncomp_Liq_init, 0.0), x_vap(ncomp_Vap, 0.0);
    Vec<double> n_vap_calc(ncomp_Vap, 0.0);
    auto n_liq_total = 0.0, n_vap_total = 0.0;

    // Otimização como chute inicial para o flash reativo
    try {
      auto start = std::clock();  
      nlopt::result res = optimizer.optimize(n, G);
      auto duration = (std::clock() - start) / (double) CLOCKS_PER_SEC;

      for (auto i = 0; i < nEquiComp; i++)
        n_vap_calc[i] = n_total[i] + n_total[i + ncomp_Liq_init] - n[i];

      // totais por fase
      for (auto i = 0; i < nEquiComp; ++i) {
        n_liq_total += n[i];
        n_vap_total += n_vap_calc[i];
      }

      // frações
      for (auto i = 0; i < nEquiComp; ++i)
        x_liq[i] = n[i] / n_liq_total;
      for (auto i = 0; i < nEquiComp; ++i)
        x_vap[i] = n_vap_calc[i] / n_vap_total;

      // ===== Relatório Minimização Inicial =====
      out << "==================== Minimização Inicial (apenas voláteis H2O e CO2) ====================\n";
      out << "Algoritmo: " << min_data.algo_name << "\n";
      out << "xtol_abs: " << std::scientific << tol_abs << " | ftol_abs: " << std::scientific << optimizer.get_ftol_abs() << "\n";
      out << "Max eval: " << optimizer.get_maxeval() << " | Num evals: " << optimizer.get_numevals() << "\n";
      out << "Tempo: " << duration << " s\n";
      out << "G: " << std::scientific << G << std::fixed << "\n\n";

      out << "Totais (mol): n_liq = " << n_liq_total << " | n_vap = " << n_vap_total << "\n";
      out << "Frações molares (líquido):\n";
      for (auto i = 0; i < nEquiComp; ++i)
        out << "  x(" << species_names_Liq_init[i] << ") = " << x_liq[i] << "\n";
      out << "Frações molares (vapor):\n";
      for (auto i = 0; i < nEquiComp; ++i)
        out << "  y(" << species_names_Vap[i] << ") = " << x_vap[i] << "\n";
      out << "========================================================\n\n";

      // --------------------- MATRIZ DE COMPARACAO (x, y, μ voláteis, G) ------------------
      // utilitário para calcular μ a partir de composições
      auto compute_mu = [&](Vec<double>& xL, Vec<double>& yV,
                            Vec<double>& muL, Vec<double>& muV)
      {
        Vec<double> dL(ncomp_Liq_init*ncomp_Liq_init,0.0), dV(ncomp_Vap*ncomp_Vap,0.0);
        double nL_=1.0,nV_=1.0;
        calculate_absolute_chemical_potentials(muL,dL,nL_,0,min_data.G_std_Liq,xL,ncomp_Liq_init,
            parameters_Liq_init,T,P,/*Pr*/1.e5,
            sigma_function_of_T,SigmaComponents_Liq_init,
            kij_function_of_T,species_names_Liq_init);
        calculate_absolute_chemical_potentials(muV,dV,nV_,1,min_data.G_std_Vap,yV,ncomp_Vap,
            parameters_Vap,T,P,/*Pr*/1.e5,
            sigma_function_of_T,SigmaComponents_Vap,
            kij_function_of_T,species_names_Vap);
      };

      Vec<double> muL(ncomp_Liq_init), muV(ncomp_Vap);

      compute_mu(x_liq, x_vap, muL, muV);

      auto iH2O = waterIdx, iCO2 = 1;

      // ==================== MATRIZ ALINHADA (x, y, mu voláteis, G) ====================
      out << "==================== COMPARACAO (x, y, mu volateis, G) ====================\n";

      // larguras (ajuste se quiser)
      const int W_TAG = 12;   // "Metodo"
      const int W_NUM = 25;   // todas as colunas numéricas

      auto col_str = [&](std::ostream& os, const String& s, int w, bool left) {
        os << (left ? std::left : std::right)
          << std::setw(w) << std::setfill(' ') << s;
      };

      auto col_num = [&](std::ostream& os, double v, int w) {
        std::ostringstream ss;
        ss.setf(std::ios::scientific);
        ss << std::setprecision(10) << v;
        os << std::right << std::setw(w) << std::setfill(' ') << ss.str();
      };

      // ---- cabeçalho (strings à esquerda para "Metodo", à direita para numéricos)
      col_str(out, "Metodo", W_TAG, /*left=*/true);
      col_str(out, "xL(H2O)", W_NUM, /*left=*/false);
      col_str(out, "xL(CO2)", W_NUM, /*left=*/false);
      col_str(out, "yV(H2O)", W_NUM, /*left=*/false);
      col_str(out, "yV(CO2)", W_NUM, /*left=*/false);
      col_str(out, "muL(H2O)", W_NUM, /*left=*/false);
      col_str(out, "muV(H2O)", W_NUM, /*left=*/false);
      col_str(out, "muL(CO2)", W_NUM, /*left=*/false);
      col_str(out, "muV(CO2)", W_NUM, /*left=*/false);
      col_str(out, "G",        W_NUM, /*left=*/false);
      out << '\n';

      // ---- linha
      auto print_row = [&](const char* tag,
                          const Vec<double>& xL, const Vec<double>& yV,
                          const Vec<double>& muL, const Vec<double>& muV,
                          double Gval)
      {
        col_str(out, tag, W_TAG, /*left=*/true);
        col_num(out, xL[iH2O],        W_NUM);
        col_num(out, xL[iCO2],        W_NUM);
        col_num(out, yV[iH2O],        W_NUM);
        col_num(out, yV[iCO2],        W_NUM);
        col_num(out, muL[iH2O],       W_NUM);
        col_num(out, muV[iH2O],       W_NUM);
        col_num(out, muL[iCO2],       W_NUM);
        col_num(out, muV[iCO2],       W_NUM);
        col_num(out, Gval,            W_NUM);
        out << '\n';
      };

      char alg6[7] = {};
      std::strncpy(alg6, optimizer.get_algorithm_name(), 6);      
      print_row(alg6, x_liq, x_vap, muL, muV, G);
      out << "==========================================================================\n\n";
        

    } catch (const std::exception& e) {
      out << "[WARN] NLOPT falhou na minimizacao inicial: " << e.what() << "\n";
      out << "[WARN] O solver reativo seguira com o chute atualmente disponivel.\n";
    }

    // Início da etapa do solver reativo

    // ===== Chutes para solver reativo (fase líquida com 6 espécies) =====
    auto nH2O_L_guess = n[0];   // H2O(l) do flash inicial
    auto nCO2_L_guess = n[1];   // CO2(l) do flash inicial    

    const auto mass_water_feed_kg = std::max(N_H2O_T, 1.e-16) * 0.01801528;
    const auto nNa_fixed_case = m_salt * mass_water_feed_kg;

    // Totais elementares (mol) do sistema após o flash inicial + alimentação de NaHCO3
    auto C_total = N_CO2_T + nNa_fixed_case;                   // C de CO2 + C de HCO3- do sal
    auto H_total = 2.0 * N_H2O_T + nNa_fixed_case;             // H de H2O + H de HCO3-
    auto O_total = N_H2O_T + 2.0 * N_CO2_T + 3.0*nNa_fixed_case; // O de H2O + CO2 + HCO3-

    auto g = make_initial_carbonate_guesses_salt(T, P, nH2O_L_guess, nCO2_L_guess, nNa_fixed_case);

    // vetor de mols líquidos inicial para o solver reativo (ordem species_names_Liq_rxn)
    Vec<double> n_liq0_rxn(ncomp_Liq_rxn, 0.0);
    n_liq0_rxn[0] = g.n_H2O;
    n_liq0_rxn[1] = g.n_CO2aq;
    n_liq0_rxn[2] = g.n_Hplus;
    n_liq0_rxn[3] = g.n_OH;
    n_liq0_rxn[4] = g.n_HCO3;
    n_liq0_rxn[5] = g.n_CO3;
    n_liq0_rxn[6] = g.n_Na;

    const auto make_liquid_guess_fugacity_safe = [&](Vec<double>& n_guess) -> int
    {
      Vec<double> ln_fug(n_guess.size(), 0.0), dT, dP, dX, dN;
      const auto is_guess_finite = [&](const Vec<double>& trial) -> bool
      {
        try
        {
          local_open_co2::calculate_fugCoeff_from_moles(
            /*flagPhase*/ 0, /*calculate_derivatives*/ true, trial, T, P,
            ln_fug, dT, dP, dX, dN, parameters_Liq_rxn,
            sigma_function_of_T, SigmaComponents_Liq_rxn,
            kij_function_of_T, species_names_Liq_rxn);
          return true;
        }
        catch (const std::exception&)
        {
          return false;
        }
      };

      if (is_guess_finite(n_guess)) return 0;

      constexpr double ionic_scale = 0.5;
      constexpr double min_species_moles = 1e-12;
      for (int attempt = 1; attempt <= 12; ++attempt)
      {
        const auto prev_hplus = n_guess[2];
        const auto prev_oh = n_guess[3];
        const auto prev_hco3 = n_guess[4];
        const auto prev_co3 = n_guess[5];
        const auto prev_na = n_guess[6];

        n_guess[2] = prev_hplus > 0.0 ? std::max(min_species_moles, prev_hplus * ionic_scale) : 0.0;
        n_guess[3] = prev_oh > 0.0 ? std::max(min_species_moles, prev_oh * ionic_scale) : 0.0;
        n_guess[4] = prev_hco3 > 0.0 ? std::max(min_species_moles, prev_hco3 * ionic_scale) : 0.0;
        n_guess[5] = prev_co3 > 0.0 ? std::max(min_species_moles, prev_co3 * ionic_scale) : 0.0;
        n_guess[6] = prev_na > 0.0 ? std::max(min_species_moles, prev_na * ionic_scale) : 0.0;

        // Realoque o carbono removido dos íons para CO2(aq) para manter um chute razoável.
        n_guess[1] += (prev_hco3 - n_guess[4]) + (prev_co3 - n_guess[5]);

        if (is_guess_finite(n_guess)) return attempt;
      }

      return -1;
    };

    const auto initial_guess_regularization_attempts =
      make_liquid_guess_fugacity_safe(n_liq0_rxn);
    if (initial_guess_regularization_attempts > 0)
    {
      out << "[WARN] Chute liquido inicial regularizado para evitar fugacidade nao finita. "
          << "Tentativas = " << initial_guess_regularization_attempts << "\n";
    }
    else if (initial_guess_regularization_attempts < 0)
    {
      out << "[ERRO] Nao foi possivel regularizar o chute liquido inicial do caso "
          << (k + 1) << " para um estado com fugacidades finitas.\n\n";
      out.flush();
      set_equilibrium_debug_monitor(nullptr);
      out.close();
      return 1;
    }

    // Totais elementares do líquido de referência para o chute:
    // flash inicial + alimentação de NaHCO3 representada como Na+ + HCO3-.
    Vec<double> n_liq_flash(ncomp_Liq_rxn, 0.0);
    n_liq_flash[0] = nH2O_L_guess;
    n_liq_flash[1] = nCO2_L_guess;
    n_liq_flash[4] = nNa_fixed_case;
    n_liq_flash[6] = nNa_fixed_case;

    const auto totals_liq_flash = compute_carbonate_element_totals_salt(n_liq_flash);
    const auto totals_make_initial_carbonate_guesses = compute_carbonate_element_totals_salt(n_liq0_rxn);
    const auto initial_element_scale = std::max({std::abs(totals_liq_flash.C),
                                                 std::abs(totals_liq_flash.H),
                                                 std::abs(totals_liq_flash.O), 1.0});
    const auto initial_element_tolerance = 1.e-8 * initial_element_scale;
    const auto initial_charge_tolerance = std::max(1.e-10, 1.e-8 * compute_charge_scale_salt(species_names_Liq_rxn, n_liq0_rxn));
    const auto initial_state_check = validate_carbonate_liquid_state_salt(
      species_names_Liq_rxn, n_liq0_rxn, totals_liq_flash,
      initial_element_tolerance, initial_charge_tolerance);

    out << std::scientific << std::setprecision(16);
    out << "[Balanço] Totais pós-flash inicial (mol):            C = " << C_total
        << ", H = " << H_total << ", O = " << O_total << "\n";
    out << "[Balanço] Totais pós-flash inicial no líquido (mol): C = " << totals_liq_flash.C
        << ", H = " << totals_liq_flash.H << ", O = " << totals_liq_flash.O << "\n";
    out << "[Balanço] Totais após make_initial_carbonate_guesses (mol): C = " << totals_make_initial_carbonate_guesses.C
        << ", H = " << totals_make_initial_carbonate_guesses.H << ", O = " << totals_make_initial_carbonate_guesses.O << "\n";
    out << "[Balanço] Diferença (após make_initial_carbonate_guesses - flash líquido inicial): C = "
        << (totals_make_initial_carbonate_guesses.C - totals_liq_flash.C) << ", H = "
        << (totals_make_initial_carbonate_guesses.H - totals_liq_flash.H) << ", O = "
        << (totals_make_initial_carbonate_guesses.O - totals_liq_flash.O) << "\n\n";    
    if (!initial_state_check.ok)
    {
      out << "[ERRO] Estado liquido inicial rejeitado apos regularizacao: "
          << initial_state_check.reason << "\n";
      out.flush();
      set_equilibrium_debug_monitor(nullptr);
      out.close();
      return 1;
    }

    auto y_vap0 = x_vap;   // vapor do flash inicial → chute do solver reativo
    std::vector<double> n_vap0(x_vap.size(), 0.);
    for (size_t i = 0; i < x_vap.size(); ++i) n_vap0[i] = x_vap[i] * n_vap_total;

    // Imprima chutes iniciais solver reativo
    out << "==================== Chutes Iniciais para o Solver Reativo ====================\n";
    out << "Fase Líquida (mol):\n";
    double pH0 = 0.0;
    auto use_pH_fallback = false;
    try
    {
      local_open_co2::calculate_pH(pH0, T, P, n_liq0_rxn, HplusIdx, waterIdx,
        infinite_dilution_ln_fugacities,
        parameters_Liq_rxn,
        sigma_function_of_T,
        SigmaComponents_Liq_rxn,
        kij_function_of_T,
        species_names_Liq_rxn);
      use_pH_fallback = !std::isfinite(pH0);
    }
    catch (const std::exception& e)
    {
      out << "[WARN] calculate_pH falhou no chute inicial do caso " << (k + 1)
          << ": " << e.what() << "\n";
      use_pH_fallback = true;
    }
    if (use_pH_fallback)
    {
      const auto mass_water_kg = std::max(n_liq0_rxn[waterIdx] * 0.01801528, 1.e-16);
      const auto molality_hplus = std::max(n_liq0_rxn[HplusIdx] / mass_water_kg, 1.e-30);
      pH0 = -std::log10(molality_hplus);
    }
    if (!std::isfinite(pH0))
    {
      out << "[ERRO] pH inicial invalido apos fallback do caso " << (k + 1) << ".\n";
      out.flush();
      set_equilibrium_debug_monitor(nullptr);
      out.close();
      return 1;
    }

    pH_chute_solver.push_back(pH0);

    for (auto i = 0; i < ncomp_Liq_rxn; ++i) {
      out << "  " << species_names_Liq_rxn[i] << " = " << n_liq0_rxn[i] << "\n";
    }
    out << "  pH(chute) ~ " << pH0 << "\n\n";    
    out << "Fase Vapor (mol):\n";
    for (auto i = 0; i < ncomp_Vap; ++i) {
      out << "  " << species_names_Vap[i] << " = " << y_vap0[i]*n_vap_total << "\n";
    }
    out << "===========================================================================\n\n";

    // ---------- Reações e matriz ν ----------
    ReactionSet rs;
    auto reaction_db_path = "WaterCo2Equilibrium.json";
    try { rs = load_reaction_database(reaction_db_path, out, true); }
    catch (const std::exception& e)
    {
      out << "[ERRO] Falha BD reacoes: " << e.what() << "\n";
      out.flush();
      set_equilibrium_debug_monitor(nullptr);
      out.close();
      return 1;
    }
    auto stoich = build_stoichiometric_matrix(rs, true, out);
    const auto& sys = stoich;
    if (sys.nu.empty() || sys.nu[0].empty())
    {
      out << "[ERRO] Matriz estequiometrica com dimensoes nulas.\n";
      out.flush();
      set_equilibrium_debug_monitor(nullptr);
      out.close();
      return 1;
    }

    // teste de robustez da leitura do banco de dados
    //run_robustness_tests(out,rs,T,P,true);

    // Alinhar a matriz estequiométrica à ordem de espécies usada pelo solver
    auto align_stoich_columns = [&](const Vec<String>& solver_order)
    {
      Vec<Vec<double>> aligned(sys.nu.size(), Vec<double>(solver_order.size(), 0.0));
      std::unordered_map<String, std::size_t> stoich_index_by_key;
      stoich_index_by_key.reserve(sys.species.size());
      for (std::size_t j = 0; j < sys.species.size(); ++j)
      {
        stoich_index_by_key.emplace(canonical_species_key_for_alignment(sys.species[j], true), j);
      }

      for (std::size_t rxn = 0; rxn < sys.nu.size(); ++rxn)
      {
        for (std::size_t j = 0; j < solver_order.size(); ++j)
        {
          const auto solver_key = canonical_species_key_for_alignment(solver_order[j], false);
          const auto it = stoich_index_by_key.find(solver_key);
          if (it == stoich_index_by_key.end())
          {
            // Especies espectadoras, como Na+, nao aparecem no banco de reacoes;
            // a contribuicao estequiometrica delas permanece nula.
            continue;
          }
          aligned[rxn][j] = sys.nu[rxn][it->second];
        }
      }

      return aligned;
    };

    auto stoich_matrix_solver_order = align_stoich_columns(species_names_Liq_rxn);

    // Verificar a eletroneutralidade da fase líquida inicial.
    // A base de espécies do solver reativo segue `species_names_Liq_rxn`,
    // enquanto o banco de reações utiliza a ordem retornada por `stoich.species`.
    // `is_electroneutral` faz o alinhamento internamente antes de checar as cargas.
    const auto initial_liquid_charge = compute_charge_salt(species_names_Liq_rxn, n_liq0_rxn);
    const auto initial_charge_scale = compute_charge_scale_salt(species_names_Liq_rxn, n_liq0_rxn);
    const auto tol_ElecNeutrality = std::max(1.e-10, 1.e-8 * initial_charge_scale);
    out << std::scientific << std::setprecision(16);
    out << "[CHECK] Carga líquida inicial (salt) = " << initial_liquid_charge
        << " (tol = " << tol_ElecNeutrality << ").\n\n";

    // Solver reativo multifásico
    // Obtém as constantes de equilíbrio já aprovadas à ordem das respostas
    // lidas do banco de dados para evitar qualquer descasamento de ordem.
    const auto nReactions = sys.nu.size();
    DVec lnK;
    try
    {
      lnK = assemble_lnK_aligned_to_db(rs, T, P);
    }
    catch (const std::exception& e)
    {
      out << "[ERRO] Falha ao alinhar lnK com o banco de reacoes no caso "
          << (k + 1) << ": " << e.what() << "\n\n";
      out.flush();
      set_equilibrium_debug_monitor(nullptr);
      out.close();
      return 1;
    }
    DVec reaction_coordinates (nReactions, 0. ) ;
    auto nliq = n_liq0_rxn;
    auto nvap = n_vap0;
    for (auto& value : nvap) value = 1.e-20;
    
    // Inventário alimentado por espécie na ordem do solver.
    // Este vetor representa apenas a alimentação real do problema, nunca o chute.
    auto nSpecies = species_names_Liq_rxn.size(); // pois água e CO2 se repetem em ambas as fases
    const auto HCO3Idx = find_species_index(species_names_Liq_rxn, "HCO3-");
    const auto invalid_species_index = std::numeric_limits<std::size_t>::max();
    DVec feed_species(nSpecies, 0.0);
    feed_species[waterIdx] = N_H2O_T;
    if (NaIdx >= 0) feed_species[NaIdx] = nNa_fixed_case;
    if (HCO3Idx != invalid_species_index) feed_species[HCO3Idx] = nNa_fixed_case;
    const DVec total_species = feed_species;

    out << "[Feed] Inventario alimentado por especie (mol):\n";
    for (std::size_t i = 0; i < feed_species.size(); ++i)
    {
      out << "  " << species_names_Liq_rxn[i] << " = " << feed_species[i] << "\n";
    }
    out << '\n';

    auto systemSize = nliq.size() + nvap.size() + nReactions;
    DVec variable_residuals(systemSize);
    DVec equation_residuals(systemSize);

    auto max_outer_iterations = max_outer_iterations_env;
    auto max_inner_iterations = max_inner_iterations_env;
    auto tolMultSolver = 1.e-8;

    struct SolverModeRun
    {
      String label;
      bool use_numerical_jacobian{false};
      DVec nliq;
      DVec nvap;
      DVec xliq;
      DVec xvap;
      DVec reaction_coordinates;
      DVec equation_residuals;
      DVec variable_residuals;
      PhaseChemicalEquilibriumResult solver_result{};
      double final_pH{std::numeric_limits<double>::quiet_NaN()};
    };

    const auto nliq_initial = nliq;
    const auto nvap_initial = nvap;
    const auto reaction_coordinates_initial = reaction_coordinates;

    const auto compute_final_pH_for_state = [&](const DVec& nliq_state, double& out_pH,
                                                const char* context_label) -> void
    {
      auto use_pH_fallback_local = false;
      try
      {
        local_open_co2::calculate_pH(out_pH, T, P, nliq_state, HplusIdx, waterIdx,
          infinite_dilution_ln_fugacities,
          parameters_Liq_rxn,
          sigma_function_of_T,
          SigmaComponents_Liq_rxn,
          kij_function_of_T,
          species_names_Liq_rxn);
        use_pH_fallback_local = !std::isfinite(out_pH);
      }
      catch (const std::exception& e)
      {
        out << "[WARN] calculate_pH falhou no estado final (" << context_label
            << ") do caso " << (k + 1) << ": " << e.what() << "\n";
        use_pH_fallback_local = true;
      }
      if (use_pH_fallback_local)
      {
        const auto mass_water_kg = std::max(nliq_state[waterIdx] * 0.01801528, 1.e-16);
        const auto molality_hplus = std::max(nliq_state[HplusIdx] / mass_water_kg, 1.e-30);
        out_pH = -std::log10(molality_hplus);
      }
      if (!std::isfinite(out_pH))
      {
        throw std::runtime_error("pH final invalido apos fallback no modo " + String(context_label));
      }
    };

    const auto run_solver_mode = [&](const char* mode_label, bool solver_uses_numerical_jacobian)
      -> SolverModeRun
    {
      SolverModeRun run{};
      run.label = mode_label;
      run.use_numerical_jacobian = solver_uses_numerical_jacobian;
      run.nliq = nliq_initial;
      run.nvap = nvap_initial;
      run.reaction_coordinates = reaction_coordinates_initial;
      run.xliq.assign(ncomp_Liq_rxn, 0.0);
      run.xvap.assign(ncomp_Vap, 0.0);
      run.equation_residuals.assign(systemSize, 0.0);
      run.variable_residuals.assign(systemSize, 0.0);

      PhaseChemicalEquilibriumOptions solver_options;
      solver_options.use_numerical_jacobian = solver_uses_numerical_jacobian;
      solver_options.compare_jacobians = compare_jacobians;
      solver_options.log_jacobian_comparison = compare_jacobians;
      solver_options.diagnose_initial_jacobian_only = false;

      out << "[SolverMode] Iniciando modo " << run.label
          << " (USE_NUMERICAL_JACOBIAN=" << solver_uses_numerical_jacobian << ")\n";
      out.flush();

      run.solver_result = local_open_co2::solve_water_co2_phase_chemical_equilibrium_open_co2_reservoir(T,P,lnK,
        stoich_matrix_solver_order,run.nliq,run.nvap,run.xliq,run.xvap,run.reaction_coordinates,
        total_species,run.equation_residuals,run.variable_residuals,
        parameters_Liq_rxn,parameters_Vap,SigmaComponents_Liq_rxn,SigmaComponents_Vap,
        sigma_function_of_T,kij_function_of_T,species_names_Liq_rxn,species_names_Vap,
        infinite_dilution_ln_fugacities,pure_water_ln_fugacity,
        co2Idx,waterIdx,pure_co2_vapor_lnphi,max_outer_iterations,max_inner_iterations,tolMultSolver,out,solver_options);

      if (!run.solver_result.converged)
      {
        throw std::runtime_error("solver reativo nao convergiu no modo " + run.label);
      }

      compute_final_pH_for_state(run.nliq, run.final_pH, mode_label);
      return run;
    };

    SolverModeRun primary_run{};
    auto has_secondary_run = false;
    SolverModeRun secondary_run{};
    try
    {
      primary_run = run_solver_mode(use_numerical_jacobian ? "numerico" : "analitico",
        use_numerical_jacobian);
      if (compare_jacobians)
      {
        secondary_run = run_solver_mode(use_numerical_jacobian ? "analitico" : "numerico",
          !use_numerical_jacobian);
        has_secondary_run = true;
      }
    }
    catch (const std::exception& e)
    {
      out << "[ERRO] Solver reativo falhou no caso " << (k + 1) << ": "
          << e.what() << "\n\n";
      out.flush();
      set_equilibrium_debug_monitor(nullptr);
      out.close();
      return 1;
    }

    auto& solverResult = primary_run.solver_result;
    auto& xliqNewton = primary_run.xliq;
    auto& xvapNewton = primary_run.xvap;
    nliq = primary_run.nliq;
    nvap = primary_run.nvap;
    reaction_coordinates = primary_run.reaction_coordinates;
    const auto final_pH = primary_run.final_pH;

    double total_n_liq = 0.0, total_n_vap = 0.0;
    for (double ni : nliq) total_n_liq += ni;
    for (double ni : nvap) total_n_vap += ni;

    Vec<double> final_activities(ncomp_Liq_rxn, 0.0);
    Vec<double> final_dactivities_dn(ncomp_Liq_rxn * ncomp_Liq_rxn, 0.0);
    local_open_co2::compute_liquid_activities(
      final_activities, final_dactivities_dn, species_names_Liq_rxn, nliq,
      /*calculate_derivatives*/ false, pure_water_ln_fugacity,
      infinite_dilution_ln_fugacities, co2Idx, waterIdx, T, P,
      parameters_Liq_rxn, sigma_function_of_T, SigmaComponents_Liq_rxn,
      kij_function_of_T);
    const auto water_mass_final_kg = std::max(nliq[waterIdx] * 0.01801528, 1.e-30);
    const auto co2_molality_final = nliq[co2Idx] / water_mass_final_kg;
    const auto co2_liq_mole_fraction_final =
      total_n_liq > 0.0 ? nliq[co2Idx] / total_n_liq : std::numeric_limits<double>::quiet_NaN();
    const auto co2_vap_mole_fraction_final =
      total_n_vap > 0.0 ? nvap[co2Idx] / total_n_vap : std::numeric_limits<double>::quiet_NaN();

    const auto print_molality_activity_diagnostics =
      [&](const char* label, std::size_t idx) -> void
    {
      if (idx >= nliq.size() || idx >= final_activities.size()) return;

      const auto molality = nliq[idx] / water_mass_final_kg;
      const auto activity = final_activities[idx];
      const auto gamma_m =
        molality > 0.0 ? activity / molality : std::numeric_limits<double>::quiet_NaN();

      out << "  " << label
          << ": molality = " << molality
          << ", activity = " << activity
          << ", gamma_m = " << gamma_m << "\n";
    };

    out << "\n==================== Resultados Finais do Solver Reativo ====================\n";
    out << std::scientific << std::setprecision(12);
    out << "Convergencia: " << (solverResult.converged ? "Sim" : "Nao") << "\n";
    out << "Iteracoes externas de Newton: " << solverResult.outer_iterations << "\n";
    out << "Norma das variaveis independentes: " << solverResult.variable_norm << "\n";
    out << "Norma das equacoes: " << solverResult.equation_norm << "\n";
    out << "Carga liquida no solver: " << solverResult.liquid_charge << "\n";
    if (compare_jacobians)
    {
      out << "Jacobiano max abs diff (analitico vs numerico): " << solverResult.jacobian_max_abs_diff << "\n";
      out << "Jacobiano max rel diff (analitico vs numerico): " << solverResult.jacobian_max_rel_diff << "\n";
      out << "Jacobiano max abs posicao (linha,coluna): (" << solverResult.jacobian_max_abs_row
          << ", " << solverResult.jacobian_max_abs_col << ")\n";
      out << "Jacobiano max abs labels (equacao,variavel): (" << solverResult.jacobian_max_abs_equation_label
          << ", " << solverResult.jacobian_max_abs_variable_label << ")\n";
      out << "Jacobiano max abs valores (analitico,numerico): (" << solverResult.jacobian_max_abs_analytic
          << ", " << solverResult.jacobian_max_abs_numerical << ")\n";
      out << "Jacobiano entradas pequenas ignoradas no rel diff: "
          << solverResult.jacobian_tiny_entries_ignored_for_rel << "\n";
      if (solverResult.jacobian_max_rel_row != std::numeric_limits<std::size_t>::max())
      {
        out << "Jacobiano max rel posicao (linha,coluna): (" << solverResult.jacobian_max_rel_row
            << ", " << solverResult.jacobian_max_rel_col << ")\n";
        out << "Jacobiano max rel labels (equacao,variavel): (" << solverResult.jacobian_max_rel_equation_label
            << ", " << solverResult.jacobian_max_rel_variable_label << ")\n";
        out << "Jacobiano max rel valores (analitico,numerico): (" << solverResult.jacobian_max_rel_analytic
            << ", " << solverResult.jacobian_max_rel_numerical << ")\n";
      }
    }
    out << "Moles totais: " << (total_n_liq + total_n_vap) << "\n";
    out << "Moles totais fase liquida: " << total_n_liq << "\n";
    out << "Moles totais fase vapor:   " << total_n_vap << "\n";
    out << "Moles por especie:\n";
    out << "\tLíquido:\n";
    for (auto i = 0; i < ncomp_Liq_rxn; ++i) {
      out << "\t" << species_names_Liq_rxn[i] << " = " << nliq[i] << "\n";
    }
    out << "\tpH final: " << final_pH << "\n";
    out << "\tVapor:\n";
    for (auto i = 0; i < ncomp_Vap; ++i) {
      out << "\t" << species_names_Vap[i] << " = " << nvap[i] << "\n";
    }
    out << "Frações molares por especie:\n";
    out << "\tLíquido:\n";
    for (auto i = 0; i < ncomp_Liq_rxn; ++i) {
      out << "\t" << species_names_Liq_rxn[i] << " = " << xliqNewton[i] << "\n";
    }
    out << "\tVapor:\n";
    for (auto i = 0; i < ncomp_Vap; ++i) {
      out << "\t" << species_names_Vap[i] << " = " << xvapNewton[i] << "\n";
    }
    out << "Diagnostico de atividade molal (estado final):\n";
    print_molality_activity_diagnostics("H+", static_cast<std::size_t>(HplusIdx));
    print_molality_activity_diagnostics("HCO3-", find_species_index(species_names_Liq_rxn, "HCO3-"));
    print_molality_activity_diagnostics("CO2", static_cast<std::size_t>(co2Idx));
    out << "Diagnostico do estado fisico de CO2 (estado final):\n";
    out << "  m_CO2_liq = " << co2_molality_final << " mol/kg_H2O\n";
    out << "  x_CO2_liq = " << co2_liq_mole_fraction_final << "\n";
    out << "  y_CO2_vap = " << co2_vap_mole_fraction_final << "\n";
    out << "===========================================================================\n";

    out << "\n===== Teste de Conservação do número de átomos e eletroneutralidade da solução líquida =====\n";
    // Balanço elementar total (líquido + vapor)
    const auto totals_liq_final = compute_carbonate_element_totals_salt(nliq);
    const auto totals_vap_final = compute_carbonate_vapor_element_totals_salt(species_names_Vap, nvap);
    const CarbonateElementTotals totals_system_final{
      totals_liq_final.C + totals_vap_final.C,
      totals_liq_final.H + totals_vap_final.H,
      totals_liq_final.O + totals_vap_final.O
    };
    const auto final_charge_tolerance = std::max(1.e-10, 1.e-8 * compute_charge_scale_salt(species_names_Liq_rxn, nliq));
    const auto final_state_check = validate_carbonate_liquid_state_salt(
      species_names_Liq_rxn, nliq, totals_liq_final,
      initial_element_tolerance, final_charge_tolerance);
    if (!final_state_check.ok)
    {
      out << "[ERRO] Estado final rejeitado por inconsistencia fisica: "
          << final_state_check.reason << "\n";
      out.flush();
      set_equilibrium_debug_monitor(nullptr);
      out.close();
      return 1;
    }
    const auto final_diff_c = totals_system_final.C - C_total;
    const auto final_diff_h = totals_system_final.H - H_total;
    const auto final_diff_o = totals_system_final.O - O_total;
    const auto final_hydrogen_tolerance = 1.e-8 * std::max(std::abs(H_total), 1.0);
    if (!(std::abs(final_diff_h) <= final_hydrogen_tolerance))
    {
      out << "[ERRO] Estado final rejeitado por inconsistencia fisica: balanco total de H fora da tolerancia: dH="
          << final_diff_h << "\n";
      out.flush();
      set_equilibrium_debug_monitor(nullptr);
      out.close();
      return 1;
    }

    out << "[Conservação] Totais finais (mol):            C = " << totals_system_final.C
        << ", H = " << totals_system_final.H << ", O = " << totals_system_final.O << "\n";
    out << "[Conservação] Sistema aberto ao CO2: balanços globais de C e O nao sao impostos.\n";
    out << "[Conservação] Diferença (final - inicial) apenas para H: H = "
        << (totals_system_final.H - H_total) << "\n";

    // Eletroneutralidade final da fase líquida
    const auto final_liquid_charge = compute_charge_salt(species_names_Liq_rxn, nliq);
    const auto final_charge_scale = compute_charge_scale_salt(species_names_Liq_rxn, nliq);
    const auto tol_ElecNeutrality_final = std::max(1.e-10, 1.e-8 * final_charge_scale);
    if (std::abs(final_liquid_charge) > tol_ElecNeutrality_final)
      out << "[ELETRONEUTRALIDADE] FALHOU: carga líquida (salt) = "
          << final_liquid_charge << " (tol = " << tol_ElecNeutrality_final << ").\n";
    else
      out << "[ELETRONEUTRALIDADE] OK: carga líquida (salt) = "
          << final_liquid_charge << " (tol = " << tol_ElecNeutrality_final << ").\n";
    out << "============================================================================================\n\n";

    const auto thermo_consistency = thermodynamic_consistency_check(
      T, P, lnK, stoich_matrix_solver_order, nliq, nvap,
      parameters_Liq_rxn, parameters_Vap, SigmaComponents_Liq_rxn,
      SigmaComponents_Vap, sigma_function_of_T, kij_function_of_T,
      species_names_Liq_rxn, species_names_Vap,
      infinite_dilution_ln_fugacities, pure_water_ln_fugacity,
      co2Idx, waterIdx);

    out << "===== Teste de Consistência Termodinâmica =====\n";
    out << "lnQ - lnK por reação:\n";
    for (std::size_t rxn = 0; rxn < thermo_consistency.lnQ_minus_lnK.size(); ++rxn)
    {
      out << "\tReação " << (rxn + 1) << ": "
          << thermo_consistency.lnQ_minus_lnK[rxn] << "\n";
    }
    out << "ln(fug_Liq/fug_Vap) para H2O: "
        << thermo_consistency.water_ln_fugacity_ratio << "\n";
    out << "ln(fug_Liq/fug_Vap) para CO2: "
        << thermo_consistency.co2_ln_fugacity_ratio << "\n";
    out << "================================================\n\n";

    out << "==================== Comparação entre pH's ==================\n";
    out << "pH experimental:       " << pH_exp[k] << "\n";
    out << "pH ePC-SAFT advanced:  " << pH_adv[k] << "\n";
    out << "pH inicial (chute):   " << pH0 << "\n";
    out << "pH ePC-SAFT flash reativo (revised):  " << final_pH << "\n";
    out << "=============================================================\n\n";

    if (has_secondary_run)
    {
      const auto max_component_abs_diff = [&](const DVec& lhs, const DVec& rhs,
                                              const Vec<String>& names) -> Pair<String, double>
      {
        auto best_name = String{};
        auto best_diff = 0.0;
        for (std::size_t idx = 0; idx < std::min(lhs.size(), rhs.size()); ++idx)
        {
          const auto diff = std::abs(lhs[idx] - rhs[idx]);
          if (diff >= best_diff)
          {
            best_diff = diff;
            best_name = names[idx];
          }
        }
        return {best_name, best_diff};
      };

      const auto max_liq_diff = max_component_abs_diff(primary_run.nliq, secondary_run.nliq, species_names_Liq_rxn);
      const auto max_vap_diff = max_component_abs_diff(primary_run.nvap, secondary_run.nvap, species_names_Vap);

      out << "==================== Comparacao Modo Numerico vs Analitico ==================\n";
      out << "Modo principal: " << primary_run.label << "\n";
      out << "Modo comparado: " << secondary_run.label << "\n";
      out << "pH final (principal): " << primary_run.final_pH << "\n";
      out << "pH final (comparado): " << secondary_run.final_pH << "\n";
      out << "Abs diff pH final: " << std::abs(primary_run.final_pH - secondary_run.final_pH) << "\n";
      out << "Norma eq final (principal): " << primary_run.solver_result.equation_norm << "\n";
      out << "Norma eq final (comparado): " << secondary_run.solver_result.equation_norm << "\n";
      out << "Norma vars final (principal): " << primary_run.solver_result.variable_norm << "\n";
      out << "Norma vars final (comparado): " << secondary_run.solver_result.variable_norm << "\n";
      out << "Maior abs diff em moles liquidos: " << max_liq_diff.first
          << " = " << max_liq_diff.second << "\n";
      out << "Maior abs diff em moles vapor: " << max_vap_diff.first
          << " = " << max_vap_diff.second << "\n";
      out << "=========================================================================\n\n";
    }
    pH_revi.push_back(final_pH);

    // ---------- Rodapé ----------
    std::time_t now = std::time(nullptr);
    char ts[64];
    std::strftime(ts, sizeof(ts), "%Y-%m-%d %H:%M:%S", std::localtime(&now));
    out << "\n==================== FIM DO RELATORIO ====================\n";
    out << "Termino: " << ts << "\n";
    out << "Elapsed Time: " << (now - start_time) << " s\n";
    out << "==========================================================\n\n";

  }

  // Comparação final de todos os pH's
  out << "==================== COMPARAÇÃO FINAL DE TODOS OS pH's ====================\n";
  out << std::fixed << std::setprecision(6);
  out << "Caso\tT(K)\t\t\t\tP(bar)\t\tpH_exp\t\tpH_chute_solver\tpH_ePC-SAFT_adv\tpH_ePC-SAFT_revi\tErro_relativo\n";
  for (auto k = 0; k < pH_revi.size(); ++k) 
  {
    auto rel_err = std::fabs(1.0 - pH_revi[k] / pH_adv[k]);    
    out << (k+1) << "\t\t\t" << T_K[k] << "\t" << (P_Pa[k] / 1.0e5) << "\t"
        << pH_exp[k] << "\t" << pH_chute_solver[k] << "\t\t\t\t"
        << pH_adv[k] << "\t\t\t\t" << pH_revi[k] << "\t\t\t\t\t" << rel_err << "\n";
  }
  out << "==========================================================================\n";

  set_equilibrium_debug_monitor(nullptr);
  out.close();
  return 0;  
}
