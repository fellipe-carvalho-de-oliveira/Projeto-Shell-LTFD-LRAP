#include "../../../../../PCSAFT/PCSAFT.hpp"
#include "../../../../../databases/pcsaft/reading.hpp"
#include "../../../../../Utilities/equilibrium/equilibrium.hpp"
#include "../../../../../Utilities/equilibrium/reaction.hpp"

namespace
{
constexpr auto kij_reference_temperature_K = 298.15;

// This helper builds a timestamp suffix so each report and log file records when that execution was produced.
auto build_run_timestamp_suffix() -> String
{
  const auto now = std::time(nullptr);
  const auto local_time = *std::localtime(&now);
  std::ostringstream suffix;
  suffix << std::put_time(&local_time, "%Y-%m-%d_%H-%M-%S");
  return suffix.str();
}

struct PhysicalSplitGuess
{
  Vec<double> n_aq;
  Vec<double> n_org;
};

struct NeutralLLEInitializationResult
{
  PhysicalSplitGuess split;
  Vec<double> K_distribution;
  double beta_org{0.0};
  int iterations{0};
};

struct AqueousActivityReferences
{
  double lnphi_pure_water{std::numeric_limits<double>::quiet_NaN()};
  Vec<double> infinite_dilution_ln_fugacity;
};

struct AqueousReactiveState
{
  Vec<double> n_aq;
  Vec<double> activities;
  Vec<double> lnQ_minus_lnK;
  double pH{std::numeric_limits<double>::quiet_NaN()};
  double hplus_activity{std::numeric_limits<double>::quiet_NaN()};
  double hplus_molality{std::numeric_limits<double>::quiet_NaN()};
  double gamma_m_hplus{std::numeric_limits<double>::quiet_NaN()};
  int iterations{0};
};

struct AqueousReactiveEvaluation
{
  AqueousReactiveState state;
  Vec<double> dlnQ_minus_lnK_dxi;
};

struct CoupledReactiveLLEResult
{
  NeutralLLEInitializationResult neutral_lle;
  AqueousReactiveState aqueous_state;
  int outer_iterations{0};
};

struct AceticAcidComparisonPoint
{
  double x_hac_aq{std::numeric_limits<double>::quiet_NaN()};
  double x_hac_org{std::numeric_limits<double>::quiet_NaN()};
  double Kaq_org{std::numeric_limits<double>::quiet_NaN()};
  double pH{std::numeric_limits<double>::quiet_NaN()};
  Vec<double> feed_moles;
};

struct AceticAcidComparisonSolve
{
  AceticAcidComparisonPoint point;
  CoupledReactiveLLEResult coupled;
};

struct TieLineExperimentalPoint
{
  int id{0};
  double pH_exp{std::numeric_limits<double>::quiet_NaN()};
  double m_hac_aq{std::numeric_limits<double>::quiet_NaN()};
  double m_toluene_aq{std::numeric_limits<double>::quiet_NaN()};
  double x_hac_aq_exp{std::numeric_limits<double>::quiet_NaN()};
  double m_hac_org{std::numeric_limits<double>::quiet_NaN()};
  double m_water_org{std::numeric_limits<double>::quiet_NaN()};
  double m_toa_org{std::numeric_limits<double>::quiet_NaN()};
  double x_hac_org_exp{std::numeric_limits<double>::quiet_NaN()};
  double Kaq_org_exp{std::numeric_limits<double>::quiet_NaN()};
  double Kaq_org_adv{std::numeric_limits<double>::quiet_NaN()};
  double pH_adv{std::numeric_limits<double>::quiet_NaN()};
};

struct TieLineValidationResult
{
  int id{0};
  double pH_exp{std::numeric_limits<double>::quiet_NaN()};
  double pH_model{std::numeric_limits<double>::quiet_NaN()};
  double Kaq_org_exp{std::numeric_limits<double>::quiet_NaN()};
  double Kaq_org_model{std::numeric_limits<double>::quiet_NaN()};
  double x_hac_aq_model{std::numeric_limits<double>::quiet_NaN()};
  double x_hac_org_model{std::numeric_limits<double>::quiet_NaN()};
  double residual_kw{std::numeric_limits<double>::quiet_NaN()};
  double residual_ka{std::numeric_limits<double>::quiet_NaN()};
  double iso_residual_h2o{std::numeric_limits<double>::quiet_NaN()};
  double iso_residual_toluene{std::numeric_limits<double>::quiet_NaN()};
  double iso_residual_hac{std::numeric_limits<double>::quiet_NaN()};
  double max_isofugacity_residual{std::numeric_limits<double>::quiet_NaN()};
};

enum class AqueousJacobianMode
{
  analytic,
  numeric_diagnostic
};

struct AqueousReactiveOptions
{
  AqueousJacobianMode jacobian_mode{AqueousJacobianMode::analytic};
};

// This forward declaration keeps the report-layout helpers available before the numerical table printer is defined.
auto write_variable_guide(std::ostream& os) -> void;

// This helper derives the proton diagnostics directly from the aqueous activities already computed in the rational molality reference state.
auto update_hplus_diagnostics_from_activities(AqueousReactiveState& state,
                                              std::size_t idx_h2o,
                                              std::size_t idx_hplus) -> void
{
  const auto water_mass_kg = state.n_aq[idx_h2o] * 0.01801528;
  if (!(water_mass_kg > 0.0))
  {
    throw std::runtime_error("Non-positive water mass while updating aqueous proton diagnostics.");
  }

  state.hplus_molality = state.n_aq[idx_hplus] / water_mass_kg;
  state.hplus_activity = std::max(state.activities[idx_hplus], 1.0e-30);
  state.gamma_m_hplus = state.hplus_activity / std::max(state.hplus_molality, 1.0e-30);
  state.pH = -std::log10(state.hplus_activity);
}

// This helper keeps the PC-SAFT model lookup consistent with the existing database reader.
auto build_pcsaft_type_map() -> Map<String, PcsaftEOSModel>
{
  return {
    {"PCSAFT", PCSAFT},
    {"A_PCSAFT", A_PCSAFT},
    {"E_PCSAFT", E_PCSAFT}
  };
}

// This helper converts a constant pKa into the natural-log equilibrium constant used by the solver.
auto lnK_from_constant_pKa(double pKa) -> double
{
  return -pKa * std::log(10.0);
}

// This helper formats the Jacobian mode so the selected implementation path is explicit in the example output.
auto to_string(AqueousJacobianMode mode) -> const char*
{
  switch (mode)
  {
    case AqueousJacobianMode::analytic: return "analytic";
    case AqueousJacobianMode::numeric_diagnostic: return "numeric_diagnostic";
  }

  return "unknown";
}

// This helper reproduces the IAPWS-IF97 liquid-water density used by the existing aqueous-reference examples so Kw(T,P) stays on the same basis.
auto water_density_gcm3(double T, double P, double& rho) -> void
{
  static double IW[34] = {
    0, 0, 0, 0, 0, 0, 0, 0,
    1, 1, 1, 1, 1, 1,
    2, 2, 2, 2, 2,
    3, 3, 3,
    4, 4, 4,
    5,
    8, 8,
    21, 23, 29, 30, 31, 32
  };

  static double JW[34] = {
    -2, -1, 0, 1, 2, 3, 4, 5,
    -9, -7, -1, 0, 1, 3,
    -3, 0, 1, 3, 17,
    -4, 0, 6,
    -5, -2, 10,
    -8,
    -11, -6,
    -29, -31, -38, -39, -40, -41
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

  const auto p_MPa = P * 1.0e-6;
  const auto pi = p_MPa / 16.53;
  const auto tau = 1386.0 / T;

  auto gamma_pi = 0.0;
  for (auto i = 0; i < 34; ++i)
  {
    if (IW[i] == 0.0)
    {
      continue;
    }

    gamma_pi += -nW[i] * IW[i]
      * std::pow(7.1 - pi, IW[i] - 1.0)
      * std::pow(tau - 1.222, JW[i]);
  }

  static constexpr double R_univ = 8.31446261815324;
  static constexpr double M_H2O = 0.018015268;
  const auto R_spec = R_univ / M_H2O;
  const auto v_m3kg = (R_spec * T / P) * (pi * gamma_pi);
  rho = (1.0 / v_m3kg) / 1000.0;
}

// This helper reproduces the Kw correlation already used in the water+CO2 reference cases so the aqueous closure stays consistent across implementations.
auto compute_lnKw_water(double T, double P) -> double
{
  double density_water_gcm3{0.0};
  water_density_gcm3(T, P, density_water_gcm3);
  density_water_gcm3 = std::max(density_water_gcm3, 1.0e-12);

  const auto invT = 1.0 / T;
  const auto invT2 = invT * invT;
  const auto invT3 = invT2 * invT;

  const auto log10_Kw = -4.098
    + (-3245.2) * invT
    + 2.2362e5 * invT2
    + (-3.984e7) * invT3
    + (13.957 + (-1262.3) * invT + 8.5641e5 * invT2) * std::log10(density_water_gcm3);

  return std::log(10.0) * log10_Kw;
}

// This helper maps the reaction order from the JSON file to the lnK values required by the aqueous reactive closure.
auto build_reaction_lnK(const ReactionSet& reaction_set,
                        double T,
                        double P,
                        double lnKa_acetic) -> Vec<double>
{
  Vec<double> lnK(reaction_set.reactions.size(), 0.0);
  const auto lnKw = compute_lnKw_water(T, P);

  for (auto i = std::size_t{0}; i < reaction_set.reactions.size(); ++i)
  {
    const auto& equation = reaction_set.reactions[i].equation;
    const auto is_kw = equation.find("H2O") != String::npos
      && equation.find("OH-") != String::npos;
    const auto is_ka = equation.find("HAc") != String::npos
      && equation.find("Ac-") != String::npos;

    if (is_kw)
    {
      lnK[i] = lnKw;
      continue;
    }

    if (is_ka)
    {
      lnK[i] = lnKa_acetic;
      continue;
    }

    throw std::runtime_error("Reaction without lnK mapping in water_toluene_acetic_acid: " + std::string(equation));
  }

  return lnK;
}

// This helper encodes the Ascani 2022 binary-interaction rules for the water-toluene-acetic-acid system.
auto kij_water_toluene_acetic_acid(double T,
                                   const Vec<String>& components,
                                   Vec<double>& kij,
                                   Vec<double>& kijT,
                                   Vec<double>& kijTT,
                                   int n) -> void
{
  kij.assign(static_cast<std::size_t>(n * n), 0.0);
  kijT.assign(static_cast<std::size_t>(n * n), 0.0);
  kijTT.assign(static_cast<std::size_t>(n * n), 0.0);

  const auto idx = [n](int i, int j) -> std::size_t
  {
    return static_cast<std::size_t>(j + i * n);
  };

  const auto is_ion = [](const String& name) -> bool
  {
    return name == "H+" || name == "OH-" || name == "Ac-";
  };

  const auto set_pair = [&](int i, int j, double kij_value, double kij_T_value)
  {
    kij[idx(i, j)] = kij_value;
    kij[idx(j, i)] = kij_value;
    kijT[idx(i, j)] = kij_T_value;
    kijT[idx(j, i)] = kij_T_value;
  };

  for (auto i = 0; i < n; ++i)
  {
    for (auto j = i + 1; j < n; ++j)
    {
      const auto& ci = components[static_cast<std::size_t>(i)];
      const auto& cj = components[static_cast<std::size_t>(j)];

      // This block applies the stage-1 modeling rule that all pairs involving ions use zero binary interaction parameters.
      if (is_ion(ci) || is_ion(cj))
      {
        continue;
      }

      // This block applies the temperature-dependent water-toluene interaction from Table 3 of the SI using the framework convention kij(T) = kij,a + kij,T * (T - 298.15 K).
      if ((ci == "H2O" && cj == "Toluene") || (ci == "Toluene" && cj == "H2O"))
      {
        set_pair(i, j, 0.02100 + 0.000726 * (T - kij_reference_temperature_K), 0.000726);
        continue;
      }

      // This block applies the constant water-acetic-acid interaction from Table 3 of the SI.
      if ((ci == "H2O" && cj == "AceticAcid") || (ci == "AceticAcid" && cj == "H2O"))
      {
        set_pair(i, j, -0.12470, 0.0);
        continue;
      }

      // This block applies the fitted toluene-acetic-acid interaction reported by Ascani for the partitioning data.
      if ((ci == "Toluene" && cj == "AceticAcid") || (ci == "AceticAcid" && cj == "Toluene"))
      {
        set_pair(i, j, -0.08317, 0.0);
        continue;
      }
    }
  }
}

// This helper strips leading and trailing whitespace so the fixed-format YAML file can be parsed with a lightweight reader.
auto trim_copy(const String& text) -> String
{
  const auto first = text.find_first_not_of(" \t\r\n");
  if (first == String::npos)
  {
    return {};
  }

  const auto last = text.find_last_not_of(" \t\r\n");
  return text.substr(first, last - first + 1);
}

// This helper parses scalar values from the handcrafted validation YAML used by the example.
auto parse_yaml_scalar(const String& line, const char* key) -> std::optional<String>
{
  const String prefix = String(key) + ":";
  if (!line.starts_with(prefix))
  {
    return std::nullopt;
  }

  auto value = trim_copy(line.substr(prefix.size()));
  if (!value.empty() && (value.front() == '"' || value.front() == '\''))
  {
    value = value.substr(1, value.size() - 2);
  }
  return value;
}

// This helper loads the fixed-format tie-line validation dataset without introducing an external YAML dependency.
auto load_tieline_validation_points(const String& path) -> Vec<TieLineExperimentalPoint>
{
  std::ifstream stream(path);
  if (!stream)
  {
    throw std::runtime_error("Could not open tie-line validation file: " + std::string(path));
  }

  enum class Section
  {
    none,
    aqueous,
    organic,
    derived
  };

  Vec<TieLineExperimentalPoint> points;
  TieLineExperimentalPoint current;
  auto have_current = false;
  auto section = Section::none;
  String line;

  // This block scans the compact YAML file line-by-line and maps only the fields needed by the tie-line validator.
  while (std::getline(stream, line))
  {
    const auto trimmed = trim_copy(line);
    if (trimmed.empty() || trimmed.starts_with("#"))
    {
      continue;
    }

    if (trimmed.starts_with("- id:"))
    {
      if (have_current)
      {
        points.push_back(current);
      }
      current = TieLineExperimentalPoint{};
      current.id = std::stoi(trim_copy(trimmed.substr(String("- id:").size())));
      have_current = true;
      section = Section::none;
      continue;
    }

    if (!have_current)
    {
      continue;
    }

    if (trimmed == "aqueous:")
    {
      section = Section::aqueous;
      continue;
    }
    if (trimmed == "organic:")
    {
      section = Section::organic;
      continue;
    }
    if (trimmed == "derived:")
    {
      section = Section::derived;
      continue;
    }

    if (section == Section::aqueous)
    {
      if (const auto value = parse_yaml_scalar(trimmed, "pH_exp")) current.pH_exp = std::stod(*value);
      else if (const auto value = parse_yaml_scalar(trimmed, "m_hac_mol_per_kg_water")) current.m_hac_aq = std::stod(*value);
      else if (const auto value = parse_yaml_scalar(trimmed, "m_toluene_mol_per_kg_water")) current.m_toluene_aq = std::stod(*value);
      else if (const auto value = parse_yaml_scalar(trimmed, "x_hac")) current.x_hac_aq_exp = std::stod(*value);
      continue;
    }

    if (section == Section::organic)
    {
      if (const auto value = parse_yaml_scalar(trimmed, "m_hac_mol_per_kg_toluene")) current.m_hac_org = std::stod(*value);
      else if (const auto value = parse_yaml_scalar(trimmed, "m_water_mol_per_kg_toluene")) current.m_water_org = std::stod(*value);
      else if (const auto value = parse_yaml_scalar(trimmed, "m_toa_mol_per_kg_toluene")) current.m_toa_org = std::stod(*value);
      else if (const auto value = parse_yaml_scalar(trimmed, "x_hac")) current.x_hac_org_exp = std::stod(*value);
      continue;
    }

    if (section == Section::derived)
    {
      if (const auto value = parse_yaml_scalar(trimmed, "Kaq_org_exp")) current.Kaq_org_exp = std::stod(*value);
      continue;
    }
  }

  if (have_current)
  {
    points.push_back(current);
  }

  return points;
}

// This helper attaches the Ascani 2022 SI modeled values so the final table can compare experimental, literature-model, and local-model results point by point.
auto inject_ascani_adv_reference_data(Vec<TieLineExperimentalPoint>& points) -> void
{
  static constexpr std::array<double, 19> kaq_org_adv = {
    18.479, 18.459, 16.825, 16.851, 15.746,
    15.680, 14.497, 14.529, 12.351, 11.970,
    11.981, 9.746, 9.746, 9.116, 9.141,
    7.940, 7.940, 7.190, 7.128
  };

  static constexpr std::array<double, 19> ph_adv = {
    2.752, 2.747, 2.566, 2.569, 2.487,
    2.482, 2.414, 2.415, 2.307, 2.291,
    2.292, 2.201, 2.201, 2.177, 2.178,
    2.133, 2.133, 2.103, 2.101
  };

  if (points.size() != kaq_org_adv.size())
  {
    throw std::runtime_error("Unexpected number of tie-line points while attaching Ascani 2022 SI modeled values.");
  }

  for (auto i = 0UL; i < points.size(); ++i)
  {
    // This block maps the SI Tables 11 and 12 modeled values by the same 19-point ordering used in the dataset.
    points[i].Kaq_org_adv = kaq_org_adv[i];
    points[i].pH_adv = ph_adv[i];
  }
}

// This helper prints a compact summary of the pure-component parameters loaded for the case.
auto print_loaded_pcsaft_summary(const Vec<String>& species_names,
                                 const Vec<String>& pcsaft_type,
                                 const param& parameters,
                                 std::ostream& os) -> void
{
  os << "Loaded PC-SAFT entries:\n";
  for (auto i = std::size_t{0}; i < species_names.size(); ++i)
  {
    os << "  - " << species_names[i]
       << " | type=" << pcsaft_type[i]
       << " | m=" << parameters.m[i]
       << " | sigma=" << parameters.sigma[i]
       << " | epsilon=" << parameters.epsilon[i];

    if (i < parameters.charge.size())
    {
      os << " | charge=" << parameters.charge[i];
    }

    os << '\n';
  }
}

// This helper prints the non-zero kij rules currently active in the example so the setup can be audited before the solver is added.
auto print_kij_summary(double T, const Vec<String>& species_names, std::ostream& os) -> void
{
  Vec<double> kij;
  Vec<double> kijT;
  Vec<double> kijTT;
  const auto n = static_cast<int>(species_names.size());

  kij_water_toluene_acetic_acid(T, species_names, kij, kijT, kijTT, n);

  os << "Active kij rules at T=" << T << " K:\n";
  for (auto i = 0; i < n; ++i)
  {
    for (auto j = i + 1; j < n; ++j)
    {
      const auto flat_index = static_cast<std::size_t>(j + i * n);
      if (std::abs(kij[flat_index]) < 1e-30 && std::abs(kijT[flat_index]) < 1e-30)
      {
        continue;
      }

      os << "  - (" << species_names[static_cast<std::size_t>(i)] << ", "
         << species_names[static_cast<std::size_t>(j)] << ")"
         << " | kij=" << kij[flat_index]
         << " | dkij/dT=" << kijT[flat_index]
         << '\n';
    }
  }
}

// This helper builds a conservative neutral-only split between aqueous and organic liquid phases before reaction is introduced.
auto build_initial_physical_split_guess(const Vec<String>& species_names,
                                        const Vec<double>& feed_moles) -> PhysicalSplitGuess
{
  PhysicalSplitGuess guess;
  guess.n_aq.assign(species_names.size(), 0.0);
  guess.n_org.assign(species_names.size(), 0.0);

  const auto find_index = [&](const String& target) -> std::size_t
  {
    const auto it = std::find(species_names.begin(), species_names.end(), target);
    if (it == species_names.end())
    {
      throw std::runtime_error("Species not found in initial physical split guess: " + std::string(target));
    }
    return static_cast<std::size_t>(std::distance(species_names.begin(), it));
  };

  const auto idx_h2o = find_index("H2O");
  const auto idx_toluene = find_index("Toluene");
  const auto idx_acid = find_index("AceticAcid");

  // This block seeds the aqueous phase with all water and most of the neutral acid.
  guess.n_aq[idx_h2o] = feed_moles[idx_h2o];
  guess.n_aq[idx_acid] = 0.90 * feed_moles[idx_acid];

  // This block seeds the organic phase with all toluene and the remaining neutral acid.
  guess.n_org[idx_toluene] = feed_moles[idx_toluene];
  guess.n_org[idx_acid] = feed_moles[idx_acid] - guess.n_aq[idx_acid];

  return guess;
}

// This helper prints the initial two-liquid guess that will later be refined by the coupled reactive solver.
auto print_initial_physical_split_guess(const Vec<String>& species_names,
                                        const PhysicalSplitGuess& guess,
                                        std::ostream& os) -> void
{
  os << "Initial physical split guess:\n";
  for (auto i = std::size_t{0}; i < species_names.size(); ++i)
  {
    os << "  - " << species_names[i]
       << " | n_aq=" << guess.n_aq[i]
       << " | n_org=" << guess.n_org[i]
      << '\n';
  }
}

// This helper builds a compact parameter package for a selected subset of species so reference-state calculations can be restricted to the relevant aqueous binaries.
auto build_parameter_subset(const Vec<String>& source_species_names,
                            const param& source_parameters,
                            const Vec<String>& subset_species_names) -> param
{
  param subset_parameters;
  subset_parameters.set_elements_size_ion(static_cast<int>(subset_species_names.size()));
  subset_parameters.ionic_model = source_parameters.ionic_model;

  const auto source_ncomp = static_cast<int>(source_species_names.size());
  const auto subset_ncomp = static_cast<int>(subset_species_names.size());

  for (auto i = 0; i < subset_ncomp; ++i)
  {
    const auto source_idx = find_component_index(source_species_names, subset_species_names[static_cast<std::size_t>(i)]);
    if (source_idx < 0)
    {
      throw std::runtime_error("Species not found while building subset parameters: "
        + std::string(subset_species_names[static_cast<std::size_t>(i)]));
    }

    copy_component_parameters(source_parameters, source_idx, subset_parameters, i);
  }

  // This block copies the binary-interaction matrix consistently into the reduced parameter package.
  for (auto i = 0; i < subset_ncomp; ++i)
  {
    const auto source_i = find_component_index(source_species_names, subset_species_names[static_cast<std::size_t>(i)]);
    for (auto j = 0; j < subset_ncomp; ++j)
    {
      const auto source_j = find_component_index(source_species_names, subset_species_names[static_cast<std::size_t>(j)]);
      const auto kij_value = read_kij_value(source_parameters, source_i, source_j, source_ncomp);
      write_kij_value(subset_parameters, i, j, subset_ncomp, kij_value);
    }
  }

  return subset_parameters;
}

// This helper computes the reference fugacity terms used by the rational activity model in the aqueous phase.
auto build_aqueous_activity_references(const Vec<String>& species_names,
                                       const param& parameters,
                                       double T,
                                       double P) -> AqueousActivityReferences
{
  AqueousActivityReferences refs;
  refs.infinite_dilution_ln_fugacity.assign(species_names.size(), std::numeric_limits<double>::quiet_NaN());

  // This block evaluates the aqueous reference package on the minimal set of species that actually participate in the stage-1 chemistry.
  const Vec<String> aqueous_subset_species = {"H2O", "AceticAcid", "H+", "OH-", "Ac-"};
  const auto aqueous_subset_parameters = build_parameter_subset(species_names, parameters, aqueous_subset_species);
  const auto aqueous_pure_water_lnphi = compute_pure_water_ln_fugacity(
    aqueous_subset_species, aqueous_subset_parameters, T, P, nullptr, {}, kij_water_toluene_acetic_acid);
  const auto aqueous_infinite_dilution = compute_infinite_dilution_ln_fugacities(
    aqueous_subset_species, aqueous_subset_parameters, T, P, nullptr, {}, kij_water_toluene_acetic_acid);

  refs.lnphi_pure_water = aqueous_pure_water_lnphi;
  for (auto i = std::size_t{0}; i < aqueous_subset_species.size(); ++i)
  {
    const auto full_idx = static_cast<std::size_t>(find_component_index(species_names, aqueous_subset_species[i]));
    refs.infinite_dilution_ln_fugacity[full_idx] = aqueous_infinite_dilution[i];
  }

  // This block evaluates the toluene reference separately in the binary water+toluene limit used by the rational activity model.
  const Vec<String> toluene_subset_species = {"H2O", "Toluene"};
  const auto toluene_subset_parameters = build_parameter_subset(species_names, parameters, toluene_subset_species);
  const auto toluene_infinite_dilution = compute_infinite_dilution_ln_fugacities(
    toluene_subset_species, toluene_subset_parameters, T, P, nullptr, {}, kij_water_toluene_acetic_acid);
  const auto idx_toluene = static_cast<std::size_t>(find_component_index(species_names, "Toluene"));
  refs.infinite_dilution_ln_fugacity[idx_toluene] = toluene_infinite_dilution[1];

  return refs;
}

// This helper assembles the aqueous composition from the neutral split and the two reaction extents used in the stage-1 chemistry model.
auto build_aqueous_state_from_extents(const Vec<String>& species_names,
                                      const Vec<double>& neutral_n_aq,
                                      double xi_kw,
                                      double xi_ka) -> Vec<double>
{
  auto n_aq = neutral_n_aq;

  const auto find_index = [&](const String& target) -> std::size_t
  {
    const auto it = std::find(species_names.begin(), species_names.end(), target);
    if (it == species_names.end())
    {
      throw std::runtime_error("Species not found in aqueous state builder: " + std::string(target));
    }
    return static_cast<std::size_t>(std::distance(species_names.begin(), it));
  };

  const auto idx_h2o = find_index("H2O");
  const auto idx_hac = find_index("AceticAcid");
  const auto idx_hplus = find_index("H+");
  const auto idx_oh = find_index("OH-");
  const auto idx_ac = find_index("Ac-");

  n_aq[idx_h2o] = neutral_n_aq[idx_h2o] - xi_kw;
  n_aq[idx_hac] = neutral_n_aq[idx_hac] - xi_ka;
  n_aq[idx_hplus] = xi_kw + xi_ka;
  n_aq[idx_oh] = xi_kw;
  n_aq[idx_ac] = xi_ka;

  return n_aq;
}

// This helper builds the stoichiometric sensitivity of the aqueous moles with respect to the two reaction extents used in the stage-1 model.
auto build_aqueous_extent_sensitivities(const Vec<String>& species_names) -> Vec<double>
{
  Vec<double> dn_dxi(species_names.size() * 2, 0.0);

  const auto idx_h2o = static_cast<std::size_t>(find_component_index(species_names, "H2O"));
  const auto idx_hac = static_cast<std::size_t>(find_component_index(species_names, "AceticAcid"));
  const auto idx_hplus = static_cast<std::size_t>(find_component_index(species_names, "H+"));
  const auto idx_oh = static_cast<std::size_t>(find_component_index(species_names, "OH-"));
  const auto idx_ac = static_cast<std::size_t>(find_component_index(species_names, "Ac-"));

  // This block stores dn_i / dxi_kw in column 0 and dn_i / dxi_ka in column 1.
  dn_dxi[0 + idx_h2o * 2] = -1.0;
  dn_dxi[0 + idx_hplus * 2] = 1.0;
  dn_dxi[0 + idx_oh * 2] = 1.0;

  dn_dxi[1 + idx_hac * 2] = -1.0;
  dn_dxi[1 + idx_hplus * 2] = 1.0;
  dn_dxi[1 + idx_ac * 2] = 1.0;

  return dn_dxi;
}

// This helper evaluates the aqueous residual vector and, when requested, its analytical Jacobian with respect to the reaction extents.
auto evaluate_aqueous_reactive_system(const Vec<String>& species_names,
                                      const Vec<double>& neutral_n_aq,
                                      double xi_kw,
                                      double xi_ka,
                                      const Vec<double>& lnK,
                                      const AqueousActivityReferences& refs,
                                      param& parameters,
                                      double T,
                                      double P,
                                      bool calculate_jacobian) -> AqueousReactiveEvaluation
{
  AqueousReactiveEvaluation evaluation;
  evaluation.state.n_aq = build_aqueous_state_from_extents(species_names, neutral_n_aq, xi_kw, xi_ka);
  evaluation.state.activities.assign(species_names.size(), 0.0);
  evaluation.state.lnQ_minus_lnK.assign(lnK.size(), 0.0);
  evaluation.dlnQ_minus_lnK_dxi.assign(lnK.size() * 2, 0.0);

  const auto idx_h2o = static_cast<std::size_t>(find_component_index(species_names, "H2O"));
  const auto idx_hac = static_cast<std::size_t>(find_component_index(species_names, "AceticAcid"));
  const auto idx_hplus = static_cast<std::size_t>(find_component_index(species_names, "H+"));
  const auto idx_oh = static_cast<std::size_t>(find_component_index(species_names, "OH-"));
  const auto idx_ac = static_cast<std::size_t>(find_component_index(species_names, "Ac-"));

  Vec<double> dactivities_dn(species_names.size() * species_names.size(), 0.0);

  compute_liquid_activities(
    evaluation.state.activities,
    dactivities_dn,
    species_names,
    evaluation.state.n_aq,
    calculate_jacobian,
    refs.lnphi_pure_water,
    refs.infinite_dilution_ln_fugacity,
    -1,
    static_cast<int>(idx_h2o),
    T,
    P,
    parameters,
    nullptr,
    {},
    kij_water_toluene_acetic_acid);

  // This block evaluates the two stage-1 equilibrium equations directly from the aqueous activities.
  evaluation.state.lnQ_minus_lnK[0] = std::log(std::max(evaluation.state.activities[idx_hplus], 1.0e-30))
    + std::log(std::max(evaluation.state.activities[idx_oh], 1.0e-30))
    - std::log(std::max(evaluation.state.activities[idx_h2o], 1.0e-30))
    - lnK[0];

  evaluation.state.lnQ_minus_lnK[1] = std::log(std::max(evaluation.state.activities[idx_hplus], 1.0e-30))
    + std::log(std::max(evaluation.state.activities[idx_ac], 1.0e-30))
    - std::log(std::max(evaluation.state.activities[idx_hac], 1.0e-30))
    - lnK[1];

  if (calculate_jacobian)
  {
    const Vec<double> dn_dxi = build_aqueous_extent_sensitivities(species_names);
    const Vec<Vec<std::size_t>> stoich_species = {
      {idx_h2o, idx_hplus, idx_oh},
      {idx_hac, idx_hplus, idx_ac}
    };
    const Vec<Vec<double>> stoich_coeff = {
      {-1.0, 1.0, 1.0},
      {-1.0, 1.0, 1.0}
    };

    // This block applies the chain rule d(lnQ)/dxi = Σ nu_i * (1/a_i) * Σ_j da_i/dn_j * dn_j/dxi.
    for (auto rxn = std::size_t{0}; rxn < stoich_species.size(); ++rxn)
    {
      for (auto col = std::size_t{0}; col < 2; ++col)
      {
        auto derivative = 0.0;
        for (auto term = std::size_t{0}; term < stoich_species[rxn].size(); ++term)
        {
          const auto species_idx = stoich_species[rxn][term];
          const auto safe_activity = std::max(evaluation.state.activities[species_idx], 1.0e-30);

          auto dactivity_dxi = 0.0;
          for (auto j = std::size_t{0}; j < species_names.size(); ++j)
          {
            dactivity_dxi += dactivities_dn[j + species_idx * species_names.size()] * dn_dxi[col + j * 2];
          }

          derivative += stoich_coeff[rxn][term] * dactivity_dxi / safe_activity;
        }

        evaluation.dlnQ_minus_lnK_dxi[col + rxn * 2] = derivative;
      }
    }
  }

  // This block reuses the proton activity already returned by compute_liquid_activities to avoid duplicate PC-SAFT calls.
  update_hplus_diagnostics_from_activities(evaluation.state, idx_h2o, idx_hplus);

  return evaluation;
}

// This helper provides a finite-difference Jacobian only for diagnostic comparisons against the analytical implementation.
auto evaluate_aqueous_reactive_jacobian_numeric(const Vec<String>& species_names,
                                                const Vec<double>& neutral_n_aq,
                                                double xi_kw,
                                                double xi_ka,
                                                const Vec<double>& lnK,
                                                const AqueousActivityReferences& refs,
                                                param& parameters,
                                                double T,
                                                double P) -> Vec<double>
{
  Vec<double> jacobian(4, 0.0);
  const auto base = evaluate_aqueous_reactive_system(
    species_names, neutral_n_aq, xi_kw, xi_ka, lnK, refs, parameters, T, P, false);
  const auto step_kw = std::max(1.0e-12, 1.0e-6 * std::max(std::abs(xi_kw), 1.0e-12));
  const auto step_ka = std::max(1.0e-12, 1.0e-6 * std::max(std::abs(xi_ka), 1.0e-12));

  // This block perturbs each reaction extent independently to assemble a central-difference Jacobian for diagnostics.
  const auto plus_kw = evaluate_aqueous_reactive_system(
    species_names, neutral_n_aq, xi_kw + step_kw, xi_ka, lnK, refs, parameters, T, P, false);
  const auto minus_kw = evaluate_aqueous_reactive_system(
    species_names, neutral_n_aq, std::max(1.0e-20, xi_kw - step_kw), xi_ka, lnK, refs, parameters, T, P, false);
  const auto plus_ka = evaluate_aqueous_reactive_system(
    species_names, neutral_n_aq, xi_kw, xi_ka + step_ka, lnK, refs, parameters, T, P, false);
  const auto minus_ka = evaluate_aqueous_reactive_system(
    species_names, neutral_n_aq, xi_kw, std::max(1.0e-20, xi_ka - step_ka), lnK, refs, parameters, T, P, false);

  (void) base;
  jacobian[0] = (plus_kw.state.lnQ_minus_lnK[0] - minus_kw.state.lnQ_minus_lnK[0]) / (2.0 * step_kw);
  jacobian[1] = (plus_ka.state.lnQ_minus_lnK[0] - minus_ka.state.lnQ_minus_lnK[0]) / (2.0 * step_ka);
  jacobian[2] = (plus_kw.state.lnQ_minus_lnK[1] - minus_kw.state.lnQ_minus_lnK[1]) / (2.0 * step_kw);
  jacobian[3] = (plus_ka.state.lnQ_minus_lnK[1] - minus_ka.state.lnQ_minus_lnK[1]) / (2.0 * step_ka);
  return jacobian;
}

// This helper solves the 2x2 aqueous reactive system in reaction extents using analytical derivatives by default.
auto solve_aqueous_reactive_closure(const Vec<String>& species_names,
                                    const Vec<double>& neutral_n_aq,
                                    const Vec<double>& lnK,
                                    const AqueousActivityReferences& refs,
                                    param& parameters,
                                    double T,
                                    double P,
                                    const AqueousReactiveOptions& options = {}) -> AqueousReactiveState
{
  const auto idx_h2o = static_cast<std::size_t>(find_component_index(species_names, "H2O"));
  const auto idx_hac = static_cast<std::size_t>(find_component_index(species_names, "AceticAcid"));

  const auto water_mass_kg = neutral_n_aq[idx_h2o] * 0.01801528;
  const auto acid_molality_total = neutral_n_aq[idx_hac] / std::max(water_mass_kg, 1.0e-30);
  const auto Kw = std::exp(lnK[0]);
  const auto Ka = std::exp(lnK[1]);

  auto h_molality = std::max(1.0e-12, std::sqrt(std::max(Ka * acid_molality_total, Kw)));
  const auto oh_molality = Kw / std::max(h_molality, 1.0e-30);
  const auto acetate_molality = Ka * acid_molality_total / std::max(h_molality + Ka, 1.0e-30);
  auto xi_kw = std::clamp(oh_molality * water_mass_kg, 1.0e-20, 0.25 * neutral_n_aq[idx_h2o]);
  auto xi_ka = std::clamp(acetate_molality * water_mass_kg, 1.0e-20, 0.999999 * neutral_n_aq[idx_hac]);

  AqueousReactiveEvaluation evaluation;
  AqueousReactiveState best_state;
  auto best_residual_norm = std::numeric_limits<double>::infinity();

  // This block applies Newton iterations to the residual vector r = lnQ - lnK in the two reaction extents.
  for (auto iter = 0; iter < 20; ++iter)
  {
    evaluation = evaluate_aqueous_reactive_system(
      species_names, neutral_n_aq, xi_kw, xi_ka, lnK, refs, parameters, T, P, true);
    evaluation.state.iterations = iter + 1;

    const auto residual_norm = std::max(
      std::abs(evaluation.state.lnQ_minus_lnK[0]),
      std::abs(evaluation.state.lnQ_minus_lnK[1]));

    // This block reports the current Newton iteration of the aqueous chemistry closure and its residual norm.
    std::clog << "    [aqueous:newton] iter=" << (iter + 1)
              << " residual_norm=" << residual_norm
              << " xi_kw=" << xi_kw
              << " xi_ka=" << xi_ka
              << std::endl;

    if (residual_norm < best_residual_norm)
    {
      best_residual_norm = residual_norm;
      best_state = evaluation.state;
    }
    if (residual_norm < 1.0e-10)
    {
      return evaluation.state;
    }

    Vec<double> jacobian = evaluation.dlnQ_minus_lnK_dxi;
    if (options.jacobian_mode == AqueousJacobianMode::numeric_diagnostic)
    {
      jacobian = evaluate_aqueous_reactive_jacobian_numeric(
        species_names, neutral_n_aq, xi_kw, xi_ka, lnK, refs, parameters, T, P);
    }

    const auto j11 = jacobian[0];
    const auto j12 = jacobian[1];
    const auto j21 = jacobian[2];
    const auto j22 = jacobian[3];
    const auto determinant = j11 * j22 - j12 * j21;
    if (std::abs(determinant) < 1.0e-30)
    {
      throw std::runtime_error("Singular Jacobian in aqueous reactive closure.");
    }

    const auto delta_xi_kw = (-evaluation.state.lnQ_minus_lnK[0] * j22
      + evaluation.state.lnQ_minus_lnK[1] * j12) / determinant;
    const auto delta_xi_ka = (-j11 * evaluation.state.lnQ_minus_lnK[1]
      + j21 * evaluation.state.lnQ_minus_lnK[0]) / determinant;

    auto damping = 1.0;
    auto accepted = false;

    // This block applies a simple damping strategy to keep the reaction extents inside the admissible aqueous region.
    for (auto trial = 0; trial < 12; ++trial)
    {
      const auto trial_xi_kw = std::clamp(xi_kw + damping * delta_xi_kw, 1.0e-20, 0.25 * neutral_n_aq[idx_h2o]);
      const auto trial_xi_ka = std::clamp(xi_ka + damping * delta_xi_ka, 1.0e-20, 0.999999 * neutral_n_aq[idx_hac]);
      const auto trial_evaluation = evaluate_aqueous_reactive_system(
        species_names, neutral_n_aq, trial_xi_kw, trial_xi_ka, lnK, refs, parameters, T, P, false);
      const auto trial_norm = std::max(
        std::abs(trial_evaluation.state.lnQ_minus_lnK[0]),
        std::abs(trial_evaluation.state.lnQ_minus_lnK[1]));

      if (trial_norm < residual_norm)
      {
        xi_kw = trial_xi_kw;
        xi_ka = trial_xi_ka;
        if (trial_norm < best_residual_norm)
        {
          best_residual_norm = trial_norm;
          best_state = trial_evaluation.state;
          best_state.iterations = iter + 1;
        }
        accepted = true;
        break;
      }

      damping *= 0.5;
    }

    if (!accepted)
    {
      throw std::runtime_error("Line search failed in aqueous reactive closure.");
    }
  }

  // This block returns the best accepted state seen during the damped Newton iterations when the tight convergence criterion is not yet met.
  best_state.iterations = std::max(best_state.iterations, 1);
  return best_state;
}

// This helper prints the current aqueous reactive closure so the stage-1 chemistry can be audited before the fully coupled reactive-LLE solver is added.
auto print_aqueous_reactive_state(const Vec<String>& species_names,
                                  const Vec<double>& lnK,
                                  const AqueousReactiveState& state,
                                  const AqueousReactiveOptions& options,
                                  std::ostream& os) -> void
{
  os << "Aqueous reactive closure:\n";
  os << "  - iterations=" << state.iterations << '\n';
  os << "  - jacobian_mode=" << to_string(options.jacobian_mode) << '\n';
  os << "  - lnK[Kw]=" << lnK[0] << '\n';
  os << "  - lnK[Ka]=" << lnK[1] << '\n';
  os << "  - residual[Kw]=" << state.lnQ_minus_lnK[0] << '\n';
  os << "  - residual[Ka]=" << state.lnQ_minus_lnK[1] << '\n';
  os << "  - m_H+=" << state.hplus_molality << '\n';
  os << "  - gamma_m_H+=" << state.gamma_m_hplus << '\n';
  os << "  - a_H+=" << state.hplus_activity << '\n';
  os << "  - pH=" << state.pH << '\n';

  for (auto i = std::size_t{0}; i < species_names.size(); ++i)
  {
    os << "  - " << species_names[i]
       << " | n_aq=" << state.n_aq[i]
       << " | a=" << state.activities[i]
       << '\n';
  }
}

// This helper solves the two-liquid Rachford-Rice equation for a given set of distribution coefficients.
auto solve_two_liquid_beta(const Vec<double>& z,
                           const Vec<double>& K_distribution) -> double
{
  auto objective = [&](double beta) -> double
  {
    auto value = 0.0;
    for (auto i = std::size_t{0}; i < z.size(); ++i)
    {
      const auto denominator = 1.0 - beta + beta * K_distribution[i];
      value += z[i] * (K_distribution[i] - 1.0) / denominator;
    }
    return value;
  };

  auto lower = 1.0e-12;
  auto upper = 1.0 - 1.0e-12;
  auto f_lower = objective(lower);
  auto f_upper = objective(upper);

  if (f_lower * f_upper > 0.0)
  {
    return 0.5;
  }

  for (auto iter = 0; iter < 100; ++iter)
  {
    const auto mid = 0.5 * (lower + upper);
    const auto f_mid = objective(mid);

    if (std::abs(f_mid) < 1.0e-12)
    {
      return mid;
    }

    if (f_lower * f_mid <= 0.0)
    {
      upper = mid;
      f_upper = f_mid;
    }
    else
    {
      lower = mid;
      f_lower = f_mid;
    }
  }

  return 0.5 * (lower + upper);
}

// This helper refines the neutral split with PC-SAFT fugacity coefficients until the two liquid phases satisfy approximate isofugacity.
auto solve_neutral_lle_with_pcsaft(const Vec<String>& species_names,
                                   const Vec<double>& feed_moles,
                                   const param& parameters,
                                   double T,
                                   double P,
                                   const PhysicalSplitGuess* initial_guess = nullptr,
                                   int max_iterations = 25) -> NeutralLLEInitializationResult
{
  NeutralLLEInitializationResult result;
  result.split = initial_guess ? *initial_guess : build_initial_physical_split_guess(species_names, feed_moles);
  result.K_distribution.assign(species_names.size(), 1.0);

  // This block identifies the neutral species that define the physical LLE subproblem.
  const Vec<String> neutral_species_names = {"H2O", "Toluene", "AceticAcid"};
  auto neutral_parameters = build_parameter_subset(species_names, parameters, neutral_species_names);

  // This block maps the full coupled state onto the reduced neutral-species indices.
  const auto idx_h2o = static_cast<std::size_t>(find_component_index(species_names, "H2O"));
  const auto idx_toluene = static_cast<std::size_t>(find_component_index(species_names, "Toluene"));
  const auto idx_acid = static_cast<std::size_t>(find_component_index(species_names, "AceticAcid"));
  const Vec<std::size_t> neutral_indices = {idx_h2o, idx_toluene, idx_acid};

  Vec<double> lnphi_aq;
  Vec<double> lnphi_org;
  Vec<double> dlnphi_dt;
  Vec<double> dlnphi_dp;
  Vec<double> dlnphi_dx;
  Vec<double> dlnphi_dn;
  Vec<double> z_neutral(neutral_indices.size(), 0.0);
  Vec<double> n_aq_neutral(neutral_indices.size(), 0.0);
  Vec<double> n_org_neutral(neutral_indices.size(), 0.0);

  const auto total_neutral_moles = feed_moles[idx_h2o] + feed_moles[idx_toluene] + feed_moles[idx_acid];
  for (auto k = std::size_t{0}; k < neutral_indices.size(); ++k)
  {
    z_neutral[k] = feed_moles[neutral_indices[k]] / total_neutral_moles;
  }

  for (auto iter = 0; iter < max_iterations; ++iter)
  {
    // This block extracts the neutral-species inventories used by the physical two-liquid calculation.
    for (auto k = std::size_t{0}; k < neutral_indices.size(); ++k)
    {
      const auto idx = neutral_indices[k];
      n_aq_neutral[k] = result.split.n_aq[idx];
      n_org_neutral[k] = result.split.n_org[idx];
    }

    // This block evaluates liquid-phase fugacity coefficients in the aqueous candidate phase.
    calculate_fugCoeff_from_moles(
      0,
      false,
      n_aq_neutral,
      T,
      P,
      lnphi_aq,
      dlnphi_dt,
      dlnphi_dp,
      dlnphi_dx,
      dlnphi_dn,
      neutral_parameters,
      nullptr,
      {},
      kij_water_toluene_acetic_acid,
      neutral_species_names);

    // This block evaluates liquid-phase fugacity coefficients in the organic candidate phase.
    calculate_fugCoeff_from_moles(
      0,
      false,
      n_org_neutral,
      T,
      P,
      lnphi_org,
      dlnphi_dt,
      dlnphi_dp,
      dlnphi_dx,
      dlnphi_dn,
      neutral_parameters,
      nullptr,
      {},
      kij_water_toluene_acetic_acid,
      neutral_species_names);

    Vec<double> neutral_K(neutral_indices.size(), 1.0);
    for (auto k = std::size_t{0}; k < neutral_indices.size(); ++k)
    {
      neutral_K[k] = std::exp(lnphi_aq[k] - lnphi_org[k]);
    }

    // This block computes the organic-phase split fraction implied by the current distribution coefficients.
    const auto beta_org = solve_two_liquid_beta(z_neutral, neutral_K);

    PhysicalSplitGuess updated_split;
    updated_split.n_aq.assign(species_names.size(), 0.0);
    updated_split.n_org.assign(species_names.size(), 0.0);

    for (auto k = std::size_t{0}; k < neutral_indices.size(); ++k)
    {
      const auto idx = neutral_indices[k];
      const auto denominator = 1.0 - beta_org + beta_org * neutral_K[k];
      const auto x_aq = z_neutral[k] / denominator;
      const auto x_org = neutral_K[k] * x_aq;
      updated_split.n_aq[idx] = (1.0 - beta_org) * total_neutral_moles * x_aq;
      updated_split.n_org[idx] = beta_org * total_neutral_moles * x_org;
    }

    auto max_change = 0.0;
    for (auto i = std::size_t{0}; i < species_names.size(); ++i)
    {
      max_change = std::max(max_change, std::abs(updated_split.n_aq[i] - result.split.n_aq[i]));
      max_change = std::max(max_change, std::abs(updated_split.n_org[i] - result.split.n_org[i]));
    }

    result.split = updated_split;
    result.beta_org = beta_org;
    result.iterations = iter + 1;
    result.K_distribution.assign(species_names.size(), 1.0);
    result.K_distribution[idx_h2o] = neutral_K[0];
    result.K_distribution[idx_toluene] = neutral_K[1];
    result.K_distribution[idx_acid] = neutral_K[2];

    // This block reports the current physical LLE iteration with the organic split fraction and the maximum state update.
    std::clog << "    [neutral_lle] iter=" << (iter + 1)
              << " beta_org=" << beta_org
              << " max_change=" << max_change
              << std::endl;

    if (max_change < 1.0e-10)
    {
      break;
    }
  }

  return result;
}

// This helper preserves the current phase allocation as the next LLE initial guess so the outer coupled iteration stays smooth.
auto build_physical_split_guess_from_current_state(const Vec<String>& species_names,
                                                   const NeutralLLEInitializationResult& neutral_lle,
                                                   const AqueousReactiveState& aqueous_state) -> PhysicalSplitGuess
{
  PhysicalSplitGuess guess;
  guess.n_aq = aqueous_state.n_aq;
  guess.n_org = neutral_lle.split.n_org;

  const auto idx_hplus = static_cast<std::size_t>(find_component_index(species_names, "H+"));
  const auto idx_oh = static_cast<std::size_t>(find_component_index(species_names, "OH-"));
  const auto idx_ac = static_cast<std::size_t>(find_component_index(species_names, "Ac-"));

  // This block removes the aqueous ions from the physical split guess because only neutral species participate in the LLE step.
  guess.n_aq[idx_hplus] = 0.0;
  guess.n_aq[idx_oh] = 0.0;
  guess.n_aq[idx_ac] = 0.0;
  guess.n_org[idx_hplus] = 0.0;
  guess.n_org[idx_oh] = 0.0;
  guess.n_org[idx_ac] = 0.0;
  return guess;
}

// This helper builds the molecular inventory available to the neutral LLE step after accounting for the current aqueous speciation.
auto build_neutral_feed_from_coupled_state(const Vec<String>& species_names,
                                           const NeutralLLEInitializationResult& neutral_lle,
                                           const AqueousReactiveState& aqueous_state) -> Vec<double>
{
  Vec<double> neutral_feed(species_names.size(), 0.0);
  const auto idx_h2o = static_cast<std::size_t>(find_component_index(species_names, "H2O"));
  const auto idx_toluene = static_cast<std::size_t>(find_component_index(species_names, "Toluene"));
  const auto idx_hac = static_cast<std::size_t>(find_component_index(species_names, "AceticAcid"));

  // This block uses the current molecular totals as the feed for the next neutral repartition step.
  neutral_feed[idx_h2o] = aqueous_state.n_aq[idx_h2o] + neutral_lle.split.n_org[idx_h2o];
  neutral_feed[idx_toluene] = aqueous_state.n_aq[idx_toluene] + neutral_lle.split.n_org[idx_toluene];
  neutral_feed[idx_hac] = aqueous_state.n_aq[idx_hac] + neutral_lle.split.n_org[idx_hac];
  return neutral_feed;
}

// This helper couples the neutral LLE repartition and the aqueous reaction closure in an outer fixed-point loop.
auto solve_coupled_reactive_lle(const Vec<String>& species_names,
                                const Vec<double>& feed_moles,
                                const Vec<double>& lnK,
                                const AqueousActivityReferences& refs,
                                const param& parameters,
                                double T,
                                double P,
                                const AqueousReactiveOptions& aqueous_options,
                                const CoupledReactiveLLEResult* initial_guess = nullptr) -> CoupledReactiveLLEResult
{
  CoupledReactiveLLEResult coupled;
  if (initial_guess)
  {
    // This block reports that the coupled flash is starting from a warm start, which means a previously converged nearby solution is reused as the initial guess.
    std::clog << "  [coupled_lle] start mode=warm (reusing previous nearby solution as initial guess)" << std::endl;

    // This block reuses the previous coupled solution as the starting point for nearby feeds during comparison sweeps.
    auto seeded_guess = build_physical_split_guess_from_current_state(
      species_names, initial_guess->neutral_lle, initial_guess->aqueous_state);
    coupled.neutral_lle = solve_neutral_lle_with_pcsaft(species_names, feed_moles, parameters, T, P, &seeded_guess, 6);
    coupled.aqueous_state = solve_aqueous_reactive_closure(
      species_names,
      coupled.neutral_lle.split.n_aq,
      lnK,
      refs,
      const_cast<param&>(parameters),
      T,
      P,
      aqueous_options);
  }
  else
  {
    // This block reports that the coupled flash is starting from a cold start, which means no previous solution is reused and the default initialization is applied.
    std::clog << "  [coupled_lle] start mode=cold (default initialization, no reused previous solution)" << std::endl;

    coupled.neutral_lle = solve_neutral_lle_with_pcsaft(species_names, feed_moles, parameters, T, P, nullptr, 12);
    coupled.aqueous_state = solve_aqueous_reactive_closure(
      species_names,
      coupled.neutral_lle.split.n_aq,
      lnK,
      refs,
      const_cast<param&>(parameters),
      T,
      P,
      aqueous_options);
  }

  const auto max_outer_iterations = initial_guess ? 4 : 6;
  for (auto outer = 0; outer < max_outer_iterations; ++outer)
  {
    const auto next_neutral_feed = build_neutral_feed_from_coupled_state(species_names, coupled.neutral_lle, coupled.aqueous_state);
    const auto next_guess = build_physical_split_guess_from_current_state(species_names, coupled.neutral_lle, coupled.aqueous_state);
    const auto next_neutral_lle = solve_neutral_lle_with_pcsaft(
      species_names,
      next_neutral_feed,
      parameters,
      T,
      P,
      &next_guess,
      4);
    const auto next_aqueous_state = solve_aqueous_reactive_closure(
      species_names,
      next_neutral_lle.split.n_aq,
      lnK,
      refs,
      const_cast<param&>(parameters),
      T,
      P,
      aqueous_options);

    auto max_change = 0.0;
    for (auto i = std::size_t{0}; i < species_names.size(); ++i)
    {
      max_change = std::max(max_change, std::abs(next_neutral_lle.split.n_aq[i] - coupled.neutral_lle.split.n_aq[i]));
      max_change = std::max(max_change, std::abs(next_neutral_lle.split.n_org[i] - coupled.neutral_lle.split.n_org[i]));
      max_change = std::max(max_change, std::abs(next_aqueous_state.n_aq[i] - coupled.aqueous_state.n_aq[i]));
    }
    max_change = std::max(max_change, std::abs(next_aqueous_state.pH - coupled.aqueous_state.pH));

    coupled.neutral_lle = next_neutral_lle;
    coupled.aqueous_state = next_aqueous_state;
    coupled.outer_iterations = outer + 1;

    // This block reports the current outer fixed-point iteration of the coupled reactive-LLE solve.
    std::clog << "  [coupled_lle] outer_iter=" << (outer + 1)
              << " max_change=" << max_change
              << " pH=" << coupled.aqueous_state.pH
              << std::endl;

    if (max_change < 1.0e-8)
    {
      break;
    }
  }

  return coupled;
}

// This helper tightens the coupled flash by reusing the last solution as a warm start for a few additional outer-loop passes.
auto refine_coupled_reactive_lle(const Vec<String>& species_names,
                                 const Vec<double>& feed_moles,
                                 const Vec<double>& lnK,
                                 const AqueousActivityReferences& refs,
                                 const param& parameters,
                                 double T,
                                 double P,
                                 const AqueousReactiveOptions& aqueous_options,
                                 const CoupledReactiveLLEResult& seed,
                                 int restart_passes = 3) -> CoupledReactiveLLEResult
{
  auto refined = seed;

  // This block performs a small number of full warm-start restarts so the approximate split and the aqueous chemistry are iterated to a tighter coupled state.
  for (auto pass = 0; pass < restart_passes; ++pass)
  {
    refined = solve_coupled_reactive_lle(
      species_names,
      feed_moles,
      lnK,
      refs,
      parameters,
      T,
      P,
      aqueous_options,
      &refined);
  }

  return refined;
}

// This helper prints the thermodynamic two-liquid initialization state that will be used as the neutral starting point of the reactive solver.
auto print_neutral_lle_initialization(const Vec<String>& species_names,
                                      const NeutralLLEInitializationResult& initialization,
                                      std::ostream& os) -> void
{
  os << "Thermodynamic neutral LLE initialization:\n";
  os << "  - beta_org=" << initialization.beta_org << '\n';
  os << "  - iterations=" << initialization.iterations << '\n';
  for (auto i = std::size_t{0}; i < species_names.size(); ++i)
  {
    os << "  - " << species_names[i]
       << " | K=" << initialization.K_distribution[i]
       << " | n_aq=" << initialization.split.n_aq[i]
       << " | n_org=" << initialization.split.n_org[i]
       << '\n';
  }
}

// This helper prints the current outer-loop status of the coupled reactive LLE solve.
auto print_coupled_reactive_lle_state(const CoupledReactiveLLEResult& coupled,
                                      std::ostream& os) -> void
{
  os << "Coupled reactive LLE:\n";
  os << "  - outer_iterations=" << coupled.outer_iterations << '\n';
}

// This helper extracts the aqueous and organic molecular acetic-acid fractions used in the SI tables for partition and pH comparison.
auto build_acetic_acid_comparison_point(const Vec<String>& species_names,
                                        const CoupledReactiveLLEResult& coupled,
                                        const Vec<double>& feed_moles) -> AceticAcidComparisonPoint
{
  AceticAcidComparisonPoint point;
  point.feed_moles = feed_moles;

  const auto idx_hac = static_cast<std::size_t>(find_component_index(species_names, "AceticAcid"));
  const auto total_aq = std::accumulate(coupled.aqueous_state.n_aq.begin(), coupled.aqueous_state.n_aq.end(), 0.0);
  const auto total_org = std::accumulate(coupled.neutral_lle.split.n_org.begin(), coupled.neutral_lle.split.n_org.end(), 0.0);

  point.x_hac_aq = coupled.aqueous_state.n_aq[idx_hac] / std::max(total_aq, 1.0e-30);
  point.x_hac_org = coupled.neutral_lle.split.n_org[idx_hac] / std::max(total_org, 1.0e-30);
  point.Kaq_org = point.x_hac_aq / std::max(point.x_hac_org, 1.0e-30);
  point.pH = coupled.aqueous_state.pH;
  return point;
}

// This helper solves one comparison point for a given acetic-acid feed while keeping water and toluene feeds fixed.
auto solve_acetic_acid_comparison_point(const Vec<String>& species_names,
                                        const Vec<double>& base_feed_moles,
                                        double acid_feed,
                                        const Vec<double>& lnK,
                                        const AqueousActivityReferences& refs,
                                        const param& parameters,
                                        double T,
                                        double P,
                                        const AqueousReactiveOptions& aqueous_options,
                                        const CoupledReactiveLLEResult* initial_guess = nullptr) -> AceticAcidComparisonSolve
{
  auto trial_feed = base_feed_moles;
  const auto idx_hac = static_cast<std::size_t>(find_component_index(species_names, "AceticAcid"));
  trial_feed[idx_hac] = acid_feed;

  // This block reports the current direct flash solve carried out for a specific reconstructed acid feed.
  std::clog << "  [comparison_point] acid_feed=" << acid_feed << std::endl;

  AceticAcidComparisonSolve solve;
  solve.coupled = solve_coupled_reactive_lle(
    species_names,
    trial_feed,
    lnK,
    refs,
    parameters,
    T,
    P,
    aqueous_options,
    initial_guess);

  solve.point = build_acetic_acid_comparison_point(species_names, solve.coupled, trial_feed);
  return solve;
}

// This helper searches the acetic-acid feed that best reproduces the first SI point in x_HAc,aq while holding water and toluene constant.
auto match_first_si_point_by_acid_feed(const Vec<String>& species_names,
                                       const Vec<double>& base_feed_moles,
                                       double target_x_hac_aq,
                                       const Vec<double>& lnK,
                                       const AqueousActivityReferences& refs,
                                       const param& parameters,
                                       double T,
                                       double P,
                                       const AqueousReactiveOptions& aqueous_options,
                                       const AceticAcidComparisonSolve* upper_solve_hint = nullptr) -> AceticAcidComparisonPoint
{
  // This block reports the start of the inverse search that reconstructs the acid feed from the prescribed aqueous acetic-acid mole fraction.
  std::clog << "  [x_input_match] target_x_HAc_aq=" << target_x_hac_aq << std::endl;

  auto lower_acid_feed = 5.0e-4;
  auto upper_acid_feed = base_feed_moles[static_cast<std::size_t>(find_component_index(species_names, "AceticAcid"))];
  auto lower_solve = solve_acetic_acid_comparison_point(
    species_names, base_feed_moles, lower_acid_feed, lnK, refs, parameters, T, P, aqueous_options);
  AceticAcidComparisonSolve upper_solve;

  // This block reuses the already computed base-feed solution when the SI search upper bound matches that same feed.
  if (upper_solve_hint)
  {
    upper_solve = *upper_solve_hint;
  }
  else
  {
    upper_solve = solve_acetic_acid_comparison_point(
      species_names, base_feed_moles, upper_acid_feed, lnK, refs, parameters, T, P, aqueous_options, &lower_solve.coupled);
  }

  // This block expands the upper acid-feed bound whenever the requested x_HAc,aq is still above the value reached at the initial bracket.
  for (auto expansion = 0; expansion < 8 && upper_solve.point.x_hac_aq < target_x_hac_aq; ++expansion)
  {
    lower_acid_feed = upper_acid_feed;
    lower_solve = upper_solve;
    upper_acid_feed *= 1.8;

    // This block reports the adaptive bracket expansion used to avoid saturating the inverse match at the original acid-feed upper bound.
    std::clog << "  [x_input_match] expand upper_bound step=" << (expansion + 1)
              << " new_upper_feed=" << upper_acid_feed
              << std::endl;

    upper_solve = solve_acetic_acid_comparison_point(
      species_names, base_feed_moles, upper_acid_feed, lnK, refs, parameters, T, P, aqueous_options, &lower_solve.coupled);
  }

  // This block uses a safeguarded secant update so the x-driven matching has enough refinement steps across the full concentration range.
  for (auto iter = 0; iter < 6; ++iter)
  {
    const auto lower_error = lower_solve.point.x_hac_aq - target_x_hac_aq;
    const auto upper_error = upper_solve.point.x_hac_aq - target_x_hac_aq;
    const auto denominator = upper_error - lower_error;
    auto trial_feed = 0.5 * (lower_acid_feed + upper_acid_feed);

    if (std::abs(denominator) > 1.0e-18)
    {
      trial_feed = lower_acid_feed - lower_error * (upper_acid_feed - lower_acid_feed) / denominator;
    }

    trial_feed = std::clamp(trial_feed, lower_acid_feed + 1.0e-8, upper_acid_feed - 1.0e-8);

    // This block reports the inverse-search iteration and the current bracket used to match the prescribed aqueous acetic-acid mole fraction.
    std::clog << "  [x_input_match] iter=" << (iter + 1)
              << " lower_feed=" << lower_acid_feed
              << " upper_feed=" << upper_acid_feed
              << " trial_feed=" << trial_feed
              << " lower_error=" << lower_error
              << " upper_error=" << upper_error
              << std::endl;

    const auto* trial_seed = (std::abs(trial_feed - lower_acid_feed) < std::abs(trial_feed - upper_acid_feed)) ?
      &lower_solve.coupled : &upper_solve.coupled;
    const auto trial_solve = solve_acetic_acid_comparison_point(
      species_names, base_feed_moles, trial_feed, lnK, refs, parameters, T, P, aqueous_options, trial_seed);

    if ((trial_solve.point.x_hac_aq - target_x_hac_aq) * lower_error <= 0.0)
    {
      upper_acid_feed = trial_feed;
      upper_solve = trial_solve;
    }
    else
    {
      lower_acid_feed = trial_feed;
      lower_solve = trial_solve;
    }
  }

  return (std::abs(lower_solve.point.x_hac_aq - target_x_hac_aq) < std::abs(upper_solve.point.x_hac_aq - target_x_hac_aq)) ?
    lower_solve.point : upper_solve.point;
}

// This helper prints the SI comparison for the first point of Tables 11 and 12 using the matched model feed.
auto print_first_si_comparison(const AceticAcidComparisonPoint& point,
                               std::ostream& os) -> void
{
  constexpr auto si_x_hac_aq = 0.003106633;
  constexpr auto si_Kaq_org_exp = 16.9139579;
  constexpr auto si_Kaq_org_modeled = 18.479;
  constexpr auto si_pH_exp = 2.48;
  constexpr auto si_pH_modeled = 2.752;

  os << "First SI comparison (Tables 11 and 12):\n";
  os << "  - target_x_HAc_aq=" << si_x_hac_aq << '\n';
  os << "  - model_x_HAc_aq=" << point.x_hac_aq << '\n';
  os << "  - model_x_HAc_org=" << point.x_hac_org << '\n';
  os << "  - Kaq_org_exp=" << si_Kaq_org_exp << '\n';
  os << "  - Kaq_org_modeled_ref=" << si_Kaq_org_modeled << '\n';
  os << "  - Kaq_org_model_here=" << point.Kaq_org << '\n';
  os << "  - pH_exp=" << si_pH_exp << '\n';
  os << "  - pH_modeled_ref=" << si_pH_modeled << '\n';
  os << "  - pH_model_here=" << point.pH << '\n';
  os << "  - matched_feed_HAc=" << point.feed_moles[2] << '\n';
}

// This helper prints one row per dataset point using x_HAc,aq as input and Kaq/org plus pH as model outputs.
auto print_xaq_prediction_rows(const Vec<TieLineExperimentalPoint>& points,
                               const Vec<String>& species_names,
                               const Vec<double>& base_feed_moles,
                               const Vec<double>& lnK,
                               const AqueousActivityReferences& refs,
                               const param& parameters,
                               double T,
                               double P,
                               const AqueousReactiveOptions& aqueous_options,
                               std::ostream& os,
                               std::ostream& terminal_os) -> void
{
  write_variable_guide(os);

  os << "**Results**\n";
  os << '\n';
  os << std::left
     << std::setw(8) << "point"
     << std::setw(16) << "x_HAc_aq"
     << std::setw(16) << "K_exp"
     << std::setw(16) << "K_adv"
     << std::setw(16) << "K_calc"
     << std::setw(18) << "err_exp_adv"
     << std::setw(18) << "err_adv_calc"
     << std::setw(18) << "err_exp_calc"
     << std::setw(12) << "pH_exp"
     << std::setw(12) << "pH_adv"
     << std::setw(12) << "pH_calc"
     << std::setw(18) << "err_exp_adv"
     << std::setw(18) << "err_adv_calc"
     << std::setw(18) << "err_exp_calc"
     << '\n';
  os << std::string(216, '-') << '\n';
  os.flush();

  auto kaq_org_abs_err_exp_adv_sum = 0.0;
  auto kaq_org_abs_err_adv_sum = 0.0;
  auto kaq_org_abs_err_exp_sum = 0.0;
  auto ph_abs_err_exp_adv_sum = 0.0;
  auto ph_abs_err_adv_sum = 0.0;
  auto ph_abs_err_exp_sum = 0.0;
  auto kaq_org_abs_err_exp_adv_max = 0.0;
  auto kaq_org_abs_err_adv_max = 0.0;
  auto kaq_org_abs_err_exp_max = 0.0;
  auto ph_abs_err_exp_adv_max = 0.0;
  auto ph_abs_err_adv_max = 0.0;
  auto ph_abs_err_exp_max = 0.0;

  for (auto point_index = std::size_t{0}; point_index < points.size(); ++point_index)
  {
    const auto& point = points[point_index];

    // This block keeps the terminal output intentionally minimal by reporting only the dataset-point progression.
    terminal_os << "Point " << (point_index + 1) << "/" << points.size()
                << "  x_HAc,aq=" << point.x_hac_aq_exp << '\n';
    terminal_os.flush();

    // This block reports which dataset point is currently being processed in the full table generation.
    std::clog << "\n============================================================\n";
    std::clog << "[table] begin point=" << point.id
              << " x_HAc_aq_input=" << point.x_hac_aq_exp
              << std::endl;

    // This block reconstructs the model state that matches the prescribed aqueous acetic-acid mole fraction from the dataset.
    const auto predicted_point = match_first_si_point_by_acid_feed(
      species_names,
      base_feed_moles,
      point.x_hac_aq_exp,
      lnK,
      refs,
      parameters,
      T,
      P,
      aqueous_options,
      nullptr);

    const auto kaq_org_err_exp_adv = std::abs(point.Kaq_org_adv - point.Kaq_org_exp);
    const auto kaq_org_err_adv_calc = std::abs(predicted_point.Kaq_org - point.Kaq_org_adv);
    const auto kaq_org_err_exp_calc = std::abs(predicted_point.Kaq_org - point.Kaq_org_exp);
    const auto ph_err_exp_adv = std::abs(point.pH_adv - point.pH_exp);
    const auto ph_err_adv_calc = std::abs(predicted_point.pH - point.pH_adv);
    const auto ph_err_exp_calc = std::abs(predicted_point.pH - point.pH_exp);

    // This block accumulates absolute-error summaries for both literature-model and experimental comparisons.
    kaq_org_abs_err_exp_adv_sum += kaq_org_err_exp_adv;
    kaq_org_abs_err_adv_sum += kaq_org_err_adv_calc;
    kaq_org_abs_err_exp_sum += kaq_org_err_exp_calc;
    ph_abs_err_exp_adv_sum += ph_err_exp_adv;
    ph_abs_err_adv_sum += ph_err_adv_calc;
    ph_abs_err_exp_sum += ph_err_exp_calc;
    kaq_org_abs_err_exp_adv_max = std::max(kaq_org_abs_err_exp_adv_max, kaq_org_err_exp_adv);
    kaq_org_abs_err_adv_max = std::max(kaq_org_abs_err_adv_max, kaq_org_err_adv_calc);
    kaq_org_abs_err_exp_max = std::max(kaq_org_abs_err_exp_max, kaq_org_err_exp_calc);
    ph_abs_err_exp_adv_max = std::max(ph_abs_err_exp_adv_max, ph_err_exp_adv);
    ph_abs_err_adv_max = std::max(ph_abs_err_adv_max, ph_err_adv_calc);
    ph_abs_err_exp_max = std::max(ph_abs_err_exp_max, ph_err_exp_calc);

    // This block prints the requested formatted text table with experimental, Ascani-advanced, and locally calculated values side by side.
    os << std::left
       << std::setw(8) << point.id
       << std::setw(16) << point.x_hac_aq_exp
       << std::setw(16) << point.Kaq_org_exp
       << std::setw(16) << point.Kaq_org_adv
       << std::setw(16) << predicted_point.Kaq_org
       << std::setw(18) << kaq_org_err_exp_adv
       << std::setw(18) << kaq_org_err_adv_calc
       << std::setw(18) << kaq_org_err_exp_calc
       << std::setw(12) << point.pH_exp
       << std::setw(12) << point.pH_adv
       << std::setw(12) << predicted_point.pH
       << std::setw(18) << ph_err_exp_adv
       << std::setw(18) << ph_err_adv_calc
       << std::setw(18) << ph_err_exp_calc
       << '\n';
    os.flush();

    // This block reports the completion of the current dataset point with the local model outputs already obtained.
    std::clog << "[table] end point=" << point.id
              << " K_calc=" << predicted_point.Kaq_org
              << " pH_calc=" << predicted_point.pH
              << "\n============================================================"
              << std::endl;
  }

  const auto n_points = std::max(points.size(), std::size_t{1});

  // This block explains the MAE definition used in the summary before reporting the aggregate diagnostics.
  os << '\n';
  os << "MAE definition\n";
  os << "  MAE = mean absolute error = (1/N) * sum_i |reference_i - value_i|\n";
  os << "  The suffix exp_adv means |exp - adv|, adv_calc means |adv - calc|, and exp_calc means |exp - calc|.\n";
  os << '\n';
  os << "**Summary**\n";
  os << "  n_points               = " << points.size() << '\n';
  os << "  Kaq_org_mae_exp_adv    = " << (kaq_org_abs_err_exp_adv_sum / static_cast<double>(n_points)) << '\n';
  os << "  Kaq_org_mae_adv_calc   = " << (kaq_org_abs_err_adv_sum / static_cast<double>(n_points)) << '\n';
  os << "  Kaq_org_mae_exp_calc   = " << (kaq_org_abs_err_exp_sum / static_cast<double>(n_points)) << '\n';
  os << "  Kaq_org_max_err_exp_adv= " << kaq_org_abs_err_exp_adv_max << '\n';
  os << "  Kaq_org_max_err_adv    = " << kaq_org_abs_err_adv_max << '\n';
  os << "  Kaq_org_max_err_exp    = " << kaq_org_abs_err_exp_max << '\n';
  os << "  pH_mae_exp_adv         = " << (ph_abs_err_exp_adv_sum / static_cast<double>(n_points)) << '\n';
  os << "  pH_mae_adv_calc        = " << (ph_abs_err_adv_sum / static_cast<double>(n_points)) << '\n';
  os << "  pH_mae_exp_calc        = " << (ph_abs_err_exp_sum / static_cast<double>(n_points)) << '\n';
  os << "  pH_max_err_exp_adv     = " << ph_abs_err_exp_adv_max << '\n';
  os << "  pH_max_err_adv         = " << ph_abs_err_adv_max << '\n';
  os << "  pH_max_err_exp         = " << ph_abs_err_exp_max << '\n';
  os.flush();
}

// This helper writes the descriptive header shared by the formatted output report and the persistent execution log.
auto write_case_description(std::ostream& os,
                            const String& reaction_db_path,
                            const String& pcsaft_db_path,
                            const String& tieline_validation_path,
                            const String& output_path,
                            double temperature_K,
                            double pressure_bar,
                            double pKa,
                            double lnKa) -> void
{
  os << "**Case Description**\n";
  os << "  System: water + toluene + acetic acid\n";
  os << "  Prediction mode: x_HAc,aq as input\n";
  os << "  Reaction database: " << reaction_db_path << '\n';
  os << "  Reaction database status: successfully loaded\n";
  os << "  PC-SAFT database: " << pcsaft_db_path << '\n';
  os << "  Tie-line dataset: " << tieline_validation_path << '\n';
  os << "  Output file: " << output_path << '\n';
  os << "  Temperature_K: " << temperature_K << '\n';
  os << "  Pressure_bar: " << pressure_bar << '\n';
  os << "  Acetic acid pKa: " << pKa << '\n';
  os << "  Acetic acid lnKa: " << lnKa << '\n';
  os << '\n';
}

// This helper writes the variable guide without the numerical table so the log file can remain descriptive before the execution trace begins.
auto write_variable_guide(std::ostream& os) -> void
{
  os << "**Variable Guide**\n";
  os << "  point: sequential identifier of the validation point.\n";
  os << "  x_HAc_aq: aqueous acetic-acid mole fraction used as model input.\n";
  os << "  K_exp: experimental partition coefficient reconstructed from Ziegenfuss and Maurer.\n";
  os << "  K_adv: ePC-SAFT advanced partition coefficient reported by Ascani 2022 SI.\n";
  os << "  K_calc: partition coefficient calculated by the present implementation.\n";
  os << "  err_exp_adv: absolute difference |K_exp - K_adv| or |pH_exp - pH_adv|.\n";
  os << "  err_adv_calc: absolute difference |K_adv - K_calc| or |pH_adv - pH_calc|.\n";
  os << "  err_exp_calc: absolute difference |K_exp - K_calc| or |pH_exp - pH_calc|.\n";
  os << "  pH_exp: experimental aqueous-phase pH from Ziegenfuss and Maurer.\n";
  os << "  pH_adv: aqueous-phase pH reported by Ascani 2022 SI.\n";
  os << "  pH_calc: aqueous-phase pH calculated by the present implementation.\n";
  os << '\n';
}

// This helper writes a variable guide tailored to the execution trace so the persistent log explains the meaning of each reported tag and iteration variable.
auto write_log_variable_guide(std::ostream& os) -> void
{
  os << "**Variable Guide**\n";
  os << "  [table] begin point: start of one dataset point identified by its sequential point index.\n";
  os << "  x_HAc_aq_input: aqueous acetic-acid mole fraction imposed as the target input for that point.\n";
  os << "  [x_input_match]: inverse search that adjusts the acid feed to match the target x_HAc_aq_input.\n";
  os << "  lower_feed, upper_feed, trial_feed: current acid-feed bracket and trial value used in the inverse search.\n";
  os << "  lower_error, upper_error: deviations between model x_HAc_aq and the target value at the current bracket bounds.\n";
  os << "  [comparison_point] acid_feed: direct flash solve executed for one specific reconstructed acid feed.\n";
  os << "  [coupled_lle] start mode=cold: coupled flash started from the default initialization with no reused previous solution.\n";
  os << "  [coupled_lle] start mode=warm: coupled flash started from a reused nearby converged solution.\n";
  os << "  [coupled_lle] outer_iter: outer fixed-point iteration that couples neutral LLE and aqueous chemistry.\n";
  os << "  max_change: largest state update between successive outer-loop iterates.\n";
  os << "  pH: current aqueous-phase pH at the end of the reported outer iteration.\n";
  os << "  [neutral_lle] iter: physical two-liquid iteration for the neutral-species split.\n";
  os << "  beta_org: organic-phase fraction returned by the neutral LLE step.\n";
  os << "  [aqueous:newton] iter: Newton iteration of the aqueous reactive closure.\n";
  os << "  residual_norm: maximum absolute residual of the two aqueous reaction equations.\n";
  os << "  xi_kw, xi_ka: reaction extents associated with water autoprotolysis and acetic-acid dissociation.\n";
  os << "  [table] end point: completion of one dataset point with the final K_calc and pH_calc for that point.\n";
  os << '\n';
}

// This helper reconstructs the aqueous neutral inventory on a 1 kg-water basis from one experimental tie-line.
auto build_aqueous_neutral_inventory_from_tieline(const Vec<String>& species_names,
                                                  const TieLineExperimentalPoint& point) -> Vec<double>
{
  Vec<double> n_aq(species_names.size(), 0.0);
  const auto idx_h2o = static_cast<std::size_t>(find_component_index(species_names, "H2O"));
  const auto idx_toluene = static_cast<std::size_t>(find_component_index(species_names, "Toluene"));
  const auto idx_hac = static_cast<std::size_t>(find_component_index(species_names, "AceticAcid"));
  n_aq[idx_h2o] = 1.0 / 0.01801528;
  n_aq[idx_toluene] = point.m_toluene_aq;
  n_aq[idx_hac] = point.m_hac_aq;
  return n_aq;
}

// This helper reconstructs the organic neutral inventory on a 1 kg-toluene basis from one experimental tie-line.
auto build_organic_inventory_from_tieline(const Vec<String>& species_names,
                                          const TieLineExperimentalPoint& point) -> Vec<double>
{
  Vec<double> n_org(species_names.size(), 0.0);
  const auto idx_h2o = static_cast<std::size_t>(find_component_index(species_names, "H2O"));
  const auto idx_toluene = static_cast<std::size_t>(find_component_index(species_names, "Toluene"));
  const auto idx_hac = static_cast<std::size_t>(find_component_index(species_names, "AceticAcid"));
  n_org[idx_h2o] = point.m_water_org;
  n_org[idx_toluene] = 1.0 / 0.0921405;
  n_org[idx_hac] = point.m_hac_org;
  return n_org;
}

// This helper turns one experimental tie-line into a pseudo-feed that lies on the same tie-line segment and can therefore be used in a direct flash solve.
auto build_pseudofeed_from_tieline(const Vec<String>& species_names,
                                   const TieLineExperimentalPoint& point) -> Vec<double>
{
  const auto n_aq = build_aqueous_neutral_inventory_from_tieline(species_names, point);
  const auto n_org = build_organic_inventory_from_tieline(species_names, point);
  Vec<double> feed(species_names.size(), 0.0);

  // This block combines the two experimental phase inventories into one overall feed that belongs to the same tie-line.
  for (auto i = std::size_t{0}; i < species_names.size(); ++i)
  {
    feed[i] = n_aq[i] + n_org[i];
  }

  return feed;
}

// This helper converts one experimental tie-line into a warm-start split for the coupled flash so the projected equilibrium stays close to the measured state.
auto build_split_guess_from_tieline(const Vec<String>& species_names,
                                    const TieLineExperimentalPoint& point) -> PhysicalSplitGuess
{
  PhysicalSplitGuess guess;
  guess.n_aq = build_aqueous_neutral_inventory_from_tieline(species_names, point);
  guess.n_org = build_organic_inventory_from_tieline(species_names, point);
  return guess;
}

// This helper finishes the common diagnostics for either an imposed or projected tie-line state.
auto finalize_tieline_validation_result(const Vec<String>& species_names,
                                        const TieLineExperimentalPoint& point,
                                        const AqueousReactiveState& aqueous_state,
                                        const Vec<double>& organic_state,
                                        const param& parameters,
                                        double T,
                                        double P) -> TieLineValidationResult
{
  TieLineValidationResult result;
  result.id = point.id;
  result.pH_exp = point.pH_exp;
  result.Kaq_org_exp = point.Kaq_org_exp;
  auto mutable_parameters = parameters;

  const auto idx_h2o = static_cast<std::size_t>(find_component_index(species_names, "H2O"));
  const auto idx_toluene = static_cast<std::size_t>(find_component_index(species_names, "Toluene"));
  const auto idx_hac = static_cast<std::size_t>(find_component_index(species_names, "AceticAcid"));
  const auto total_aq = std::accumulate(aqueous_state.n_aq.begin(), aqueous_state.n_aq.end(), 0.0);
  const auto total_org = std::accumulate(organic_state.begin(), organic_state.end(), 0.0);
  result.pH_model = aqueous_state.pH;
  result.x_hac_aq_model = aqueous_state.n_aq[idx_hac] / std::max(total_aq, 1.0e-30);
  result.x_hac_org_model = organic_state[idx_hac] / std::max(total_org, 1.0e-30);
  result.Kaq_org_model = result.x_hac_aq_model / std::max(result.x_hac_org_model, 1.0e-30);
  result.residual_kw = aqueous_state.lnQ_minus_lnK[0];
  result.residual_ka = aqueous_state.lnQ_minus_lnK[1];

  Vec<double> lnphi_aq;
  Vec<double> lnphi_org;
  Vec<double> dlnphi_dt;
  Vec<double> dlnphi_dp;
  Vec<double> dlnphi_dx;
  Vec<double> dlnphi_dn;

  // This block evaluates the neutral-component isofugacity residuals on the imposed tie-line to quantify physical consistency.
  calculate_fugCoeff_from_moles(
    0,
    false,
    aqueous_state.n_aq,
    T,
    P,
    lnphi_aq,
    dlnphi_dt,
    dlnphi_dp,
    dlnphi_dx,
    dlnphi_dn,
    mutable_parameters,
    nullptr,
    {},
    kij_water_toluene_acetic_acid,
    species_names);
  calculate_fugCoeff_from_moles(
    0,
    false,
    organic_state,
    T,
    P,
    lnphi_org,
    dlnphi_dt,
    dlnphi_dp,
    dlnphi_dx,
    dlnphi_dn,
    mutable_parameters,
    nullptr,
    {},
    kij_water_toluene_acetic_acid,
    species_names);

  // This block stores the species-wise isofugacity residuals so the dominant physical inconsistency can be identified quickly.
  const auto compute_iso_residual = [&](std::size_t idx) -> double
  {
    const auto x_aq = aqueous_state.n_aq[idx] / std::max(total_aq, 1.0e-30);
    const auto x_org = organic_state[idx] / std::max(total_org, 1.0e-30);
    return std::log(std::max(x_aq, 1.0e-30)) + lnphi_aq[idx]
      - std::log(std::max(x_org, 1.0e-30)) - lnphi_org[idx];
  };

  result.iso_residual_h2o = compute_iso_residual(idx_h2o);
  result.iso_residual_toluene = compute_iso_residual(idx_toluene);
  result.iso_residual_hac = compute_iso_residual(idx_hac);
  result.max_isofugacity_residual = std::max(
    std::abs(result.iso_residual_h2o),
    std::max(std::abs(result.iso_residual_toluene), std::abs(result.iso_residual_hac)));

  return result;
}

// This helper evaluates one experimental tie-line by imposing the measured phases directly and only solving the aqueous chemistry.
auto evaluate_imposed_experimental_tieline(const Vec<String>& species_names,
                                           const TieLineExperimentalPoint& point,
                                           const Vec<double>& lnK,
                                           const AqueousActivityReferences& refs,
                                           const param& parameters,
                                           double T,
                                           double P,
                                           const AqueousReactiveOptions& aqueous_options) -> TieLineValidationResult
{
  auto mutable_parameters = parameters;
  const auto neutral_aq = build_aqueous_neutral_inventory_from_tieline(species_names, point);
  const auto organic_state = build_organic_inventory_from_tieline(species_names, point);
  const auto aqueous_state = solve_aqueous_reactive_closure(
    species_names, neutral_aq, lnK, refs, mutable_parameters, T, P, aqueous_options);

  return finalize_tieline_validation_result(
    species_names, point, aqueous_state, organic_state, parameters, T, P);
}

// This helper evaluates one experimental tie-line by projecting it onto a model-consistent equilibrium state without requiring the original experimental feed.
auto evaluate_projected_experimental_tieline(const Vec<String>& species_names,
                                             const TieLineExperimentalPoint& point,
                                             const Vec<double>& lnK,
                                             const AqueousActivityReferences& refs,
                                             const param& parameters,
                                             double T,
                                             double P,
                                             const AqueousReactiveOptions& aqueous_options) -> TieLineValidationResult
{
  auto mutable_parameters = parameters;
  const auto pseudo_feed = build_pseudofeed_from_tieline(species_names, point);
  const auto split_guess = build_split_guess_from_tieline(species_names, point);

  CoupledReactiveLLEResult initial_guess;
  initial_guess.neutral_lle.split = split_guess;
  initial_guess.aqueous_state = solve_aqueous_reactive_closure(
    species_names, split_guess.n_aq, lnK, refs, mutable_parameters, T, P, aqueous_options);

  auto coupled = solve_coupled_reactive_lle(
    species_names, pseudo_feed, lnK, refs, parameters, T, P, aqueous_options, &initial_guess);
  coupled = refine_coupled_reactive_lle(
    species_names, pseudo_feed, lnK, refs, parameters, T, P, aqueous_options, coupled, 3);

  return finalize_tieline_validation_result(
    species_names, point, coupled.aqueous_state, coupled.neutral_lle.split.n_org, parameters, T, P);
}

// This helper prints a compact table for the tie-line validation mode and summarizes the pH and partition deviations.
auto print_tieline_validation_summary(const Vec<TieLineValidationResult>& results,
                                      std::ostream& os) -> void
{
  os << "Experimental tie-line validation (no TOA):\n";
  os << "  - note: pH_exp follows Ziegenfuss and Maurer Table 3; Ascani 2022 SI Table 12 has a transcription inconsistency in that sequence.\n";
  auto sum_abs_ph_rel = 0.0;
  auto sum_abs_k_rel = 0.0;
  auto max_abs_ph_error = 0.0;
  auto max_abs_k_error = 0.0;
  auto max_abs_iso_h2o = 0.0;
  auto max_abs_iso_toluene = 0.0;
  auto max_abs_iso_hac = 0.0;
  auto max_isofugacity_residual = 0.0;

  // This block prints one compact machine-friendly line per point so the validation output is easy to diff and promote to a baseline.
  os << "Tie-line validation rows:\n";
  os << "  - columns=point,pH_exp,pH_model,pH_abs_error,pH_rel_error,K_exp,K_model,K_abs_error,K_rel_error,x_HAc_aq_model,x_HAc_org_model,residual_Kw,residual_Ka,iso_H2O,iso_Toluene,iso_HAc,max_iso_residual\n";

  for (const auto& result : results)
  {
    const auto ph_abs_error = std::abs(result.pH_model - result.pH_exp);
    const auto ph_rel_error = ph_abs_error / std::max(std::abs(result.pH_exp), 1.0e-30);
    const auto k_abs_error = std::abs(result.Kaq_org_model - result.Kaq_org_exp);
    const auto k_rel_error = k_abs_error / std::max(std::abs(result.Kaq_org_exp), 1.0e-30);
    sum_abs_ph_rel += ph_rel_error;
    sum_abs_k_rel += k_rel_error;
    max_abs_ph_error = std::max(max_abs_ph_error, ph_abs_error);
    max_abs_k_error = std::max(max_abs_k_error, k_abs_error);
    max_abs_iso_h2o = std::max(max_abs_iso_h2o, std::abs(result.iso_residual_h2o));
    max_abs_iso_toluene = std::max(max_abs_iso_toluene, std::abs(result.iso_residual_toluene));
    max_abs_iso_hac = std::max(max_abs_iso_hac, std::abs(result.iso_residual_hac));
    max_isofugacity_residual = std::max(max_isofugacity_residual, result.max_isofugacity_residual);

    os << "  - row="
       << result.id
       << "," << result.pH_exp
       << "," << result.pH_model
       << "," << ph_abs_error
       << "," << ph_rel_error
       << "," << result.Kaq_org_exp
       << "," << result.Kaq_org_model
       << "," << k_abs_error
       << "," << k_rel_error
       << "," << result.x_hac_aq_model
       << "," << result.x_hac_org_model
       << "," << result.residual_kw
       << "," << result.residual_ka
       << "," << result.iso_residual_h2o
       << "," << result.iso_residual_toluene
       << "," << result.iso_residual_hac
       << "," << result.max_isofugacity_residual
       << '\n';
  }

  const auto count = std::max<std::size_t>(results.size(), 1);
  os << "Tie-line validation summary:\n";
  os << "  - pH_AARD_percent=" << 100.0 * sum_abs_ph_rel / static_cast<double>(count) << '\n';
  os << "  - Kaq_org_AARD_percent=" << 100.0 * sum_abs_k_rel / static_cast<double>(count) << '\n';
  os << "  - max_abs_pH_error=" << max_abs_ph_error << '\n';
  os << "  - max_abs_Kaq_org_error=" << max_abs_k_error << '\n';
  os << "  - max_abs_iso_residual_H2O=" << max_abs_iso_h2o << '\n';
  os << "  - max_abs_iso_residual_Toluene=" << max_abs_iso_toluene << '\n';
  os << "  - max_abs_iso_residual_HAc=" << max_abs_iso_hac << '\n';
  os << "  - max_isofugacity_residual=" << max_isofugacity_residual << '\n';
}
}

int main()
{
  try
  {
    // This block starts a monotonic timer so the total execution time of the case can be reported at the end of the output summary.
    const auto execution_start = std::chrono::steady_clock::now();

    // This block silences the reaction-database loader on the terminal because the runtime screen should stay minimal.
    std::ostringstream reaction_loader_log;

    // This block defines the reaction database, thermodynamic database, and the minimal species set for the acetic-acid case.
    const String reaction_db_path = "WaterTolueneAceticAcidEquilibrium.json";
    const String pcsaft_db_path = "../../../../../databases/pcsaft/ascani2022.yaml";
    const String tieline_validation_path = "ziegenfuss_maurer_1994_no_toa_validation.yaml";
    const auto run_suffix = build_run_timestamp_suffix();
    const String output_path = "main_" + run_suffix + ".out";
    const String log_path = "main_" + run_suffix + ".log";
    const double acetic_acid_pKa = 4.76;
    const double T_ref_K = 298.15;
    const Vec<double> feed_moles = {0.90, 0.08, 0.02, 0.0, 0.0, 0.0};
    const AqueousReactiveOptions aqueous_reactive_options{};
    const Vec<String> species_names = {
      "H2O", "Toluene", "AceticAcid", "H+", "OH-", "Ac-"
    };

    // This block loads the reaction set used later by the reactive LLE implementation.
    auto reaction_set = load_reaction_database(
      reaction_db_path, reaction_loader_log, false);

    // This block allocates and fills the PC-SAFT parameter container for the molecular and ionic species of the case.
    param parameters;
    parameters.set_elements_size_ion(static_cast<int>(species_names.size()));

    // This block reads the PC-SAFT entries from the Ascani 2022 database into the local parameter container.
    Vec<String> pcsaft_type(species_names.size());
    auto pcsaft_type_map = build_pcsaft_type_map();
    read_pcsaft_database(
      static_cast<int>(species_names.size()),
      species_names,
      pcsaft_db_path,
      pcsaft_type_map,
      pcsaft_type,
      parameters);

    // This block computes the constant lnKa that will be used by the future reactive solver for acetic-acid dissociation.
    const double lnKa_acetic = lnK_from_constant_pKa(acetic_acid_pKa);
    const auto reaction_lnK = build_reaction_lnK(reaction_set, T_ref_K, 1.0e5, lnKa_acetic);

    // This block builds the first physical aqueous/organic split guess for the neutral species of the case.
    const auto initial_split = build_initial_physical_split_guess(species_names, feed_moles);

    // This block constructs the aqueous reference state used by the rational activity model for ions and neutral solutes.
    const auto aqueous_refs = build_aqueous_activity_references(species_names, parameters, T_ref_K, 1.0e5);

    // This block loads the dataset and runs the only supported workflow: x_HAc,aq as input with Kaq/org and pH as model outputs.
    auto validation_points = load_tieline_validation_points(tieline_validation_path);
    inject_ascani_adv_reference_data(validation_points);

    // This block opens the log file and redirects std::clog so the detailed progression diagnostics are persisted outside the terminal.
    std::ofstream log_stream(log_path);
    if (!log_stream)
    {
      throw std::runtime_error("Could not open log file: " + std::string(log_path));
    }
    // This guard restores the original std::clog buffer before log_stream is destroyed; leaving it dangling made
    // the program crash with SIGSEGV when the standard streams were flushed at process exit.
    struct ClogRestore
    {
      std::streambuf* previous;
      ~ClogRestore() { std::clog.rdbuf(previous); }
    } clog_restore{std::clog.rdbuf(log_stream.rdbuf())};

    // This block opens the text output file that stores the full formatted results of the simulation.
    std::ofstream output_stream(output_path);
    if (!output_stream)
    {
      throw std::runtime_error("Could not open output file: " + std::string(output_path));
    }

    // This block prints the only terminal-facing description requested for the run before the per-point progression starts.
    std::cout << "Case: water + toluene + acetic acid | x_HAc,aq-driven prediction\n";
    std::cout.flush();

    // This block writes the shared descriptive sections to the output report before the numerical results table is appended.
    write_case_description(
      output_stream,
      reaction_db_path,
      pcsaft_db_path,
      tieline_validation_path,
      output_path,
      T_ref_K,
      1.0,
      acetic_acid_pKa,
      lnKa_acetic);

    // This block writes the same descriptive sections to the execution log before the iteration trace begins.
    write_case_description(
      log_stream,
      reaction_db_path,
      pcsaft_db_path,
      tieline_validation_path,
      log_path,
      T_ref_K,
      1.0,
      acetic_acid_pKa,
      lnKa_acetic);
    write_log_variable_guide(log_stream);
    log_stream << "**Execution Trace**\n\n";
    log_stream.flush();
    print_xaq_prediction_rows(
      validation_points,
      species_names,
      feed_moles,
      reaction_lnK,
      aqueous_refs,
      parameters,
      T_ref_K,
      1.0e5,
      aqueous_reactive_options,
      output_stream,
      std::cout);

    // This block appends the total case execution time at the end of the summary section in the formatted output report.
    const auto execution_end = std::chrono::steady_clock::now();
    const auto execution_time_seconds = std::chrono::duration<double>(execution_end - execution_start).count();
    output_stream << "  execution_time_seconds = " << execution_time_seconds << '\n';
    output_stream.flush();

  }
  catch (const std::exception& e)
  {
    // This block surfaces initialization errors with a simple non-zero exit status for the example executable.
    std::cerr << "Error: " << e.what() << '\n';
    return 1;
  }

  // This block returns success when the reaction set and thermodynamic database are loaded consistently.
  return 0;
}
