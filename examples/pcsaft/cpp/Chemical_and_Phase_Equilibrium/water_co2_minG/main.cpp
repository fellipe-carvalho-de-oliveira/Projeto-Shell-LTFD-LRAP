#include "../../../../../PCSAFT/PCSAFT.hpp"
#include "../../../../../databases/pcsaft/reading.hpp"
#include "../../../../../Utilities/equilibrium/equilibrium.hpp"
#include "../../../../../Utilities/equilibrium/reaction.hpp"
#include <string_view>
#include "../../../../../Utilities/equilibrium/reactive_gibbs_polish.hpp"

#include <numeric>

/* Falta  implementar:
 - resolver sistema de equações lineares para equilíbrio químico e de fases dos artigos duan2008 
 Ascani2022
*/


struct ElementTotals { double C{0.0}, H{0.0}, O{0.0}; };

auto compute_element_totals_in_liquid(const Vec<double>& n) -> ElementTotals
{
  ElementTotals t{};

  // H2O
  t.H += 2.0 * n[0];
  t.O += 1.0 * n[0];

  // CO2
  if (n.size() > 1)
  {
    t.C += 1.0 * n[1];
    t.O += 2.0 * n[1];
  }

  // H+
  if (n.size() > 2) t.H += n[2];

  // OH-
  if (n.size() > 3)
  {
    t.H += n[3];
    t.O += n[3];
  }

  // HCO3-
  if (n.size() > 4)
  {
    t.C += n[4];
    t.H += n[4];
    t.O += 3.0 * n[4];
  }

  // CO3^2-
  if (n.size() > 5)
  {
    t.C += n[5];
    t.O += 3.0 * n[5];
  }

  return t;
}

static inline auto compute_element_totals_in_vapor(const Vec<String>& species_names_vap,
                                                   const Vec<double>& n_vap) -> ElementTotals
{
  ElementTotals t{};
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

struct PhysicalStateCheck
{
  bool ok{true};
  String reason;
  double charge{0.0};
  double max_element_imbalance{0.0};
};

static inline auto validate_carbonate_liquid_state(const Vec<double>& n_liq,
                                                   const ElementTotals& reference_totals,
                                                   double element_tolerance,
                                                   double charge_tolerance) -> PhysicalStateCheck
{
  PhysicalStateCheck check{};
  for (double value : n_liq)
  {
    if (!std::isfinite(value) || value < 0.0)
    {
      check.ok = false;
      check.reason = "moles nao finitos ou negativos na fase liquida";
      return check;
    }
  }
  if (!(n_liq[0] > 0.0))
  {
    check.ok = false;
    check.reason = "fase liquida sem agua positiva";
    return check;
  }

  const auto totals = compute_element_totals_in_liquid(n_liq);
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

  check.charge = n_liq[2] - n_liq[3] - n_liq[4] - 2.0 * n_liq[5];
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

static inline std::size_t find_species_index(const Vec<String>& species_names,
                                             const String& species_name)
{
  const auto it = std::find(species_names.begin(), species_names.end(), species_name);
  return (it == species_names.end())
    ? std::numeric_limits<std::size_t>::max()
    : static_cast<std::size_t>(std::distance(species_names.begin(), it));
}

static inline auto expected_liquid_phase_for_solver_species(const String& species_name) -> Phase
{
  if (species_name == "H2O") return Phase::l;
  return Phase::aq;
}

static inline auto canonical_species_key_for_alignment(const String& species_token,
                                                       bool require_phase) -> String
{
  const auto parsed = parse_species_token(species_token);
  const auto phase = require_phase ? parsed.phase : expected_liquid_phase_for_solver_species(parsed.original);
  const auto charge = parsed.has_charge ? parsed.charge : 0;
  return format_species_nocaret(parsed.name, charge, phase);
}

static inline double compute_charge_scale(const Vec<double>& n_liq)
{
  return std::abs(n_liq[2]) + std::abs(n_liq[3]) + std::abs(n_liq[4]) + 2.0 * std::abs(n_liq[5]);
}

enum class CarbonateReactionKind { Kw, K1, K2, Unknown };

static auto has_species_amount(const Vec<SpeciesAmount>& species,
                               const String& name,
                               Phase phase,
                               int charge,
                               double nu = 1.0) -> bool
{
  return std::any_of(species.begin(), species.end(), [&](const SpeciesAmount& s)
  {
    return s.name == name && s.phase == phase && s.charge == charge && std::abs(s.nu - nu) < 1e-12;
  });
}

static auto classify_carbonate_reaction(const Reaction& reaction) -> CarbonateReactionKind
{
  const auto& reactants = reaction.reactants;
  const auto& products = reaction.products;

  const auto is_kw =
    reactants.size() == 1 && products.size() == 2 &&
    has_species_amount(reactants, "H2O", Phase::l, 0) &&
    has_species_amount(products, "H", Phase::aq, +1) &&
    has_species_amount(products, "OH", Phase::aq, -1);
  if (is_kw) return CarbonateReactionKind::Kw;

  const auto is_k1 =
    reactants.size() == 2 && products.size() == 2 &&
    has_species_amount(reactants, "CO2", Phase::aq, 0) &&
    has_species_amount(reactants, "H2O", Phase::l, 0) &&
    has_species_amount(products, "HCO3", Phase::aq, -1) &&
    has_species_amount(products, "H", Phase::aq, +1);
  if (is_k1) return CarbonateReactionKind::K1;

  const auto is_k2 =
    reactants.size() == 1 && products.size() == 2 &&
    has_species_amount(reactants, "HCO3", Phase::aq, -1) &&
    has_species_amount(products, "CO3", Phase::aq, -2) &&
    has_species_amount(products, "H", Phase::aq, +1);
  if (is_k2) return CarbonateReactionKind::K2;

  return CarbonateReactionKind::Unknown;
}

// Pressão Ps da água (bar) usada nas correções de Duan 2008.
// Para T < 373.15 K, Ps = 1 bar.
// Para T >= 373.15 K, Ps = pressão de saturação da água via IAPWS-IF97.
// Fórmulas IF97 (Saturation-Pressure Eq.):
// θ = Ts/T* + n9 / ((Ts/T*) - n10)  com  p* = 1 MPa, T* = 1 K  (=> Ts/T* = Ts)
// A = θ^2 + n1 θ + n2
// B = n3 θ^2 + n4 θ + n5
// C = n6 θ^2 + n7 θ + n8
// (ps / p*) = [ 2 C / ( -B + sqrt(B^2 - 4 A C) ) ]^4
// Retorna Ps em bar.
// Faixa de validade da rama IF97: 273.15 K ≤ T ≤ 647.096 K
auto water_psat_bar(double Ts_K, double &psat_bar) -> void
{
    if (Ts_K <= 0.0)
        throw std::invalid_argument("water_psat_bar: Ts deve ser > 0 K.");

    if (Ts_K < 373.15)
    {
        psat_bar = 1.0;
        return;
    }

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

// Verifica a rama IF97 de Ps(T) em 3 pontos de referência.
// Imprime uma tabelinha com erro absoluto e relativo.
// Tol. padrão bem apertada (resultados IF97 costumam bater ~1e-10 relativo).
auto verify_water_psat(std::ostream& os = std::cout,
                              double tol_rel = 1e-8,
                              double tol_abs = 0.0) -> void
{
    struct Case { double T_K; double ps_ref_MPa; };
    const std::vector<Case> tests = {
        {373.15, 0.101417978e+0}, // 0.101417978 MPa
        {500.0, 0.263889776e+1}, // 2.63889776 MPa
        {600.0, 0.123443146e+2}  // 12.3443146 MPa
    };

    os << "\n===== Verificacao da rama IF97 de Ps(T) =====\n";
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

  Vec<double> n_liq(ncompLiq, 0.0), n_vap(ncompEqui, 0.0);
  Vec<double> x_liq(ncompLiq, 0.0), x_vap(ncompEqui, 0.0);
  Vec<double> mu_liq(ncompLiq, 0.0), mu_vap(ncompEqui, 0.0);
  Vec<double> dmuL(ncompLiq * ncompLiq, 0.0), dmuV(ncompEqui * ncompEqui, 0.0);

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

    fout.open(log_name, std::ios::app);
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

struct MinGConstraintData;

struct MinGData
{
  explicit MinGData(std::ostream& os = std::cout) : out_file(os) {}

  double T{298.15};
  double P{1.e5};
  double Pref{1.e5};
  int co2_index{1};
  int water_index{0};
  const Vec<double>* mu_std_liq{nullptr};
  const Vec<double>* mu_std_vap{nullptr};
  const Vec<double>* total_targets{nullptr}; // ordem: C,H,O
  const ReactionSet* reaction_set{nullptr};
  const StoichSystem* stoich_sys{nullptr};
  const Vec<String>* species_liq{nullptr};
  const Vec<String>* species_vap{nullptr};
  param* parameters_Liq{nullptr};
  param* parameters_Vap{nullptr};
  const Vec<Pair<String,int>>* SigmaComponents_Liq{nullptr};
  const Vec<Pair<String,int>>* SigmaComponents_Vap{nullptr};
  pcsaft_par_as_func_of_T sigma_function_of_T{nullptr};
  kij_as_func_of_T kij_function_of_T{nullptr};
  double lnphi_pure_water{0.0};
  Vec<double> infinite_dilution_ln_fugacities;
  std::ostream& out_file;
  String out_filename{};
  bool print_log{};                            // Flag for debugging NLOPT
  double bestFobj{};                           // Best objective function value
  int bestIter{};                              // Best iteration number
  int print_interval{};
  String algo_name;
  MinGConstraintData* constraint_data{nullptr};
};

struct MinGConstraintData
{
  MinGData* ctx{nullptr};
  ElementTotals totals_target{};
  std::vector<int> active_balance_rows;
};

// Restrição: x_H2O^L >= 0.5 considerando TODAS as espécies do líquido (inclui íons)
// NLopt: inequality => result[0] <= 0
static void xH2O_ge_50pct_full(unsigned m, double* result, unsigned n,
                              const double* var, double* grad, void* data)
{
  (void)m;
  auto* ctx = static_cast<MinGData*>(data);

  const std::size_t ncomp_liq = ctx->species_liq->size(); // número de variáveis do bloco líquido
  const std::size_t iH2O      = static_cast<std::size_t>(ctx->water_index);

  // soma de moles do líquido (inclui íons)
  double nL_tot = 0.0;
  for (std::size_t i = 0; i < ncomp_liq; ++i) nL_tot += var[i];

  // proteção: se o total líquido estiver não-positivo, marca violação forte
  if (!(nL_tot > 0.0)) {
    result[0] = 1e6; // violado
    if (grad) std::fill(grad, grad + n, 0.0);
    return;
  }

  const double nH2O_L = var[iH2O];

  // f(x) = 0.5*sum_liq - nH2O_L  <= 0  <=>  nH2O_L/sum_liq >= 0.5
  result[0] = 0.5 * nL_tot - nH2O_L;

  if (grad)
  {
    std::fill(grad, grad + n, 0.0);

    // derivadas no bloco líquido
    for (std::size_t j = 0; j < ncomp_liq; ++j)
      grad[j] = 0.5;

    grad[iH2O] -= 1.0; // 0.5 - 1 = -0.5

    // bloco vapor: já está zerado (j >= ncomp_liq)
  }
}


static void compute_vapor_activities(
  Vec<double>& activities,
  Vec<double>& DactivitiesDn,
  const Vec<String>& components,
  const Vec<double>& n_vap,
  double Pref,
  double T,
  double P,
  param& parameters_Vap,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>>& SigmaComponents_Vap,
  kij_as_func_of_T kij_function_of_T)
{
  const auto ncomp_vap = static_cast<int>(n_vap.size());
  activities.assign(ncomp_vap, 0.0);
  DactivitiesDn.assign(ncomp_vap * ncomp_vap, 0.0);
  Vec<double> x(ncomp_vap, 0.0), ln_fug_coeff(ncomp_vap, 0.0), dummy_dt(ncomp_vap, 0.0),
    dummy_dp(ncomp_vap, 0.0), dummy_dx(ncomp_vap * ncomp_vap, 0.0), DlnFugCoeffDn(ncomp_vap * ncomp_vap, 0.0);

  const auto flagPhase = 1; // vapor
  const auto calculate_derivatives = true;
  calculate_fugCoeff_from_moles(flagPhase, calculate_derivatives, n_vap, T, P, ln_fug_coeff,
    dummy_dt, dummy_dp, dummy_dx, DlnFugCoeffDn, parameters_Vap, sigma_function_of_T,
    SigmaComponents_Vap, kij_function_of_T, components);

  double n_tot = 0.0;
  for (auto ni : n_vap) n_tot += ni;
  if (n_tot <= 0.0) throw std::runtime_error("Total de moles na fase vapor não pode ser nulo.");

  const auto inv_n_tot = 1.0 / n_tot;
  const auto pressure_ratio = P / Pref;

  for (auto i = 0; i < ncomp_vap; ++i)
  {
    x[i] = n_vap[i] * inv_n_tot;
    activities[i] = std::exp(ln_fug_coeff[i]) * x[i] * pressure_ratio;

    for (auto j = 0; j < ncomp_vap; ++j)
    {
      const double dxi_dnj = ((j == i ? 1.0 : 0.0) - x[i]) * inv_n_tot;
      const double dln_xi_dn = x[i] > 0.0 ? dxi_dnj / x[i] : 0.0;
      const double dln_activity_dn = DlnFugCoeffDn[j + i * ncomp_vap] + dln_xi_dn;

      DactivitiesDn[j + i * ncomp_vap] = activities[i] * dln_activity_dn;
    }
  }
}

auto compute_liquid_activities2(
  Vec<double> &activities,
  Vec<double> &DactivitiesDn,  
  const Vec<String> &components_Liq,
  const Vec<double> &n_liq,
  double lnphi_pure_water,
  const Vec<double> &infinite_dilution_ln_fugacity,
  int co2_index,
  int water_index,
  double T,
  double P,
  double Pref,
  param &parameters_Liq,
  pcsaft_par_as_func_of_T sigma_function_of_T,
  const Vec<Pair<String, int>> &SigmaComponents_Liq,
  kij_as_func_of_T kij_function_of_T) -> void
{
  const auto ncomp_liq = static_cast<int>(n_liq.size());
  activities.assign(ncomp_liq, 1.0);
  DactivitiesDn.assign(ncomp_liq * ncomp_liq, 0.0);
  Vec<double> x(ncomp_liq, 0.0), ln_fug_coeff(ncomp_liq, 0.0), dummy_dt(ncomp_liq, 0.0),
    dummy_dp(ncomp_liq, 0.0), dummy_dx(ncomp_liq * ncomp_liq, 0.0), DlnFugCoeffDn(ncomp_liq * ncomp_liq, 0.0);

  auto flagPhase = 0; // liquid
  auto calculate_derivatives = true;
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

  auto inv_n_total = 1.0 / n_total;
  constexpr double water_molar_mass = 0.01801528; // kg/mol

  for (auto i = 0; i < ncomp_liq; ++i)
  {
    auto is_water = (i == water_index);
    double lnphi_ref = 0.0, ln_gamma = 0.0, molality = 0.0, waterMass_kg = 0.0;

    if (is_water)
    {
      // a_w^L = (phi_w(mix) * x_w * P) / (phi_w(puro) * 1 * P)
      //      = exp(lnphi_mix - lnphi_pure) * x_w
      activities[i] = std::exp(ln_fug_coeff[i] - lnphi_pure_water) * x[i];
    }
    else
    {
      lnphi_ref = infinite_dilution_ln_fugacity[i];
      ln_gamma = (ln_fug_coeff[i] - lnphi_ref) + std::log(x[water_index]);// + std::log(water_molar_mass);
      waterMass_kg = n_liq[water_index] * water_molar_mass; // kg
      molality = n_liq[i] / waterMass_kg; // mol/kg
      activities[i] = std::exp(ln_gamma) * molality / 1.0; // molality_ref = 1.0
    }

    for (auto j = 0; j < ncomp_liq; ++j)
    {
      auto dln_gamma_dn = DlnFugCoeffDn[j + i * ncomp_liq];

      if (is_water)
      {
        const double dxi_dnj = ((j == i ? 1.0 : 0.0) - x[i]) * inv_n_total;
        const double dln_xi_dn = x[i] > 0.0 ? dxi_dnj / x[i] : 0.0;
        const double dln_activity_dn = dln_gamma_dn + dln_xi_dn;

        DactivitiesDn[j + i * ncomp_liq] = activities[i] * dln_activity_dn;
      }
      else
      {
        const double safe_x_water = std::max(x[water_index], 1e-30);
        const double dx_water_dnj = ((j == water_index ? 1.0 : 0.0) - x[water_index]) * inv_n_total;
        dln_gamma_dn += dx_water_dnj / safe_x_water;

        const double denom = n_liq[water_index] * water_molar_mass;
        if (denom <= 0.0)
        {
          throw std::runtime_error("Massa de água não positiva ao calcular a molalidade.");
        }

        const double dmolality_dnj = ( (j == i ? 1.0 : 0.0) / denom )
          - (n_liq[i] / (water_molar_mass * n_liq[water_index] * n_liq[water_index])) * (j == water_index ? 1.0 : 0.0);

        const double dln_molality_dn = molality > 0.0 ? dmolality_dnj / molality : 0.0;
        const double dln_activity_dn = dln_gamma_dn + dln_molality_dn;

        DactivitiesDn[j + i * ncomp_liq] = activities[i] * dln_activity_dn;
      }
    }
  }
}

static void balance_and_charge_constraints(unsigned m, double* result, unsigned n,
  const double* x, double* grad, void* data)
{
  (void)n;
  auto* cdata = static_cast<MinGConstraintData*>(data);
  const auto ncomp_liq = cdata->ctx->species_liq->size();
  const auto ncomp_vap = cdata->ctx->species_vap->size();

  Vec<double> n_liq(ncomp_liq, 0.0), n_vap(ncomp_vap, 0.0);
  for (std::size_t i = 0; i < ncomp_liq; ++i) n_liq[i] = x[i];
  for (std::size_t i = 0; i < ncomp_vap; ++i) n_vap[i] = x[ncomp_liq + i];

  auto totals_liq = compute_element_totals_in_liquid(n_liq);
  ElementTotals totals_vap{};
  totals_vap.H += 2.0 * n_vap[0];
  totals_vap.O += 1.0 * n_vap[0];
  totals_vap.C += 1.0 * n_vap[1];
  totals_vap.O += 2.0 * n_vap[1];

  std::size_t row = 0;
  for (int idx : cdata->active_balance_rows)
  {
    switch (idx)
    {
      case 0: result[row++] = (totals_liq.C + totals_vap.C) - cdata->totals_target.C; break;
      case 1: result[row++] = (totals_liq.H + totals_vap.H) - cdata->totals_target.H; break;
      case 2: result[row++] = (totals_liq.O + totals_vap.O) - cdata->totals_target.O; break;
      case 3:
      {
        double total_charge = 0.0;
        is_electroneutral(n_liq, *cdata->ctx->stoich_sys, *cdata->ctx->reaction_set,
          *cdata->ctx->species_liq, total_charge, 0.0);
        result[row++] = total_charge;
        break;
      }
      default: break;
    }
  }

  if (grad)
  {
    std::fill(grad, grad + m * n, 0.0);

    std::size_t row = 0;
    for (int idx : cdata->active_balance_rows)
    {
      const auto base = row * n;

      switch (idx)
      {
        case 0: // balanço de Carbono
          grad[base + 1] = 1.0;                    // CO2(aq)
          grad[base + 4] = 1.0;                    // HCO3-(aq)
          grad[base + 5] = 1.0;                    // CO3-2(aq)
          grad[base + ncomp_liq + 1] = 1.0;        // CO2(g)
          break;

        case 1: // balanço de Hidrogênio
          grad[base + 0] = 2.0;                    // H2O(l)
          grad[base + 2] = 1.0;                    // H+(aq)
          grad[base + 3] = 1.0;                    // OH-(aq)
          grad[base + 4] = 1.0;                    // HCO3-(aq)
          grad[base + ncomp_liq + 0] = 2.0;        // H2O(g)
          break;

        case 2: // balanço de Oxigênio
          grad[base + 0] = 1.0;                    // H2O(l)
          grad[base + 1] = 2.0;                    // CO2(aq)
          grad[base + 3] = 1.0;                    // OH-(aq)
          grad[base + 4] = 3.0;                    // HCO3-(aq)
          grad[base + 5] = 3.0;                    // CO3-2(aq)
          grad[base + ncomp_liq + 0] = 1.0;        // H2O(g)
          grad[base + ncomp_liq + 1] = 2.0;        // CO2(g)
          break;

        case 3: // eletroneutralidade
          grad[base + 2] = 1.0;                    // H+
          grad[base + 3] = -1.0;                   // OH-
          grad[base + 4] = -1.0;                   // HCO3-
          grad[base + 5] = -2.0;                   // CO3-2
          break;

        default:
          break;
      }

      ++row;
    }
  }
}

static double gibbs_objective_Ions(const Vec<double> &var, Vec<double> &grad, void *data)
{
  auto* ctx = static_cast<MinGData*>(data);
  const auto ncomp_liq = ctx->species_liq->size();
  const auto ncomp_vap = ctx->species_vap->size();
  auto ncompEqui = ncomp_vap;

  Vec<double> n_liq(ncomp_liq, 0.0), n_vap(ncomp_vap, 0.0);
  for (std::size_t i = 0; i < ncomp_liq; ++i) n_liq[i] = var[i];
  for (std::size_t i = 0; i < ncomp_vap; ++i) n_vap[i] = var[ncomp_liq + i];

  // Guardas de robustez:
  // Não deixe compute_vapor_activities lançar exceção.
  auto sum_liq = 0.0, sum_vap = 0.0;
  for (auto ni : n_liq) sum_liq += ni;
  for (auto ni : n_vap) sum_vap += ni;

  if (!(sum_liq > 0.0) || !(sum_vap > 0.0)) return 1e50;

  /// também evita moles negativos por exploração do algoritmo (mesmo com bounds, pode ocorrer por ruído numérico)
  for (auto ni : n_liq) if (ni < -1e-16) return 1e50;
  for (auto ni : n_vap) if (ni < -1e-16) return 1e50;

 /* // verifica se a fração molar da água é maior que 50% no líquido
  auto xH2O_liq = (sum_liq > 0.0) ? n_liq[ctx->water_index] / sum_liq : 0.0;  
  if (xH2O_liq < 0.5) return 1.e20;

  // verifica se a fração molar do CO2 é maior que 50% no vapor
  auto xH2O_vap = (sum_vap > 0.0) ? n_vap[ctx->water_index] / sum_vap : 0.0;  
  if (xH2O_vap > 0.5) return 1.e20;*/

  Vec<double> activities_liq(ncomp_liq, 0.0), Dactivities_liq(ncomp_liq * ncomp_liq, 0.0);

  compute_liquid_activities2(activities_liq, Dactivities_liq, *ctx->species_liq, n_liq,
    ctx->lnphi_pure_water, ctx->infinite_dilution_ln_fugacities, ctx->co2_index,
    ctx->water_index, ctx->T, ctx->P, ctx->Pref, *ctx->parameters_Liq, ctx->sigma_function_of_T,
    *ctx->SigmaComponents_Liq, ctx->kij_function_of_T);

  Vec<double> activities_vap(ncomp_vap, 0.0), Dactivities_vap(ncomp_vap * ncomp_vap, 0.0);

  compute_vapor_activities(activities_vap, Dactivities_vap, *ctx->species_vap, n_vap,
    ctx->Pref, ctx->T, ctx->P, *ctx->parameters_Vap, ctx->sigma_function_of_T,
    *ctx->SigmaComponents_Vap, ctx->kij_function_of_T);

  double G = 0.0;
  const auto& muL = *ctx->mu_std_liq;
  for (std::size_t i = 0; i < ncomp_liq; ++i)
  {
    double mu = muL[i] + R * ctx->T * std::log(std::max(activities_liq[i], 1e-50));
    G += n_liq[i] * mu;
  }

  const auto& muV = *ctx->mu_std_vap;
  for (std::size_t i = 0; i < ncomp_vap; ++i)
  {
    double mu = muV[i] + R * ctx->T * std::log(std::max(activities_vap[i], 1e-50));
    G += n_vap[i] * mu;
  }

  if (!grad.empty())
  {
    grad.assign(var.size(), 0.0);
    const double RT = R * ctx->T;
    constexpr double a_floor = 1e-50;

    // --------- Líquido ----------
    for (std::size_t j = 0; j < ncomp_liq; ++j)
    {
      const double a_j = std::max(activities_liq[j], a_floor);

      // termo direto: mu_std_j + RT ln(a_j)
      double dG_dnj = muL[j] + RT * std::log(a_j);

      // termo de acoplamento: sum_i n_i * RT/a_i * da_i/dn_j
      for (std::size_t i = 0; i < ncomp_liq; ++i)
      {
        const double a_i_raw = activities_liq[i];
        const double a_i = std::max(a_i_raw, a_floor);

        // opcional (recomendado): se você "trava" a_i no piso, zera a derivada
        const double mask = (a_i_raw > a_floor) ? 1.0 : 0.0;

        const double da_i_dnj = Dactivities_liq[i * ncomp_liq + j]; // <-- veja nota abaixo
        dG_dnj += n_liq[i] * (RT * mask * da_i_dnj / a_i);
      }

      grad[j] = dG_dnj;
    }

    // --------- Vapor ----------
    for (std::size_t j = 0; j < ncomp_vap; ++j)
    {
      const double a_j = std::max(activities_vap[j], a_floor);

      double dG_dnj = muV[j] + RT * std::log(a_j);

      for (std::size_t i = 0; i < ncomp_vap; ++i)
      {
        const double a_i_raw = activities_vap[i];
        const double a_i = std::max(a_i_raw, a_floor);
        const double mask = (a_i_raw > a_floor) ? 1.0 : 0.0;

        const double da_i_dnj = Dactivities_vap[i * ncomp_vap + j];
        dG_dnj += n_vap[i] * (RT * mask * da_i_dnj / a_i);
      }

      grad[ncomp_liq + j] = dG_dnj;
    }
  }

  if (ctx->print_log)
  {
    static long long iter = 0;
    static bool header_once = false;
    static String last_algo = "";
    static String last_case = "";

    // Identifica o caso atual (T/P/arquivo). Se mudar, reinicia o contador e força novo cabeçalho.
    const String case_id = ctx->out_filename + "|" + std::to_string(ctx->T) + "|" + std::to_string(ctx->P);
    if (case_id != last_case)
    {
      header_once = false;
      iter = 0;
      last_algo = ctx->algo_name;
      last_case = case_id;
    }

    // resíduos físicos (voláteis): r[j] = mu_liq(j) - mu_vap(j) com mu = mu° + RT ln(a)
    Vec<double> r(ncompEqui, 0.0);
    for (int j = 0; j < ncompEqui; ++j)
    {
      auto aL = std::max(activities_liq[j], 1e-50);
      auto aV = std::max(activities_vap[j], 1e-50);

      auto muL_eff = muL[j] + R * ctx->T * std::log(aL);
      auto muV_eff = muV[j] + R * ctx->T * std::log(aV);

      r[j] = muL_eff - muV_eff;
    }

    // resíduos das restrições de igualdade
    std::vector<double> eq_resid;
    if (ctx->constraint_data && !ctx->constraint_data->active_balance_rows.empty())
    {
      auto* cdata = ctx->constraint_data;
      const auto m = static_cast<unsigned>(cdata->active_balance_rows.size());
      eq_resid.assign(m, 0.0);

      std::vector<double> x_buf(var.begin(), var.end());
      balance_and_charge_constraints(m, eq_resid.data(), static_cast<unsigned>(var.size()),
        x_buf.data(), nullptr, cdata);
    }

    // ===== Métricas de viabilidade (igualdades) =====
    double max_abs_eq = 0.0;
    double rms_eq = 0.0;

    if (!eq_resid.empty())
    {
      double sumsq = 0.0;
      for (double v : eq_resid) {
        max_abs_eq = std::max(max_abs_eq, std::abs(v));
        sumsq += v * v;
      }
      rms_eq = std::sqrt(sumsq / std::max<std::size_t>(1, eq_resid.size()));
    }

    // Escolha de tolerância para "quase viável" (ajuste conforme escala do seu residual)
    // Se você NORMALIZAR os balanços (recomendado), use algo como 1e-8 a 1e-10.
    // Se estiver em mol "cru", 1e-6 a 1e-8 costuma ser mais realista.
    constexpr double feas_tol = 1e-6;
    const bool is_feasible = (eq_resid.empty() ? true : (max_abs_eq <= feas_tol));    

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
    auto constraint_label = [](int idx) -> String
    {
      switch (idx)
      {
        case 0: return "balance(C)";
        case 1: return "balance(H)";
        case 2: return "balance(O)";
        case 3: return "charge";
        default: return "constraint(" + std::to_string(idx) + ")";
      }
    };

    String log_name = "nlopt_log" + (ctx->out_filename.empty() ? "" : ("_" + ctx->out_filename));  std::ofstream fout;

    // cabeçalho (apenas 1x)
    if (!header_once)
    {
      ctx->bestFobj = 1.e20; ctx->bestIter = -1;

      fout.open(log_name, std::ios::app);
      fout.setf(std::ios::scientific); fout << std::setprecision(10);
      if (fout.tellp() > 0) fout << '\n';

      fout << "# Optimizing case:\t" << (ctx->out_filename.empty() ? "(unset)" : ctx->out_filename) << "\n";
      fout << "# T(K)\t" << ctx->T << "\tP(Pa)\t" << ctx->P << "\n";
      fout << "# species_liq:"; for (auto i = 0; i < ncomp_liq; ++i)  fout << (i ? "," : "\t") << (*ctx->species_liq)[i];
      fout << "\n# species_vap:"; for (auto i = 0; i < ncompEqui; ++i) fout << (i ? "," : "\t") << (*ctx->species_vap)[i];
      fout << "\n# mu_residue = mu_liq - mu_vap (should tend to zero)\n\n";

      // cabeçalho de colunas (iter antes de algo)
      col_str(fout, "Iter", W_ITER, /*left=*/true);   // texto à esquerda
      col_str(fout, "Algorithm", W_ALGO, /*left=*/true);   // texto à esquerda

      // daqui pra frente, cabeçalhos numéricos à DIREITA
      for (auto i = 0; i < ncomp_liq;  ++i)
        col_str(fout, "x_liq(" + (*ctx->species_liq)[i] + ")", W_NUM, /*left=*/false);
      for (auto i = 0; i < ncompEqui; ++i)
        col_str(fout, "x_vap(" + (*ctx->species_vap)[i] + ")", W_NUM, /*left=*/false);

      col_str(fout, "obj", W_NUM, /*left=*/false);

      for (int j = 0; j < ncompEqui; ++j)
        col_str(fout, "mu_residue(" + (*ctx->species_vap)[j] + ")", W_NUM, /*left=*/false);

      col_str(fout, "maxAbsEq", W_NUM, /*left=*/false);
      col_str(fout, "rmsEq",    W_NUM, /*left=*/false);
      col_str(fout, "FEAS",     8,     /*left=*/false);        

      if (ctx->constraint_data && !ctx->constraint_data->active_balance_rows.empty())
      {
        for (int idx : ctx->constraint_data->active_balance_rows)
          col_str(fout, constraint_label(idx), W_NUM, /*left=*/false);
      }

      fout << '\n';
      fout.close();

      header_once = true;
      last_algo   = ctx->algo_name;
      iter        = 0; // inicia em 0
    }

    // se o algoritmo mudou: separa, reseta iter
    if (ctx->algo_name != last_algo)
    {
      fout.open(log_name, std::ios::app);
      fout << '\n';
      fout.close();
      iter = 0;
      last_algo = ctx->algo_name;
    }

    // decide se imprime
    bool print_now = (iter == 0) || (ctx->print_interval <= 1) || ((iter % ctx->print_interval) == 0);
    if (!print_now) { ++iter; return G; }

    // atualiza melhor (opcional)
    if (G < ctx->bestFobj) { ctx->bestFobj = G; ctx->bestIter = (int)iter; }
    // linha de dados
    fout.open(log_name, std::ios::app);
    fout.setf(std::ios::scientific); fout << std::setprecision(10);

    // calcular fração molar liquido e vapor (n_liq e n_vap vão receber as frações molares)
    auto sum_liq = 0.0, sum_vap = 0.0;
    for (std::size_t i = 0; i < ncomp_liq; ++i) { sum_liq += n_liq[i]; }
    for (std::size_t i = 0; i < ncomp_vap; ++i) { sum_vap += n_vap[i]; }  
    for (std::size_t i = 0; i < ncomp_liq; ++i) n_liq[i] /= std::max(sum_liq, 1e-40);
    for (std::size_t i = 0; i < ncomp_vap; ++i) n_vap[i] /= std::max(sum_vap, 1e-40);

    col_int(fout, iter,        W_ITER, /*left=*/true);   // sem espaços antes da 1ª coluna
    col_str(fout, ctx->algo_name, W_ALGO, /*left=*/true); // “algo” separado de “iter” pelo SEP
    for (auto i = 0; i < ncomp_liq;  ++i) col_num(fout, n_liq[i], W_NUM); // fração molar
    for (auto i = 0; i < ncompEqui; ++i) col_num(fout, n_vap[i], W_NUM); // fração molar
    col_num(fout, G, W_NUM);
    for (int j = 0; j < ncompEqui; ++j) col_num(fout, r[j], W_NUM);

    col_num(fout, max_abs_eq, W_NUM);
    col_num(fout, rms_eq,     W_NUM);

    // FEAS como texto curto
    {
      std::ostringstream ss;
      ss << (is_feasible ? "YES" : "NO");
      fout << std::right << std::setw(8) << std::setfill(' ') << ss.str() << SEP;
    }    

    for (double v : eq_resid) col_num(fout, v, W_NUM);

    fout << '\n';
    fout.close();

    ++iter;
  }  

  return G;
}

static auto select_independent_rows(const std::vector<Vec<double>>& rows,
  double tol = 1e-12) -> std::vector<int>
{
  std::vector<int> independent;
  std::vector<Vec<double>> basis_rows;
  std::vector<std::size_t> pivot_cols;

  for (std::size_t i = 0; i < rows.size(); ++i)
  {
    auto r = rows[i];
    for (std::size_t b = 0; b < basis_rows.size(); ++b)
    {
      const auto pivot_col = pivot_cols[b];
      if (std::abs(r[pivot_col]) > tol)
      {
        const auto factor = r[pivot_col] / basis_rows[b][pivot_col];
        for (std::size_t c = pivot_col; c < r.size(); ++c)
        {
          r[c] -= factor * basis_rows[b][c];
        }
      }
    }

    auto pivot_it = std::find_if(r.begin(), r.end(), [&](double v)
    {
      return std::abs(v) > tol;
    });

    if (pivot_it == r.end())
    {
      continue; // dependent row
    }

    const auto pivot_col = static_cast<std::size_t>(std::distance(r.begin(), pivot_it));
    const auto pivot_val = *pivot_it;
    for (std::size_t c = pivot_col; c < r.size(); ++c)
    {
      r[c] /= pivot_val;
    }

    independent.push_back(static_cast<int>(i));
    basis_rows.push_back(std::move(r));
    pivot_cols.push_back(pivot_col);
  }

  return independent;
}

auto solve_water_co2_phase_chemical_equilibrium_minG(
  double T,
  double P,
  const Vec<double>& lnK,
  const ReactionSet& rs,
  const StoichSystem& stoich,
  Vec<double>& n_liq,
  Vec<double>& n_vap,
  const ElementTotals& totals_target_system,
  const std::vector<int>& active_balance_rows,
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
  std::ostream& os,
  const String& out_filename,
  const Vec<Vec<double>>& stoich_matrix_solver_order,
  bool check_polish_jacobian
) -> PhaseChemicalEquilibriumResult
{
  PhaseChemicalEquilibriumResult res{};

  auto mu_hat = compute_apparent_mu_from_lnK(rs, lnK, T, false, os);

  if (mu_hat.size() < n_liq.size())
    throw std::runtime_error("compute_apparent_mu_from_lnK retornou mu_hat com tamanho insuficiente.");

  auto canonical = [](const String& s)
  {
    const auto pos = s.find('(');
    return (pos == String::npos) ? s : s.substr(0, pos);
  };

  auto extract_phase = [](const String& s) -> String
  {
    const auto p1 = s.find('(');
    const auto p2 = s.find(')');
    if (p1 == String::npos || p2 == String::npos || p2 <= p1 + 1) return {};
    return s.substr(p1 + 1, p2 - p1 - 1);
  };

  auto align_mu_to_phase = [&](const Vec<String>& phase_species,
                               const std::vector<String>& allowed_phases)  
  {
    Vec<double> aligned(phase_species.size(), 0.0);

    for (size_t i = 0; i < phase_species.size(); ++i)
    {
      const auto& target = phase_species[i];

      std::vector<size_t> matches;
      for (size_t k = 0; k < stoich.species.size(); ++k)
      {
        if (canonical(stoich.species[k]) == target)
        {
          const auto ph = extract_phase(stoich.species[k]);
          if (std::find(allowed_phases.begin(), allowed_phases.end(), ph) != allowed_phases.end())
            matches.push_back(k);
        }
      }

      if (matches.size() != 1)
        throw std::runtime_error("Alinhamento ambiguo/ausente para '" + std::string(target) +
                                "' nas fases permitidas: " + std::to_string(matches.size()));

      aligned[i] = mu_hat[matches[0]];
    }
    return aligned;
  };

  auto mu_std_liq = align_mu_to_phase(components_Liq, {"l", "aq"});

  // Potenciais padrão aparentes no vapor: copiar dos correspondentes na fase líquida
  // (mesma espécie química, desconsiderando o sufixo de fase).
  Vec<double> mu_std_vap(components_Vap.size(), 0.0);
  for (size_t i = 0; i < components_Vap.size(); ++i)
  {
    const auto target = components_Vap[i];
    auto it = std::find_if(components_Liq.begin(), components_Liq.end(), [&](const String& s)
    {
      return canonical(s) == target;
    });

    if (it == components_Liq.end())
      throw std::runtime_error("Nao encontrei a especie '" + std::string(target) + "' na fase liquida para copiar mu^°.");

    const auto idx_liq = static_cast<std::size_t>(std::distance(components_Liq.begin(), it));
    mu_std_vap[i] = mu_std_liq[idx_liq];
  }

  const double Pref = 1.e5;
  const double lnP_over_Pref = std::log(P / Pref);
  const double M_w = 0.01801528; // kg/mol

  // Água: ref líquida = água pura
  mu_std_vap[water_index] = mu_std_liq[water_index]
    - R * T * (lnphi_pure_water + lnP_over_Pref);

  // CO2: ref líquida = diluição infinita em escala de molalidade
  // Consistente com f_L ≈ (phi_inf * P * M_w) * a_m  => H_m ≈ phi_inf * P * M_w
  mu_std_vap[co2_index] = mu_std_liq[co2_index]
    - R * T * (infinite_dilution_ln_fugacity[co2_index] + lnP_over_Pref + std::log(M_w));

  
  MinGData ctx{os};
  ctx.T = T; ctx.P = P; ctx.Pref = 1.e5; ctx.co2_index = co2_index; ctx.water_index = water_index;
  ctx.mu_std_liq = &mu_std_liq; ctx.mu_std_vap = &mu_std_vap; ctx.reaction_set = &rs;
  ctx.stoich_sys = &stoich; ctx.species_liq = &components_Liq; ctx.species_vap = &components_Vap;
  ctx.parameters_Liq = &parameters_Liq; ctx.parameters_Vap = &parameters_Vap;
  ctx.SigmaComponents_Liq = &SigmaComponents_Liq; ctx.SigmaComponents_Vap = &SigmaComponents_Vap;
  ctx.sigma_function_of_T = sigma_function_of_T; ctx.kij_function_of_T = kij_function_of_T;
  ctx.lnphi_pure_water = lnphi_pure_water;
  ctx.infinite_dilution_ln_fugacities = infinite_dilution_ln_fugacity;
  ctx.out_filename = out_filename;
  ctx.print_log = true;
  ctx.print_interval = 1000;

  MinGConstraintData cdata;
  cdata.ctx = &ctx;
  
  // ===== Totais alvo (C,H,O) do sistema inteiro =====
  // NÃO depender do chute. Usa os totais globais passados pelo main.
  cdata.totals_target = totals_target_system;

  cdata.active_balance_rows = active_balance_rows;
  ctx.constraint_data = &cdata;

  const auto nvar = n_liq.size() + n_vap.size();

  // vetor de decisão inicial (copy dos chutes)
  Vec<double> var(nvar, 0.0);
  for (std::size_t i = 0; i < n_liq.size(); ++i)  var[i]               = n_liq[i];
  for (std::size_t i = 0; i < n_vap.size(); ++i)  var[n_liq.size() + i] = n_vap[i];

  // ===== Bounds fisicamente consistentes =====

  // número de variáveis em cada fase
  const std::size_t ncomp_liq = n_liq.size();   // 6
  const std::size_t ncomp_vap = n_vap.size();   // 2
  const std::size_t offset_vap = ncomp_liq;     // 6

  // totais elementares (C, H, O) já calculados para o sistema todo
  const auto& totals = cdata.totals_target;
  const double Ctot = totals.C;
  const double Htot = totals.H;
  const double Otot = totals.O;

  // lower bounds = 0 (permite espécies traço)
  Vec<double> lb(nvar, 1e-30);
  // upper bounds físicos
  Vec<double> ub(nvar, 0.0);

  // helper para garantir não-negatividade do ub
  auto safe = [](double v) { return std::max(v, 0.0); };

  // --- Fase líquida: ordem "H2O", "CO2", "H+", "OH-", "HCO3-", "CO3-2" ---

  // H2O(l): 2H + 1O  → limitado por Htot/2 e Otot
  ub[0] = safe(std::min(Htot / 2.0, Otot));

  // CO2(aq): 1C + 2O → limitado por Ctot e Otot/2
  ub[1] = safe(std::min(Ctot, Otot / 2.0));

  // H+: 1H → limitado por Htot
  ub[2] = safe(Htot);

  // OH-: 1H + 1O → limitado por Htot e Otot
  ub[3] = safe(std::min(Htot, Otot));

  // HCO3-: 1C + 1H + 3O → limitado por Ctot, Htot, Otot/3
  ub[4] = safe(std::min({Ctot, Htot, Otot / 3.0}));

  // CO3--: 1C + 3O → limitado por Ctot, Otot/3
  ub[5] = safe(std::min(Ctot, Otot / 3.0));

  // --- Fase vapor: "H2O", "CO2" ---

  // H2O(g): mesma fórmula que H2O(l)
  ub[offset_vap + 0] = safe(std::min(Htot / 2.0, Otot));

  // CO2(g): mesma fórmula que CO2(aq)
  ub[offset_vap + 1] = safe(std::min(Ctot, Otot / 2.0));

  // --- Teto "químico" para espécies traço (íons) ---
  // Mesmo com balanços, ub(Htot) é gigantesco e deixa o ISRES explorar regiões absurdas.
  // Aqui limitamos íons a uma fração do "estoque" de água total possível no sistema.
  auto nH2O_cap = ub[0] + ub[offset_vap + 0];                 // teto total de H2O (L+V)
  auto ion_cap  = std::max(1e-18, 1e-2 * nH2O_cap); // ajuste fino depois se precisar

  // cap apenas para autoprotólise (evita exploração absurda)
  ub[2] = std::min(ub[2], ion_cap); // H+
  ub[3] = std::min(ub[3], ion_cap); // OH-

  // NÃO capar HCO3- e CO3-- aqui; eles são limitados fisicamente por Ctot e Otot/3 acima.


  // garante lb <= ub sempre
  for (size_t i=0;i<nvar;++i) {
    if (ub[i] <= 0.0) { ub[i] = 0.0; lb[i] = 0.0; }
  }

  // clamp do chute inicial
  for (size_t i=0;i<nvar;++i)
    var[i] = std::min(std::max(var[i], lb[i]), ub[i]);  

  // Share the SLSQP feed, bounds, reaction order and standard states with the polisher.
  ReactiveMoles lower{}, upper{}, initial{};
  std::copy(lb.begin(), lb.end(), lower.begin());
  std::copy(ub.begin(), ub.end(), upper.begin());
  std::copy(var.begin(), var.end(), initial.begin());
  const ReactiveGibbsProblem polish_problem{
    T, P, {Ctot, Htot, Otot},
    {parameters_Liq, SigmaComponents_Liq, components_Liq},
    {parameters_Vap, SigmaComponents_Vap, components_Vap},
    stoich_matrix_solver_order, lnK, mu_std_liq, mu_std_vap,
    infinite_dilution_ln_fugacity, lnphi_pure_water, Pref, lower, upper,
    sigma_function_of_T, kij_function_of_T};

  // Diagnostic mode exercises the production Jacobian at the feasible initial state.
  if (check_polish_jacobian)
  {
    const double error = check_reactive_gibbs_jacobian(polish_problem, initial);
    os << "[POLISH_JACOBIAN] scaled_max_error=" << std::scientific
       << std::setprecision(16) << error << "\n";
    res.converged = error <= 5.e-6;
    return res;
  }

  // ===== Configuração do otimizador =====
  /*nlopt::opt inner(nlopt::GN_ORIG_DIRECT_L, nvar); // otimizador interno (desigualdade/equalidade via AL)
  inner.set_lower_bounds(lb);
  inner.set_upper_bounds(ub);
  inner.set_ftol_abs(1e-5);
  inner.set_xtol_abs(1e-5);*/

  //nlopt::opt opt(nlopt::AUGLAG, nvar);
  //opt.set_local_optimizer(inner);
  nlopt::opt opt(nlopt::LD_SLSQP, nvar);
  //nlopt::opt opt(nlopt::LN_COBYLA, nvar);
  ctx.algo_name = opt.get_algorithm_name();
  ctx.algo_name = ctx.algo_name.substr(0, 10);
  opt.set_lower_bounds(lb);
  opt.set_upper_bounds(ub);
  opt.set_min_objective(gibbs_objective_Ions, &ctx);
  opt.set_ftol_abs(1e-14);
  opt.set_xtol_abs(1e-14);  

  // Restrição de desigualdade: x_H2O^L >= 0.5
  {
    std::vector<double> ineq_tol{1e-14};
    opt.add_inequality_mconstraint(xH2O_ge_50pct_full, &ctx, ineq_tol);
  }

  if (!cdata.active_balance_rows.empty())
  {
    std::vector<double> eq_tol(cdata.active_balance_rows.size(), 1e-14);
    opt.add_equality_mconstraint(balance_and_charge_constraints, &cdata, eq_tol);
  }
  opt.set_maxeval(1000000);

  auto G = 0.0;
  auto assign_solution_from_var = [&]()
  {
    for (std::size_t i = 0; i < n_liq.size(); ++i) n_liq[i] = var[i];
    for (std::size_t i = 0; i < n_vap.size(); ++i) n_vap[i] = var[n_liq.size() + i];
  };
  try
  {
    const auto status = opt.optimize(var, G);
    assign_solution_from_var();
    res.converged = (status > 0);
    res.equation_norm = G;
    os << ctx.algo_name << ": Resultado NLopt = " << status
       << " | avaliacoes = " << opt.get_numevals() << "\n";    
  }
  catch (const std::exception& e)
  {
    assign_solution_from_var();

    Vec<double> grad_dummy;
    const auto recovered_G = gibbs_objective_Ions(var, grad_dummy, &ctx);
    double max_abs_eq = 0.0;
    if (!cdata.active_balance_rows.empty())
    {
      std::vector<double> eq_resid(cdata.active_balance_rows.size(), 0.0);
      balance_and_charge_constraints(static_cast<unsigned>(eq_resid.size()), eq_resid.data(),
        static_cast<unsigned>(var.size()), var.data(), nullptr, &cdata);
      for (double value : eq_resid) max_abs_eq = std::max(max_abs_eq, std::abs(value));
    }

    res.equation_norm = recovered_G;
    const bool recovered_feasible = std::isfinite(recovered_G) && (max_abs_eq <= 1e-6);
    res.converged = recovered_feasible;
    os << ctx.algo_name << ": Falha na minimizacao de Gibbs: " << e.what()
       << " | ponto_recuperado=" << (recovered_feasible ? "sim" : "nao")
       << " | maxAbsEq=" << max_abs_eq << "\n";
  }
  // Re-evaluate the SLSQP state and publish only an accepted physical solution.
  ctx.print_log = false;
  std::copy(var.begin(), var.end(), initial.begin());
  const auto polished = polish_reactive_gibbs(polish_problem, initial);
  // Report solver status and rejected density evaluations after Newton returns.
  os << std::scientific << std::setprecision(16);
  os << "[REACTIVE_POLISH] nlopt_status=" << opt.last_optimize_result()
     << " evaluations=" << opt.get_numevals() << " status=" << polished.status
     << " iterations=" << polished.iterations << " interior_seed=" << polished.interior_seed
     << " density_failures=" << polished.density_failures << "\n";

  // Record each phase amount, active optimizer bounds, signed residual and feed balance.
  const std::array<std::string_view, 8> labels{"H2O(L)", "CO2(L)", "H+(L)", "OH-(L)",
    "HCO3-(L)", "CO3--(L)", "H2O(V)", "CO2(V)"};
  const auto report_state = [&](std::string_view tag, const ReactiveGibbsState &state)
  {
    os << "[REACTIVE_POLISH " << tag << "] G/RT=" << state.gibbs
       << " reaction_max=" << state.reaction_norm << " phase_max=" << state.phase_norm
       << " G/RT_raw=" << state.gibbs_raw << " gibbs_scale=" << state.gibbs_scale << "\n";
    os << "[REACTIVE_POLISH " << tag << "] residuals (lnQ-lnK 1,2,3; ln(fL/fV) H2O,CO2)=";
    for (double value : state.residual) os << " " << value;
    os << "\n[REACTIVE_POLISH " << tag << "] balances (C,H,O,charge)=";
    for (double value : state.balance) os << " " << value;
    os << "\n[REACTIVE_POLISH " << tag << "] roots (rho,Pcalc/P-1,dP/drho)=";
    for (const auto &root : state.roots) os << " " << root.density << " " << root.pressure_error << " " << root.pd;
    os << "\n";
    // Record original bounds alongside each mole amount for independent checks.
    for (std::size_t i = 0; i < state.moles.size(); ++i)
    {
      const double value = state.moles[i];
      const double tolerance = 32.0 * (std::numeric_limits<double>::epsilon)() * std::abs(value);
      os << "[REACTIVE_POLISH " << tag << "] " << labels[i] << " moles=" << value
         << " lower=" << lower[i] << " upper=" << upper[i]
         << " active=" << (value <= lower[i] + tolerance ? "lower" :
                            value >= upper[i] - tolerance ? "upper" : "none") << "\n";
    }
    const double water_slack = state.moles[0] - std::accumulate(state.moles.begin() + 1, state.moles.begin() + 6, 0.0);
    os << "[REACTIVE_POLISH " << tag << "] water_rich_slack=" << water_slack << "\n";
  };
  report_state("before", polished.before);
  report_state("after", polished.after);
  if (!polished.accepted) report_state("attempted", polished.attempted);
  res.converged = polished.accepted;
  // Publish accepted moles and their energy through the original solver outputs.
  if (polished.accepted)
  {
    std::copy(polished.after.moles.begin(), polished.after.moles.end(), var.begin());
    assign_solution_from_var();
    res.equation_norm = polished.after.gibbs * R * T;
  }
  ctx.constraint_data = nullptr;
  return res;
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

// --- Testes de robustez (somente helpers locais ao main.cpp) ---

// Mapeia cada reação do banco para o lnK correto gerado por compute_lnK(T,P).
// Seu compute_lnK retorna [K1, K2, Kw] nessa ordem (ver comentário no código).
// O banco pode listar em outra ordem (ex.: Kw, K1, K2).
static DVec
assemble_lnK_aligned_to_db(const ReactionSet& rs, double T, double P)
{
    DVec lnK_ref(3, 0.0);
    compute_lnK(3, T, P, lnK_ref);

    const auto K1 = lnK_ref[0];
    const auto K2 = lnK_ref[1];
    const auto Kw = lnK_ref[2];

    DVec lnK_db(rs.reactions.size(), 0.0);

    for (std::size_t i = 0; i < rs.reactions.size(); ++i)
    {
      switch (classify_carbonate_reaction(rs.reactions[i]))
      {
        case CarbonateReactionKind::Kw: lnK_db[i] = Kw; break;
        case CarbonateReactionKind::K1: lnK_db[i] = K1; break;
        case CarbonateReactionKind::K2: lnK_db[i] = K2; break;
        case CarbonateReactionKind::Unknown:
          throw std::runtime_error("Nao reconheci a reacao para alinhar lnK: id="
            + std::to_string(rs.reactions[i].id) + " eq='" + rs.reactions[i].equation + "'");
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

static void validate_lnK_reconstruction(std::ostream& os,
                                        const ReactionSet& rs,
                                        const StoichSystem& sys,
                                        const DVec& mu0_hat,
                                        const DVec& lnK_db_by_reaction,
                                        double T)
{
    const double R = 8.31446261815324; // J/mol/K
    const double RT = R * T;

    double max_abs = 0.0;
    double sum_sq  = 0.0;
    int m = 0;

    os << "\n--- Validacao interna: ΔG° + RT lnK ---\n";
    os << "r   lnK_db           lnK_recon        (lnK_recon-lnK_db)     ΔG°+RTlnK\n";

    for (int r = 0; r < static_cast<int>(rs.reactions.size()); ++r) {
        double dG0 = 0.0;
        for (int j = 0; j < static_cast<int>(sys.species.size()); ++j) {
            dG0 += sys.nu[r][j] * mu0_hat[j];
        }

        const double lnK_db = lnK_db_by_reaction[r];
        const double lnK_recon = -dG0 / RT;
        const double diff = lnK_recon - lnK_db;
        const double resid = dG0 + RT * lnK_db;

        max_abs = std::max(max_abs, std::abs(diff));
        sum_sq += diff * diff;
        ++m;

        os << r << "  "
           << std::scientific << lnK_db << "  "
           << lnK_recon << "  "
           << diff << "  "
           << resid << "\n";
    }

    const double rms = (m > 0) ? std::sqrt(sum_sq / m) : 0.0;
    os << "[CHECK] lnK reconstruction: max|diff|=" << std::scientific << max_abs
       << "  rms=" << rms
       << (max_abs < 1e-10 ? "  (OK)\n" : "  (ALERTA)\n");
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
        auto mu0_hat = compute_apparent_mu_from_lnK(rs, lnK_db, T, verbose, os);
        validate_lnK_reconstruction(os, rs, sys_auto, mu0_hat, lnK_db, T);
    }

    os << "===========================================================================================\n\n";
}

int main(int argc, char **argv) {

  // The investigation mode checks representative temperature/pressure states.
  const bool check_polish_jacobian = argc == 2 && std::string_view(argv[1]) == "--check-polish-jacobian";
  // Select the reactive liquid EOS for cross-validation; keep the original default.
  auto ionic_model = IonicModel::DebyeHuckelOnly;
  if (argc == 2 && std::string_view(argv[1]) == "--ionic-model=DebyeHuckelBorn")
    ionic_model = IonicModel::DebyeHuckelBorn;
  else if (argc != 1 && !check_polish_jacobian &&
           !(argc == 2 && std::string_view(argv[1]) == "--ionic-model=DebyeHuckelOnly"))
    return 2;
  bool jacobian_ok = true;
  bool all_polished = true;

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

  // ---- Configurações gerais ----
  auto penalizeObjFunc = false;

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
  Vec<String> species_names_Liq_rxn{
    "H2O", "CO2", "H+", "OH-", "HCO3-", "CO3-2"
  };
  auto ncomp_Liq_rxn = (int)species_names_Liq_rxn.size();

  Vec<String> changingSigma_Liq_rxn{"H2O"};  
  auto ncompChangingSigma_Liq_rxn = (int)changingSigma_Liq_rxn.size();

  Vec<Pair<String,int>> SigmaComponents_Liq_rxn(ncompChangingSigma_Liq_rxn);
  getSigmaComponentsPair(ncomp_Liq_rxn, ncompChangingSigma_Liq_rxn,
      species_names_Liq_rxn, changingSigma_Liq_rxn, SigmaComponents_Liq_rxn);

  param parameters_Liq_rxn;                         // <<< pack #2
  parameters_Liq_rxn.set_elements_size_ion(ncomp_Liq_rxn);
  parameters_Liq_rxn.ionic_model = ionic_model;
  Vec<String> pcsaft_type_Liq_rxn(ncomp_Liq_rxn);
  read_pcsaft_database(ncomp_Liq_rxn, species_names_Liq_rxn,
      databasePath, types_Liq_all, pcsaft_type_Liq_rxn, parameters_Liq_rxn);

  // Record the effective reactive liquid model in the report.
  out << "Ionic model: " << (parameters_Liq_rxn.ionic_model == IonicModel::DebyeHuckelBorn
    ? "DebyeHuckelBorn" : "DebyeHuckelOnly") << "\n";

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

  // T(K),P(bar) experimental
  Vec<Pair<double,double>> TP_exp = 
  {
    // T = 308.3 K
    {308.3,  3.8}, {308.3,  6.1}, {308.3,  9.7}, {308.3, 24.3},
    {308.3, 62.3}, {308.3, 92.8}, {308.3,153.8},

    // T = 323 K
    {323.0,  3.8}, {323.0,  6.1}, {323.0,  9.8}, {323.0, 24.3},
    {323.0, 62.3}, {323.0, 92.8}, {323.0,153.6},

    // T = 343 K
    {343.0,  3.8}, {343.0,  6.1}, {343.0,  9.9}, {343.0, 24.3},
    {343.0, 62.2}, {343.0, 92.8}, {343.0,153.9},

    // T = 368.1 K
    {368.1,  6.0}, {368.1, 10.0}, {368.1, 24.2}, {368.1, 63.6},
    {368.1, 93.0}, {368.1,154.1},

    // T = 398.3 K
    {398.3, 10.0}, {398.3, 24.4}, {398.3, 62.9}, {398.3, 93.6},
    {398.3,153.6},

    // T = 423.2 K
    {423.2, 10.0}, {423.2, 24.4}, {423.2, 62.9}, {423.2, 93.6},
    {423.2,153.7}
  };

  Vec<double> pH_revi, pH_chute_solver;

  // pH experimental
  Vec<double> pH_exp = {3.71, 3.58, 3.46, 3.22,3.05, 3.01, 2.97, 3.76, 3.63, 3.52, 3.36, 3.14, 3.07, 3.04, 3.89, 3.72, 3.59, 3.42, 3.25, 3.18, 3.12, 3.97, 3.77, 3.56, 3.35, 3.28, 3.23, 3.97, 3.63, 3.47, 3.34, 3.32, 4.11, 3.78, 3.59,3.54, 3.49};  

  // pH ePC-SAFT advanced
  Vec<double> pH_adv = {3.701, 3.613, 3.525, 3.314,3.143, 3.102, 3.072, 3.737, 3.647, 3.536, 3.347, 3.173, 3.112, 3.070, 3.81, 3.71, 3.60, 3.41, 3.23, 3.16, 3.09, 3.827,3.704, 3.502, 3.316, 3.240, 3.154, 3.875, 3.647, 3.447, 3.364, 3.269, 4.083, 3.794, 3.574,3.484, 3.378};

  auto nCases = TP_exp.size();

  // ===== Escolha do caso(s) =====
  //auto k = 0;
  //nCases = 5;
  for (auto k = 0; k < nCases; ++k) 
  {
    // Sample low pressure, high pressure and higher temperature carbonate states.
    if (check_polish_jacobian && k != 0 && k != 13 && k != 22 && k != 36) continue;


    // ===== Info gerais / Cabeçalho do caso =====
    auto T  = TP_exp[k].first;
    auto P  = TP_exp[k].second*1.e5; // em Pa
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

    auto nEquiComp = ncomp_Vap;

    auto z_CO2_overall = 0.1;
    auto z_H2O_overall = 1.0 - z_CO2_overall;
    auto Ntot = 1.0;    
    Vec<double> n_total(2*nEquiComp, 0.0);
    auto N_H2O_T = z_H2O_overall * Ntot;
    auto N_CO2_T = z_CO2_overall * Ntot;
    n_total[nEquiComp + 0] = N_H2O_T; // índices "fase vap" guardam N^T
    n_total[nEquiComp + 1] = N_CO2_T;

    Vec<double> G_std_Liq(nEquiComp,0.0), G_std_Vap(nEquiComp,0.0);
    Vec<double> EsteqCoeff_ions;
    MinimizationData min_data{
      /*penalizeObjFunc*/ false, /*print_log*/ true, /*bestFobj*/ 1e20, /*bestIter*/ 0,
      /*T*/ T, /*P*/ P, /*Pr*/ 1.e5, /*molality*/ 0.0,
      /*EsteqCoeff_ions*/ EsteqCoeff_ions, /*waterIdx*/ 0, /*n_total*/ n_total,
      /*ncomp_Liq*/ ncomp_Liq_init, /*ncomp_Vap*/ ncomp_Vap,
      parameters_Liq_init, parameters_Vap, G_std_Liq, G_std_Vap,
      SigmaComponents_Liq_init, SigmaComponents_Vap,
      species_names_Liq_init,  species_names_Vap,
      sigma_function_of_T, kij_function_of_T,
      /*has_electrolytes*/ false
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
        

    } catch (std::exception &e) {
      out << "[WARN] NLOPT falhou na minimização inicial: " << e.what() << "\n";
    }

    // Início da etapa do solver reativo

    // ===== Chutes para solver reativo (fase líquida com 6 espécies) =====
    auto nH2O_L_guess = n[0];   // H2O(l) do flash inicial
    auto nCO2_L_guess = n[1];   // CO2(l) do flash inicial    

    // Totais elementares (mol) do sistema após o flash inicial
    auto C_total = N_CO2_T;                 // 1 átomo de C em cada CO2
    auto H_total = 2.0 * N_H2O_T;           // 2 átomos de H em cada H2O
    auto O_total = N_H2O_T + 2.0 * N_CO2_T; // 1 O em H2O e 2 O em CO2    

    auto g = make_initial_carbonate_guesses(T, P, nH2O_L_guess, nCO2_L_guess);

    // vetor de mols líquidos inicial para o solver reativo (ordem species_names_Liq_rxn)
    Vec<double> n_liq0_rxn(ncomp_Liq_rxn, 0.0);
    n_liq0_rxn[0] = g.n_H2O;
    n_liq0_rxn[1] = g.n_CO2aq;
    n_liq0_rxn[2] = g.n_Hplus;
    n_liq0_rxn[3] = g.n_OH;
    n_liq0_rxn[4] = g.n_HCO3;
    n_liq0_rxn[5] = g.n_CO3;

    // Totais elementares apenas do líquido obtido pelo flash (sem especiação)
    Vec<double> n_liq_flash(ncomp_Liq_rxn, 0.0);
    n_liq_flash[0] = nH2O_L_guess;
    n_liq_flash[1] = nCO2_L_guess;

    auto totals_liq_flash = compute_element_totals_in_liquid(n_liq_flash);
    auto totals_make_initial_carbonate_guesses = compute_element_totals_in_liquid(n_liq0_rxn);
    const auto initial_element_scale = std::max({std::abs(totals_liq_flash.C),
                                                 std::abs(totals_liq_flash.H),
                                                 std::abs(totals_liq_flash.O), 1.0});
    const auto initial_element_tolerance = 1.e-8 * initial_element_scale;
    const auto initial_charge_scale = compute_charge_scale(n_liq0_rxn);
    const auto initial_charge_tolerance = std::max(1.e-10, 1.e-8 * std::max(initial_charge_scale, 1.0));
    const auto initial_state_check = validate_carbonate_liquid_state(
      n_liq0_rxn, totals_liq_flash, initial_element_tolerance, initial_charge_tolerance);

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
      out << "[ERRO] Estado liquido inicial rejeitado: " << initial_state_check.reason << "\n";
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
      calculate_pH(pH0, T, P, n_liq0_rxn, HplusIdx, waterIdx,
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
      out << "[WARN] calculate_pH falhou no chute inicial: " << e.what() << "\n";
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
      out << "[ERRO] pH inicial invalido apos fallback.\n";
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
    catch (const std::exception& e) { out << "[ERRO] Falha BD reacoes: " << e.what() << "\n"; return 1; }
    if (!check_components_in_db(rs, species_names_Liq_rxn, out)) {
      out << "[ERRO] Componentes requeridos nao encontrados no banco de reacoes.\n"; return 1;
    }
    auto stoich = build_stoichiometric_matrix(rs, true, out);
    const auto& sys = stoich;
    if (sys.nu.empty() || sys.nu[0].empty()) { out << "[ERRO] ν com dimensoes nulas.\n"; return 1; }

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
          const auto stoich_it = stoich_index_by_key.find(solver_key);
          if (stoich_it == stoich_index_by_key.end())
          {
            throw std::runtime_error("Especie do solver nao encontrada na matriz estequiometrica: "
              + std::string(solver_order[j]) + " (key=" + solver_key + ")");
          }
          const auto stoich_col = stoich_it->second;
          aligned[rxn][j] = sys.nu[rxn][stoich_col];
        }
      }

      return aligned;
    };

    auto stoich_matrix_solver_order = align_stoich_columns(species_names_Liq_rxn);

    // Verificar a eletroneutralidade da fase líquida inicial.
    // A base de espécies do solver reativo segue `species_names_Liq_rxn`,
    // enquanto o banco de reações utiliza a ordem retornada por `stoich.species`.
    auto tol_ElecNeutrality = 1.e-12;
    double initial_liquid_charge = 0.0;
    out << std::scientific << std::setprecision(16);
    if (!is_electroneutral(n_liq0_rxn, stoich, rs, species_names_Liq_rxn,
      initial_liquid_charge, tol_ElecNeutrality))
    {
      out << "[ERRO] A composição líquida inicial não é eletricamente neutra, mesmo após o balanço interno.";
      out << " Carga líquida inicial (em unidades de carga elementar) = " << initial_liquid_charge
          << " (tol = " << tol_ElecNeutrality << ").\n";
      return 1;
    }
    else 
    {
      out << "[CHECK] A composição líquida inicial é eletricamente neutra (tol = "
          << tol_ElecNeutrality << ").\n";
      out << "Carga líquida inicial (em unidades de carga elementar) = " << initial_liquid_charge
          << " (tol = " << tol_ElecNeutrality << ").\n\n";          
    }

    // Solver reativo multifásico
    // Obtém as constantes de equilíbrio já aprovadas à ordem das respostas
    // lidas do banco de dados para evitar qualquer descasamento de ordem.
    const auto nReactions = sys.nu.size();
    DVec lnK = assemble_lnK_aligned_to_db (rs, T, P);
    DVec reaction_coordinates (nReactions, 0. ) ;
    auto nliq = n_liq0_rxn;
    auto nvap = n_vap0;
    
    const auto vapor_water_index = find_species_index(species_names_Vap, "H2O");
    const auto vapor_co2_index = find_species_index(species_names_Vap, "CO2");
    if (vapor_water_index == std::numeric_limits<std::size_t>::max()
      || vapor_co2_index == std::numeric_limits<std::size_t>::max())
    {
      out << "[ERRO] Especies H2O/CO2 nao encontradas na fase vapor.\n";
      return 1;
    }

    // calculo dos totais por espécie
    auto nSpecies = species_names_Liq_rxn.size(); // pois água e CO2 se repetem em ambas as fases
    DVec total_species(nSpecies);
    for (auto i = 0; i < nSpecies; ++i)
    {
      if (i == waterIdx) // H2O
        total_species[i] = nliq[i] + nvap[vapor_water_index];
      else if (i == co2Idx) // CO2
        total_species[i] = nliq[i] + nvap[vapor_co2_index];
      else
        total_species[i] = nliq[i]; // demais espécies só na fase líquida
    }

    // Selecionar apenas as equações de balanço linearmente independentes
    std::vector<Vec<double>> constraint_rows;
    nvar = nliq.size() + nvap.size();
    constraint_rows.reserve(4);

    Vec<double> row_C(nvar, 0.0), row_H(nvar, 0.0), row_O(nvar, 0.0), row_charge(nvar, 0.0);

    const auto add_contribution = [&](std::size_t idx, double C, double H, double O, double charge)
    {
      row_C[idx] = C; row_H[idx] = H; row_O[idx] = O; row_charge[idx] = charge;
    };

    add_contribution(0, 0.0, 2.0, 1.0, 0.0); // H2O(l)
    add_contribution(1, 1.0, 0.0, 2.0, 0.0); // CO2(aq)
    add_contribution(2, 0.0, 1.0, 0.0, 1.0); // H+
    add_contribution(3, 0.0, 1.0, 1.0, -1.0); // OH-
    add_contribution(4, 1.0, 1.0, 3.0, -1.0); // HCO3-
    add_contribution(5, 1.0, 0.0, 3.0, -2.0); // CO3--

    const std::size_t offset_vap = nliq.size();
    add_contribution(offset_vap + 0, 0.0, 2.0, 1.0, 0.0); // H2O(g)
    add_contribution(offset_vap + 1, 1.0, 0.0, 2.0, 0.0); // CO2(g)

    constraint_rows.push_back(row_C);
    constraint_rows.push_back(row_H);
    constraint_rows.push_back(row_O);
    constraint_rows.push_back(row_charge);

    const auto active_balance_rows = select_independent_rows(constraint_rows, 1e-12);

    ElementTotals totals_target_system;
    totals_target_system.C = C_total;
    totals_target_system.H = H_total;
    totals_target_system.O = O_total;    

    auto solverResult = solve_water_co2_phase_chemical_equilibrium_minG(T,P,lnK,
      rs, stoich, nliq, nvap, totals_target_system, active_balance_rows, parameters_Liq_rxn, parameters_Vap,
      SigmaComponents_Liq_rxn, SigmaComponents_Vap, sigma_function_of_T,
      kij_function_of_T, species_names_Liq_rxn, species_names_Vap,
      infinite_dilution_ln_fugacities, pure_water_ln_fugacity, co2Idx, waterIdx, out, filename,
      stoich_matrix_solver_order, check_polish_jacobian);

    // Finish every sampled Jacobian comparison before returning its aggregate status.
    if (check_polish_jacobian)
    {
      jacobian_ok &= solverResult.converged;
      continue;
    }

    // Preserve the case index and skip thermodynamic diagnostics for a rejected candidate.
    if (!solverResult.converged)
    {
      all_polished = false;
      pH_revi.push_back(std::numeric_limits<double>::quiet_NaN());
      out << "[ERRO] Polimento reativo rejeitado (status em REACTIVE_POLISH).\n"
          << "Convergencia: Nao\n";
      continue;
    }

    Vec<double> xliqNewton(ncomp_Liq_rxn, 0.0), xvapNewton(ncomp_Vap, 0.0);
    double n_liq_total_final = 0.0, n_vap_total_final = 0.0;
    for (double ni : nliq) n_liq_total_final += ni;
    for (double ni : nvap) n_vap_total_final += ni;
    if (n_liq_total_final > 0.0)
      for (auto i = 0; i < ncomp_Liq_rxn; ++i) xliqNewton[i] = nliq[i] / n_liq_total_final;
    if (n_vap_total_final > 0.0)
      for (auto i = 0; i < ncomp_Vap; ++i) xvapNewton[i] = nvap[i] / n_vap_total_final;

    // Resultados finais do caso
    double final_pH = 0.0;
    auto use_final_pH_fallback = false;
    try
    {
      calculate_pH(final_pH, T, P, nliq, HplusIdx, waterIdx,
        infinite_dilution_ln_fugacities,
        parameters_Liq_rxn,
        sigma_function_of_T,
        SigmaComponents_Liq_rxn,
        kij_function_of_T,
        species_names_Liq_rxn);
      use_final_pH_fallback = !std::isfinite(final_pH);
    }
    catch (const std::exception& e)
    {
      out << "[WARN] calculate_pH falhou no estado final: " << e.what() << "\n";
      use_final_pH_fallback = true;
    }
    if (use_final_pH_fallback)
    {
      const auto mass_water_kg = std::max(nliq[waterIdx] * 0.01801528, 1.e-16);
      const auto molality_hplus = std::max(nliq[HplusIdx] / mass_water_kg, 1.e-30);
      final_pH = -std::log10(molality_hplus);
    }
    if (!std::isfinite(final_pH))
    {
      out << "[ERRO] pH final invalido apos fallback.\n";
      return 1;
    }

    double total_n_liq = n_liq_total_final, total_n_vap = n_vap_total_final;

    out << "\n==================== Resultados Finais do Solver Reativo ====================\n";
    out << std::scientific << std::setprecision(12);
    out << "Convergencia: " << (solverResult.converged ? "Sim" : "Nao") << "\n";
    out << "G final (J): " << solverResult.equation_norm << "\n";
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
    out << "===========================================================================\n";

    out << "\n===== Teste de Conservação do número de átomos e eletroneutralidade da solução líquida =====\n";
    // Balanço elementar total (líquido + vapor)
    const auto totals_liq_final = compute_element_totals_in_liquid(nliq);
    const auto totals_vap_final = compute_element_totals_in_vapor(species_names_Vap, nvap);
    const ElementTotals totals_system_final{
      totals_liq_final.C + totals_vap_final.C,
      totals_liq_final.H + totals_vap_final.H,
      totals_liq_final.O + totals_vap_final.O
    };
    const auto final_charge_scale = compute_charge_scale(nliq);
    const auto final_charge_tolerance = std::max(1.e-10, 1.e-8 * std::max(final_charge_scale, 1.0));
    const auto final_state_check = validate_carbonate_liquid_state(
      nliq, totals_liq_final, initial_element_tolerance, final_charge_tolerance);
    if (!final_state_check.ok)
    {
      out << "[ERRO] Estado final rejeitado por inconsistencia fisica: "
          << final_state_check.reason << "\n";
      return 1;
    }
    const auto final_diff_c = totals_system_final.C - C_total;
    const auto final_diff_h = totals_system_final.H - H_total;
    const auto final_diff_o = totals_system_final.O - O_total;
    const auto final_element_scale = std::max({std::abs(C_total), std::abs(H_total), std::abs(O_total), 1.0});
    const auto final_element_tolerance = 1.e-8 * final_element_scale;
    const auto final_max_element_imbalance = std::max({std::abs(final_diff_c), std::abs(final_diff_h), std::abs(final_diff_o)});
    if (!(final_max_element_imbalance <= final_element_tolerance))
    {
      out << "[ERRO] Estado final rejeitado por inconsistencia fisica: balanco total fora da tolerancia: dC="
          << final_diff_c << ", dH=" << final_diff_h << ", dO=" << final_diff_o << "\n";
      return 1;
    }

    out << "[Conservação] Totais finais (mol):            C = " << totals_system_final.C
        << ", H = " << totals_system_final.H << ", O = " << totals_system_final.O << "\n";
    out << "[Conservação] Diferença (final - inicial): C = "
        << (totals_system_final.C - C_total) << ", H = "
        << (totals_system_final.H - H_total) << ", O = "
        << (totals_system_final.O - O_total) << "\n";

    // Eletroneutralidade final da fase líquida
    double final_liquid_charge = 0.0;
    if (!is_electroneutral(nliq, stoich, rs, species_names_Liq_rxn,
      final_liquid_charge, tol_ElecNeutrality))
    {
      out << "[ELETRONEUTRALIDADE] FALHOU: carga líquida (em unidades de carga elementar) = "
          << final_liquid_charge << " (tol = " << tol_ElecNeutrality << ").\n";
    }
    else
    {
      out << "[ELETRONEUTRALIDADE] OK: carga líquida (em unidades de carga elementar) = "
          << final_liquid_charge << " (tol = " << tol_ElecNeutrality << ").\n";
    }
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

  // In diagnostic mode the report contains only the selected Jacobian comparisons.
  if (check_polish_jacobian) return jacobian_ok ? 0 : 1;

  // Comparação final de todos os pH's
  out << "==================== COMPARAÇÃO FINAL DE TODOS OS pH's ====================\n";
  out << std::fixed << std::setprecision(6);
  out << "Caso\tT(K)\t\t\t\tP(bar)\t\tpH_exp\t\tpH_chute_solver\tpH_ePC-SAFT_adv\tpH_ePC-SAFT_revi\tErro_relativo\n";
  for (auto k = 0; k < pH_revi.size(); ++k) 
  {
    auto rel_err = std::fabs(1.0 - pH_revi[k] / pH_adv[k]);    
    out << (k+1) << "\t\t\t" << TP_exp[k].first << "\t" << TP_exp[k].second << "\t"
        << pH_exp[k] << "\t" << pH_chute_solver[k] << "\t\t\t\t"
        << pH_adv[k] << "\t\t\t\t" << pH_revi[k] << "\t\t\t\t\t" << rel_err << "\n";
  }
  out << "==========================================================================\n";

  out.close();
  return all_polished ? 0 : 1;
}
