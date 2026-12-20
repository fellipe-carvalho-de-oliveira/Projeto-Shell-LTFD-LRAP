#include "../../../../../PCSAFT/PCSAFT.hpp"
#include "../../../../../databases/pcsaft/reading.hpp"
#include "../../../../../Utilities/equilibrium/equilibrium.hpp"
#include "../../../../../Utilities/equilibrium/reaction.hpp"
#include <string_view>

/* Falta  implementar:
 - resolver sistema de equações lineares para equilíbrio químico e de fases dos artigos duan2008 
 Ascani2022
*/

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

    if (Ts_K < 373.15)
    {
        psat_bar = 1.0;
        return;
    }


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
        a = 0.;//0.000455; // deveria ser 2.37999 segundo held(2014) epc-saft calc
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
    static DVec lnK(3, 0.0);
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

static inline auto compute_carbonate_element_totals(const Vec<double>& n) -> CarbonateElementTotals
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

static inline auto compute_carbonate_vapor_element_totals(const Vec<String>& species_names_vap,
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

static inline auto validate_carbonate_liquid_state(const Vec<double>& n_liq,
                                                   const CarbonateElementTotals& reference_totals,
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

  const auto totals = compute_carbonate_element_totals(n_liq);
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

// --- Testes de robustez (somente helpers locais ao main.cpp) ---

// Mapeia cada reação do banco para o lnK correto gerado por compute_lnK(T,P).
// Seu compute_lnK retorna [K1, K2, Kw] nessa ordem (ver comentário no código).
// O banco pode listar em outra ordem (ex.: Kw, K1, K2).
static DVec
assemble_lnK_aligned_to_db(const ReactionSet& rs, double T, double P)
{
    // usa os valores de referência (ordem: K1, K2, Kw)
    static DVec lnK_3(3, 0.0);
    compute_lnK(/*nReactions*/3, T, P, lnK_3);

    auto K1 = lnK_3[0];
    auto K2 = lnK_3[1];
    auto Kw = lnK_3[2];

    static DVec lnK_db(rs.reactions.size(), 0.0);

    for (auto i = 0; i < rs.reactions.size(); ++i) {
        const auto& eq = rs.reactions[i].equation;

        // Heurísticas simples/robustas para identificar cada reação
        // Kw: H2O <=> H+ + OH-
        const bool isKw = (eq.find("H2O") != String::npos) &&
                          (eq.find("H+(aq)") != String::npos) &&
                          (eq.find("OH-(aq)") != String::npos);

        // K1: H2O + CO2(aq) <=> HCO3- + H+
        const bool isK1 = (eq.find("CO2(aq)")  != String::npos) &&
                          (eq.find("HCO3-(aq)") != String::npos) &&
                          (eq.find("H+(aq)")    != String::npos);

        // K2: HCO3- <=> CO3-2 + H+
        const bool isK2 = (eq.find("HCO3-(aq)")  != String::npos) &&
                          (eq.find("CO3-2(aq)") != String::npos) &&
                          (eq.find("H+(aq)")     != String::npos);

        if (isKw)      lnK_db[i] = Kw;
        else if (isK1) lnK_db[i] = K1;
        else if (isK2) lnK_db[i] = K2;
        else {
            // fallback: mantém 0.0 e avisa 
            std::cerr << "[WARN] Nao reconheci a reacao para alinhar lnK: " << eq << "\n";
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

int main(int argc, char **argv) {

  // Select the reactive liquid EOS for cross-validation; keep the original default.
  auto ionic_model = IonicModel::DebyeHuckelBorn;
  if (argc == 2 && std::string_view(argv[1]) == "--ionic-model=DebyeHuckelOnly")
    ionic_model = IonicModel::DebyeHuckelOnly;
  else if (argc != 1 && !(argc == 2 && std::string_view(argv[1]) == "--ionic-model=DebyeHuckelBorn"))
    return 2;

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

  Vec<double> pH_calc, pH_chute_solver;

  // pH experimental
  Vec<double> pH_exp = {3.71, 3.58, 3.46, 3.22,3.05, 3.01, 2.97, 3.76, 3.63, 3.52, 3.36, 3.14, 3.07, 3.04, 3.89, 3.72, 3.59, 3.42, 3.25, 3.18, 3.12, 3.97, 3.77, 3.56, 3.35, 3.28, 3.23, 3.97, 3.63, 3.47, 3.34, 3.32, 4.11, 3.78, 3.59,3.54, 3.49};  

  // pH ePC-SAFT advanced
  Vec<double> pH_adv = {3.701, 3.613, 3.525, 3.314,3.143, 3.102, 3.072, 3.737, 3.647, 3.536, 3.347, 3.173, 3.112, 3.070, 3.81, 3.71, 3.60, 3.41, 3.23, 3.16, 3.09, 3.827,3.704, 3.502, 3.316, 3.240, 3.154, 3.875, 3.647, 3.447, 3.364, 3.269, 4.083, 3.794, 3.574,3.484, 3.378};

  auto nCases = TP_exp.size();

  // Verify if sizes are consistent
  if (pH_exp.size() != nCases || pH_adv.size() != nCases) 
  {
    out << "[ERRO] Inconsistent data sizes.\n";
    out.close();
    return 1;
  }

  // ===== Escolha do caso(s) =====
  //auto k = 32;
  //nCases = 2;
  for (auto k = 0; k < nCases; ++k) // loop sobre todos os casos
  { 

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

      static char alg6[7] = {};
      std::strncpy(alg6, optimizer.get_algorithm_name(), 6);      
      print_row(alg6, x_liq, x_vap, muL, muV, G);
      out << "==========================================================================\n\n";
        

    } catch (std::exception &e) {
      out << "[ERRO] NLOPT falhou na minimização inicial: " << e.what() << "\n";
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

    const auto totals_liq_flash = compute_carbonate_element_totals(n_liq_flash);
    const auto totals_make_initial_carbonate_guesses = compute_carbonate_element_totals(n_liq0_rxn);
    const auto initial_element_scale = std::max({std::abs(totals_liq_flash.C),
                                                 std::abs(totals_liq_flash.H),
                                                 std::abs(totals_liq_flash.O), 1.0});
    const auto initial_element_tolerance = 1.e-8 * initial_element_scale;
    const auto initial_charge_scale = std::abs(n_liq0_rxn[2]) + std::abs(n_liq0_rxn[3])
      + std::abs(n_liq0_rxn[4]) + 2.0 * std::abs(n_liq0_rxn[5]);
    const auto initial_charge_tolerance = std::max(1.e-10, 1.e-8 * std::max(initial_charge_scale, 1.0));
    const auto initial_state_check = validate_carbonate_liquid_state(
      n_liq0_rxn, totals_liq_flash,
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
    catch (const std::exception& e) { out << "Falha BD reacoes: " << e.what(); return 0; }
    if (!check_components_in_db(rs, species_names_Liq_rxn, out)) {
      out << "Componentes requeridos nao encontrados no banco de reacoes." << std::endl; return 0;
    }
    auto stoich = build_stoichiometric_matrix(rs, true, out);
    const auto& sys = stoich;
    if (sys.nu.empty() || sys.nu[0].empty()) { out << "ν com dimensoes nulas." << std::endl; return 0; }

    // teste de robustez da leitura do banco de dados
    //run_robustness_tests(out,rs,T,P,true);

    // Alinhar a matriz estequiométrica à ordem de espécies usada pelo solver
    auto align_stoich_columns = [&](const Vec<String>& solver_order)
    {
      Vec<Vec<double>> aligned(sys.nu.size(), Vec<double>(solver_order.size(), 0.0));

      auto find_in_stoich = [&](const String& solver_name)
      {
        auto it = std::find_if(sys.species.begin(), sys.species.end(),
          [&](const String& s)
          {
            // Remove qualquer informação de fase ("(aq)", "(l)", etc.) para comparar
            const auto base = s.substr(0, s.find('('));
            return base == solver_name;
          });

        if (it == sys.species.end())
        {
          throw std::runtime_error("Espécie do solver não encontrada na matriz estequiométrica: "
            + std::string(solver_name));
        }

        return static_cast<std::size_t>(std::distance(sys.species.begin(), it));
      };

      for (std::size_t rxn = 0; rxn < sys.nu.size(); ++rxn)
      {
        for (std::size_t j = 0; j < solver_order.size(); ++j)
        {
          const auto stoich_col = find_in_stoich(solver_order[j]);
          aligned[rxn][j] = sys.nu[rxn][stoich_col];
        }
      }

      return aligned;
    };

    auto stoich_matrix_solver_order = align_stoich_columns(species_names_Liq_rxn);

    // Verificar a eletroneutralidade da fase líquida inicial.
    // A base de espécies do solver reativo segue `species_names_Liq_rxn`,
    // enquanto o banco de reações utiliza a ordem retornada por `stoich.species`.
    // `is_electroneutral` faz o alinhamento internamente antes de checar as cargas.
    auto tol_ElecNeutrality = 1.e-12;
    static double initial_liquid_charge;
    out << std::scientific << std::setprecision(16);
    if (!is_electroneutral(n_liq0_rxn, stoich, rs, species_names_Liq_rxn,
      initial_liquid_charge, tol_ElecNeutrality))
    {
      out << "[ERRO] A composição líquida inicial não é eletricamente neutra, mesmo após o balanço interno.";
      out << " Carga líquida inicial (em unidades de carga elementar) = " << initial_liquid_charge
          << " (tol = " << tol_ElecNeutrality << ").\n";
      return 0;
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
    
    // calculo dos totais por espécie
    auto nSpecies = species_names_Liq_rxn.size(); // pois água e CO2 se repetem em ambas as fases
    DVec total_species(nSpecies);
    for (auto i = 0; i < nSpecies; ++i) 
    {
      if (i == waterIdx) // H2O
        total_species[i] = nliq[i] + nvap[0];
      else if (i == co2Idx) // CO2
        total_species[i] = nliq[i] + nvap[1];
      else
        total_species[i] = nliq[i]; // demais espécies só na fase líquida
    }

    auto systemSize = nliq.size() + nvap.size() + nReactions;
    DVec variable_residuals(systemSize);
    DVec equation_residuals(systemSize);

    auto max_outer_iterations = 100;
    auto max_inner_iterations = 100;
    auto tolMultSolver = 1.e-8;

    DVec xliqNewton(ncomp_Liq_rxn), xvapNewton(ncomp_Vap);

    auto solverResult = solve_water_co2_phase_chemical_equilibrium(T,P,lnK,
      stoich_matrix_solver_order,nliq,nvap,xliqNewton,xvapNewton,reaction_coordinates,
      total_species,equation_residuals,variable_residuals,
      parameters_Liq_rxn,parameters_Vap,SigmaComponents_Liq_rxn,SigmaComponents_Vap,
      sigma_function_of_T,kij_function_of_T,species_names_Liq_rxn,species_names_Vap,
      infinite_dilution_ln_fugacities,pure_water_ln_fugacity,
      co2Idx,waterIdx,max_outer_iterations,max_inner_iterations,tolMultSolver,out);
    if (!solverResult.converged)
    {
      out << "[ERRO] Estado final rejeitado: solver reativo nao convergiu.\n";
      return 1;
    }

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

    double total_n_liq = 0.0, total_n_vap = 0.0;
    for (double ni : nliq) total_n_liq += ni;
    for (double ni : nvap) total_n_vap += ni;

    out << "\n==================== Resultados Finais do Solver Reativo ====================\n";
    out << std::scientific << std::setprecision(12);
    out << "Convergencia: " << (solverResult.converged ? "Sim" : "Nao") << "\n";
    out << "Iteracoes externas de Newton: " << solverResult.outer_iterations << "\n";
    out << "Norma das variaveis independentes: " << solverResult.variable_norm << "\n";
    out << "Norma das equacoes: " << solverResult.equation_norm << "\n";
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
    const auto totals_liq_final = compute_carbonate_element_totals(nliq);
    const auto totals_vap_final = compute_carbonate_vapor_element_totals(species_names_Vap, nvap);
    const CarbonateElementTotals totals_system_final{
      totals_liq_final.C + totals_vap_final.C,
      totals_liq_final.H + totals_vap_final.H,
      totals_liq_final.O + totals_vap_final.O
    };
    const auto final_charge_scale = std::abs(nliq[2]) + std::abs(nliq[3])
      + std::abs(nliq[4]) + 2.0 * std::abs(nliq[5]);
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
    static double final_liquid_charge;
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
    out << "pH ePC-SAFT flash reativo (calc):  " << final_pH << "\n";
    out << "=============================================================\n\n";
    pH_calc.push_back(final_pH);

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
  out << "Caso\tT(K)\t\t\t\tP(bar)\t\tpH_exp\t\tpH_chute_solver\tpH_ePC-SAFT_adv\tpH_ePC-SAFT_calc\tErro_relativo\n";
  for (auto k = 0; k < pH_calc.size(); ++k) 
  {
    auto rel_err = std::fabs(1.0 - pH_calc[k] / pH_adv[k]);    
    out << (k+1) << "\t\t\t" << TP_exp[k].first << "\t" << TP_exp[k].second << "\t"
        << pH_exp[k] << "\t" << pH_chute_solver[k] << "\t\t\t\t"
        << pH_adv[k] << "\t\t\t\t" << pH_calc[k] << "\t\t\t\t\t" << rel_err << "\n";
  }
  out << "==========================================================================\n";

  out.close();
  return 0;  
}
