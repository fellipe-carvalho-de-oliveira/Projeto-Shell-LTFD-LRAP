#include "../../../../../PCSAFT/PCSAFT.hpp"
#include "../../../../../databases/pcsaft/reading.hpp"
#include "../../../../../Utilities/equilibrium/equilibrium.hpp"
#include "../../../../../Utilities/equilibrium/gibbs_polish.hpp"

// Impõe x_H2O^L >= 0.5:  0.5*(nH2O + nCO2 + Nion) - nH2O <= 0
static void xH2O_ge_50pct(unsigned m, double* result, unsigned n,
  const double* var, double* grad, void* data)
{
  auto* md = static_cast<MinimizationData*>(data);
  (void)m; (void)n;

  // var[0] = n_H2O^L ; var[1] = n_CO2^L   (seu caso com 2 voláteis)
  const double nH2O_L = var[0];
  const double nCO2_L = var[1];

  // Soma dos íons FIXOS na fase líquida
  double Nion = 0.0;
  for (double v : md->n_ion_fixed) Nion += v;

  // c(var) <= 0  <=>  x_H2O^L >= 0.5
  result[0] = 0.5*(nH2O_L + nCO2_L + Nion) - nH2O_L;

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

std::pair<double, String> comparar_fracoes_convergencia(const Vec<double>& x_loc,
  const Vec<double>& y_loc, const Vec<double>& x_iso,
  const Vec<double>& y_iso, double tol)
{
    // Verificação de tamanhos compatíveis
    std::size_t n_local  = x_loc.size() + y_loc.size();
    std::size_t n_isofug = x_iso.size() + y_iso.size();

    if (n_local != n_isofug) {
        return {std::numeric_limits<double>::quiet_NaN(),
                "erro: tamanhos incompatíveis entre (x_loc|y_loc) e (x_iso|y_iso)"};
    }

    // Norma de valor máximo da diferença entre vetores concatenados
    auto max_abs_diff = 0.0;

    // Percorre x-part
    for (std::size_t i = 0; i < x_loc.size(); ++i) {
        max_abs_diff = std::max(max_abs_diff, std::abs(x_loc[i] - x_iso[i]));
    }
    // Percorre y-part
    for (std::size_t i = 0; i < y_loc.size(); ++i) {
        max_abs_diff = std::max(max_abs_diff, std::abs(y_loc[i] - y_iso[i]));
    }

    auto ok = (max_abs_diff <= tol);
    return {max_abs_diff, ok ? "convergiu" : "não convergiu"};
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

// === Objetivo com íons FIXOS (fora do vetor de decisão) ===
// var = [ n_H2O^L, n_CO2^L, ..., n_volateis^L ]  (apenas ncomp_Vap variáveis)
static double gibbs_objective_fixedIons(const Vec<double> &var, Vec<double> &grad, void *data)
{
  auto *md = static_cast<MinimizationData*>(data);
  const int ncompEqui = md->ncomp_Vap;   // voláteis (H2O, CO2, ...)
  const int ncompLiq  = md->ncomp_Liq;   // voláteis + íons
  const int nIonic    = ncompLiq - ncompEqui;

  static Vec<double> n_liq, n_vap, x_liq, x_vap, mu_liq, mu_vap, dmuL, dmuV;
  if ((int)n_liq.size() != ncompLiq) { n_liq.assign(ncompLiq,0.0); x_liq.assign(ncompLiq,0.0); mu_liq.assign(ncompLiq,0.0); dmuL.assign(ncompLiq*ncompLiq,0.0); }
  if ((int)n_vap.size() != ncompEqui) { n_vap.assign(ncompEqui,0.0); x_vap.assign(ncompEqui,0.0); mu_vap.assign(ncompEqui,0.0); dmuV.assign(ncompEqui*ncompEqui,0.0); }

  // líquido: voláteis = variáveis
  double sum_liq = 0.0, sum_vap = 0.0;
  for (int i=0; i<ncompEqui; ++i) { n_liq[i] = var[i]; sum_liq += n_liq[i]; }
  // líquido: íons = FIXOS (vindos de md->n_ion_fixed[q])
  for (int q=0; q<nIonic; ++q) { n_liq[ncompEqui+q] = (q < (int)md->n_ion_fixed.size() ? md->n_ion_fixed[q] : 0.0); sum_liq += n_liq[ncompEqui+q]; }

  // vapor por balanço global (íon não vai para vapor)
  for (int i=0; i<ncompEqui; ++i) {
    const double nT_i = md->n_total[i] + md->n_total[i + ncompLiq];
    n_vap[i] = nT_i - n_liq[i];
    sum_vap += n_vap[i];
    if (n_vap[i] < -1e-14 || n_liq[i] < -1e-14)
      return 1e50 + 1e20*(std::max(0.0,-n_vap[i]) + std::max(0.0,-n_liq[i]));
  }

  // frações
  const double eps = 1e-40;
  for (int i=0; i<ncompLiq;  ++i) x_liq[i] = n_liq[i] / std::max(sum_liq, eps);
  for (int i=0; i<ncompEqui; ++i) x_vap[i] = n_vap[i] / std::max(sum_vap, eps);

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
  for (int i=0; i<ncompLiq;  ++i) G += n_liq[i]*mu_liq[i];
  for (int i=0; i<ncompEqui; ++i) G += n_vap[i]*mu_vap[i];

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
    fout << "# T(K)\t" << md->T << "\tP(Pa)\t" << md->P << "\tmolality(mol/kg)\t" << md->molality << "\n";
    fout << "# species_liq:"; for (int i = 0; i < ncompLiq; ++i)  fout << (i ? "," : "\t") << md->species_names_Liq[i];
    fout << "\n# species_vap:"; for (int i = 0; i < ncompEqui; ++i) fout << (i ? "," : "\t") << md->species_names_Vap[i];
    fout << "\n# mu_residue = mu_liq - mu_vap (should tend to zero)\n\n";

    // cabeçalho de colunas (iter antes de algo)
    col_str(fout, "Iter", W_ITER, /*left=*/true);   // texto à esquerda
    col_str(fout, "Algorithm", W_ALGO, /*left=*/true);   // texto à esquerda

    // daqui pra frente, cabeçalhos numéricos à DIREITA
    for (int i = 0; i < ncompLiq;  ++i)
      col_str(fout, "x_liq(" + md->species_names_Liq[i] + ")", W_NUM, /*left=*/false);

    for (int i = 0; i < ncompEqui; ++i)
      col_str(fout, "x_vap(" + md->species_names_Vap[i] + ")", W_NUM, /*left=*/false);

    col_str(fout, "obj", W_NUM, /*left=*/false);

    for (int j = 0; j < ncompEqui; ++j)
      col_str(fout, "mu_residue(" + md->species_names_Vap[j] + ")", W_NUM, /*left=*/false);

    for (int q = 0; q < nIonic;    ++q)
      col_str(fout, "nIon(" + md->species_names_Liq[ncompEqui + q] + ")", W_NUM, /*left=*/false);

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
  for (int i = 0; i < ncompLiq;  ++i) col_num(fout, x_liq[i], W_NUM);
  for (int i = 0; i < ncompEqui; ++i) col_num(fout, x_vap[i], W_NUM);
  col_num(fout, G, W_NUM);
  for (int j = 0; j < ncompEqui; ++j) col_num(fout, r[j], W_NUM);
  for (int q = 0; q < nIonic;    ++q) col_num(fout, n_liq[ncompEqui + q], W_NUM);

  fout << '\n';
  fout.close();

  ++iter;
}

  return G;
}

void calcular_G_para_fração_molar_equilibrio(double nMolLiq, double nMolVap, Vec<double> &xLiqEqui,
  Vec<double> &yVapEqui, double T, double P, double &G_equi, MinimizationData* md)
{
  auto Pr = 1.e5; // in Pa, 1 bar

  Vec<double> nLiq(4), nVap(2);
  nLiq[0] = nMolLiq * xLiqEqui[0]; // H2O na fase líquida
  nLiq[1] = nMolLiq * xLiqEqui[1]; // CO2 na fase líquida
  nLiq[2] = nMolLiq * xLiqEqui[2]; // Cl- na fase líquida
  nLiq[3] = nMolLiq * xLiqEqui[3]; // Na+ na fase líquida
  nVap[0] = nMolVap * yVapEqui[0]; // H2O na fase vapor
  nVap[1] = nMolVap * yVapEqui[1]; // CO2 na fase vapor
  G_equi = 0.;
  int ncompLiq = md->ncomp_Liq;
  int ncompVap = md->ncomp_Vap;
  Vec<double> muLiq(ncompLiq), muVap(ncompVap);

  // starting cálculo usando coeficientes de fugacidade
  bool convergeDensity;  
  // settings for liquid phase
  int phaseFlagLiq = 0;
  Vec<double> lnFugCoeffLiq(ncompLiq), DlnFugCoeffDTLiq(ncompLiq), 
    DlnFugCoeffDPLiq(ncompLiq), DlnFugCoeffDxLiq(ncompLiq * ncompLiq);
  getlnFugAndDerivfromTP(phaseFlagLiq, lnFugCoeffLiq, DlnFugCoeffDPLiq, DlnFugCoeffDTLiq, DlnFugCoeffDxLiq, T, P, xLiqEqui, md->parameters_Liq,
    true, true, convergeDensity, md->sigma_function_of_T, md->SigmaComponents_Liq,
    md->kij_function_of_T, md->species_names_Liq);    

  // settings for vapor phase
  int phaseFlagVap = 1;
  Vec<double> lnFugCoeffVap(ncompVap), DlnFugCoeffDTVap(ncompVap), 
    DlnFugCoeffDPVap(ncompVap), DlnFugCoeffDxVap(ncompVap * ncompVap);
  getlnFugAndDerivfromTP(phaseFlagVap, lnFugCoeffVap, DlnFugCoeffDPVap, DlnFugCoeffDTVap, DlnFugCoeffDxVap, T, P, yVapEqui, md->parameters_Vap,
    true, true, convergeDensity, md->sigma_function_of_T, md->SigmaComponents_Vap,
    md->kij_function_of_T, md->species_names_Vap);

  for (auto i = 0; i < ncompLiq; ++i)
  {
    muLiq[i] = std::log(xLiqEqui[i])+lnFugCoeffLiq[i];
    G_equi += nLiq[i] * muLiq[i];
  }
  for (auto i = 0; i < ncompVap; ++i)
  {
    muVap[i] = std::log(yVapEqui[i])+lnFugCoeffVap[i];
    G_equi += nVap[i] * muVap[i];
  }
  // end cálculo usando coeficientes de fugacidade 
}

void sigma_function_of_T(int ncomp_changing_sigma, double T, 
  const Vec<Pair<String,int>> &components, Vec<double> &sigma0, Vec<double> &sigma, 
  Vec<double> &sigmaT, Vec<double> &sigmaTT)
{
  static int index;
  static auto a1 = 10.11,a2 = -0.01775,b1 = -1.417,b2 = -0.01146; // parameters for water2B
  for (auto i = 0; i < ncomp_changing_sigma; i++)
  {
    index = components[i].second;
    if (components[i].first == "Water2B")
    {
      sigma[index] = sigma0[index] + a1 * std::exp(a2 * T) + b1 * std::exp(b2 * T);
      sigmaT[index] = a1 * a2 * std::exp(a2 * T) + b1 * b2 * std::exp(b2 * T);
      sigmaTT[index] = a1 * a2 * a2 * std::exp(a2 * T) + b1 * b2 * b2 * std::exp(b2 * T);        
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
      if (((components[i] == "Water2B") && (components[j] == "CO2_induced")) 
        || ((components[i] == "CO2_induced") && (components[j] == "Water2B"))) 
      {
        a = 0.0122;
        b = 0.0003016;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      } 
      else if (((components[i] == "Water2B") && (components[j] == "Na+"))
        || ((components[i] == "Na+") && (components[j] == "Water2B"))) 
      {
        a = 0.000455; // deveria ser 2.37999 segundo held(2014) epc-saft  revised
        b = -0.007981;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }            
      else if (((components[i] == "Water2B") && (components[j] == "Cl-"))
        || ((components[i] == "Cl-") && (components[j] == "Water2B")))
      {
        a = -0.25;
        b = 0.0;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }
      else if (((components[i] == "Water2B") && (components[j] == "NO3-"))
        || ((components[i] == "NO3-") && (components[j] == "Water2B")))
      {
        a = 0.098;
        b = 0.0;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }      
      else if (((components[i] == "CO2_induced") && (components[j] == "Na+"))
        || ((components[i] == "Na+") && (components[j] == "CO2_induced"))) 
      {
        a = 0.178;
        b = -0.005642;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }      
      else if (((components[i] == "CO2_induced") && (components[j] == "Cl-"))
        || ((components[i] == "Cl-") && (components[j] == "CO2_induced")))
      {
        a = 0.699;
        b = -0.00675;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }
      else if (((components[i] == "CO2_induced") && (components[j] == "NO3-"))
        || ((components[i] == "NO3-") && (components[j] == "CO2_induced")))
      {
        a = 0.898;
        b = -4.150e-3;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      } 
      else if (((components[i] == "CO2_induced") && (components[j] == "HCO3-"))
        || ((components[i] == "HCO3-") && (components[j] == "CO2_induced")))
      {
        a = 1.;
        b = 0.;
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
      else if (((components[i] == "Na+") && (components[j] == "NO3-"))
        || ((components[i] == "NO3-") && (components[j] == "Na+")))
      {
        a = -0.30;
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
      else if (((components[i] == "K+") && (components[j] == "NO3-"))
        || ((components[i] == "NO3-") && (components[j] == "K+")))
      {
        a = -0.585;
        b = 0.0;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }    
      else if (((components[i] == "Mg+2") && (components[j] == "NO3-"))
        || ((components[i] == "NO3-") && (components[j] == "Mg+2")))
      {
        a = 0.285;
        b = 0.0;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }        
      else if (((components[i] == "Water2B") && (components[j] == "K+"))
        || ((components[i] == "K+") && (components[j] == "Water2B"))) 
      {
        a = 0.199; 
        b = -4.012e-3;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      } 
      else if (((components[i] == "CO2_induced") && (components[j] == "K+"))
        || ((components[i] == "K+") && (components[j] == "CO2_induced")))
      {
        a = 0.297;
        b = 2.210e-3;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }   
      else if (((components[i] == "Water2B") && (components[j] == "Mg+2"))
        || ((components[i] == "Mg+2") && (components[j] == "Water2B"))) 
      {
        a = -0.25; 
        b = 0.;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }    
      else if (((components[i] == "Water2B") && (components[j] == "HCO3-"))
        || ((components[i] == "HCO3-") && (components[j] == "Water2B"))) 
      {
        a = 0.; 
        b = 0.;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }                
      else if (((components[i] == "CO2_induced") && (components[j] == "Mg+2"))
        || ((components[i] == "Mg+2") && (components[j] == "CO2_induced")))
      {
        a = -0.619;
        b = 5.691e-3;
        kij[j+i*n] = kij[i+j*n] = a + b * (T - Tstar);
        kijT[j+i*n] = kijT[i+j*n] = b;
        kijTT[j+i*n] = kijTT[i+j*n] = 0.0;
      }                                    
      else std::cout << "No binary interaction parameters could be calculated between the components: " 
        << components[i] << " - " << components[j] << std::endl;

    }
  }

}

int main() {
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

  // ---- LIQ ----
  Vec<double> EsteqCoeff_ions{1.,1.};
  Vec<String> species_names_Liq{"Water2B", "CO2_induced", "HCO3-", "Na+"}; //to get pcsaft parameters
  auto waterIdx = 0;
  int ncomp_Liq = species_names_Liq.size();
  Vec<String> changingSigma_Liq {"Water2B"};
  auto ncompChangindSigma_Liq = changingSigma_Liq.size();
  Vec<Pair<String,int>> SigmaComponents_Liq(ncompChangindSigma_Liq);
  getSigmaComponentsPair(ncomp_Liq, ncompChangindSigma_Liq, species_names_Liq,
      changingSigma_Liq, SigmaComponents_Liq);

  param parameters_Liq;
  parameters_Liq.set_elements_size_ion(ncomp_Liq);
  Vec<String> pcsaft_type_Liq(ncomp_Liq);
  Map<String,PcsaftEOSModel> types_Liq{{"PCSAFT", PCSAFT},{"A_PCSAFT", A_PCSAFT},{"E_PCSAFT", E_PCSAFT}};
  read_pcsaft_database(ncomp_Liq, species_names_Liq, databasePath, types_Liq, pcsaft_type_Liq, parameters_Liq);

  // ---- VAP ----
  Vec<String> species_names_Vap{"Water2B", "CO2_induced"};
  int ncomp_Vap = species_names_Vap.size();
  Vec<String> changingSigma_Vap {"Water2B"};
  auto ncompChangindSigma_Vap = changingSigma_Vap.size();
  Vec<Pair<String,int>> SigmaComponents_Vap(ncompChangindSigma_Vap);
  getSigmaComponentsPair(ncomp_Vap, ncompChangindSigma_Vap, species_names_Vap,
      changingSigma_Vap, SigmaComponents_Vap);

  param parameters_Vap;
  parameters_Vap.set_elements_size_assoc(ncomp_Vap);
  Vec<String> pcsaft_type_Vap(ncomp_Vap);
  Map<String,PcsaftEOSModel> types_Vap{{"PCSAFT", PCSAFT},{"A_PCSAFT", A_PCSAFT},{"E_PCSAFT", E_PCSAFT}};
  read_pcsaft_database(ncomp_Vap, species_names_Vap, databasePath, types_Vap, pcsaft_type_Vap, parameters_Vap);

  // Wrap the EOS setup for the post-SLSQP Gibbs polish.
  const GibbsPolishPhase liquid_model{parameters_Liq, SigmaComponents_Liq, species_names_Liq};
  const GibbsPolishPhase vapor_model{parameters_Vap, SigmaComponents_Vap, species_names_Vap};

  // Legacy reference uses zero standard Gibbs terms; unused database reads removed.

  // Condições (mantidas)
  std::vector<double> T{313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    313.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    323.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    333.15,    283.15,    283.15,    283.15,    283.15,    283.15,    288.15,    288.15,    288.15,    288.15,    288.15,    293.15,    293.15,    293.15,    293.15,    293.15,    298.15,    298.15,    298.15,    298.15,    298.15};
  std::vector<double> P{357000.0,    708000.0,    913000.0,    1289000.0,    1990000.0,    310000.0,    856000.0,    1200000.0,    1605000.0,    1901000.0,    371000.0,    824000.0,    1221000.0,    1605000.0,    1990000.0,    376000.0,    826000.0,    1222000.0,    1619000.0,    2035000.0,    579000.0,    939000.0,    1292000.0,    1695000.0,    1975000.0,    362000.0,    793000.0,    1210000.0,    1599000.0,    2017000.0,    399000.0,    807000.0,    1188000.0,    1605000.0,    1993000.0,    346000.0,    830000.0,    1204000.0,    1603000.0,    1958000.0,    369000.0,    762000.0,    1363000.0,    1592000.0,    1792000.0,    378000.0,    822000.0,    1185000.0,    1593000.0,    1988000.0,    404000.0,    790000.0,    1191000.0,    1598000.0,    2016000.0,    342000.0,    853000.0,    1200000.0,    1595000.0,    1955000.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0,    101315.0};
  std::vector<double> molality{0.05000,    0.05000,    0.05000,    0.05000,    0.05000,    0.10000,    0.10000,    0.10000,    0.10000,    0.10000,    0.50000,    0.50000,    0.50000,    0.50000,    0.50000,    1.00000,    1.00000,    1.00000,    1.00000,    1.00000,    0.05000,    0.05000,    0.05000,    0.05000,    0.05000,    0.10000,    0.10000,    0.10000,    0.10000,    0.10000,    0.50000,    0.50000,    0.50000,    0.50000,    0.50000,    1.00000,    1.00000,    1.00000,    1.00000,    1.00000,    0.05000,    0.05000,    0.05000,    0.05000,    0.05000,    0.10000,    0.10000,    0.10000,    0.10000,    0.10000,    0.50000,    0.50000,    0.50000,    0.50000,    0.50000,    1.00000,    1.00000,    1.00000,    1.00000,    1.00000,    0.10333,    0.20179,    0.30049,    0.39971,    0.50043,    0.09957,    0.20046,    0.30001,    0.39899,    0.50885,    0.10314,    0.20110,    0.30064,    0.39754,    0.49825,    0.10843,    0.19909,    0.29908,    0.40206,    0.49876};
  auto nCases = T.size();
  Vec<double> CO2molFrac(nCases);
  Vec<Vec<std::pair<String,double>>> IonMolalityByCase(nCases);

  // Entrada com frações de equilíbrio
  Vec<double> xliqEqui(4);
  Vec<double> yVapEqui(2);  
  std::ifstream input_file("molFracEquilibrium.dat");
  if (!input_file.is_open()) {
    out << "[ERRO] Falha ao abrir molFracEquilibrium.dat\n";
    out.close();
    return 1;
  }

  // ===== Escolha do caso(s) =====
  //auto k = 6;
  for (auto k = 0; k < nCases; ++k) // loop sobre todos os casos
  {

    input_file >> xliqEqui[0] >> xliqEqui[1] >> xliqEqui[2] >> xliqEqui[3] >> yVapEqui[0] >> yVapEqui[1];

    // ===== Info gerais / Cabeçalho do caso =====
    auto temp  = T[k];
    auto press = P[k];
    auto mfix  = molality[k];
    out << "Caso " << (k+1) << "\n";
    out << "  T = " << temp  << " K\n";
    out << "  P = " << press << " Pa (" << press/1e5 << " bar)\n";
    out << "  Molalidade (KCl) = " << mfix << " mol/kg\n\n";

    out << "Componentes (Liq): ";
    for (int i = 0; i < ncomp_Liq; ++i) {
      out << species_names_Liq[i] << (i+1<ncomp_Liq ? ", " : "\n");
    }
    out << "Componentes (Vap): ";
    for (int i = 0; i < ncomp_Vap; ++i) {
      out << species_names_Vap[i] << (i+1<ncomp_Vap ? ", " : "\n");
    }
    out << "Estequiometria dos íons (nu): ";
    for (int i = 0; i < (int)EsteqCoeff_ions.size(); ++i) {
      out << species_names_Liq[2 + i] << "=" << EsteqCoeff_ions[i]
          << (i+1<(int)EsteqCoeff_ions.size() ? ", " : "\n");
    }
    out << "\n";

    // ======= Preparação do "feed compatível" com o flash =======
    auto Pr = 101325.0; // 1 atm
    Vec<double> G_std_Liq(ncomp_Liq,0.);
    Vec<double> G_std_Vap(ncomp_Vap,0.);
    auto M_H2O = 18.01528/1000.0;  // kg/mol

    auto nEquiComp = ncomp_Vap;
    auto nIonicSpecies = ncomp_Liq - nEquiComp; // 2 íons

    // Base não eletrolítica (H2O+CO2)
    auto beta = 0.50;
    auto NnvT = 1.00;
    auto a = EsteqCoeff_ions[0] * mfix * M_H2O;
    auto b = EsteqCoeff_ions[1] * mfix * M_H2O;

    auto nL_nv = (1.0 - beta) * NnvT;
    auto nV_nv = beta * NnvT;

    auto sum_nv_xL = xliqEqui[0] + xliqEqui[1];
    if (!(sum_nv_xL > 0.0)) {
      out << "[ERRO] sum_nv_xL <= 0.\n";
      out.close();
      return 1;
    }
    auto nL = nL_nv / sum_nv_xL;

    // moles por espécie (derivados do flash)
    auto nH2O_L = xliqEqui[0] * nL;
    auto nCO2_L = xliqEqui[1] * nL;
    auto nPlus_L  = a * nH2O_L;
    auto nMinus_L = b * nH2O_L;

    auto nH2O_V = yVapEqui[0] * nV_nv;
    auto nCO2_V = yVapEqui[1] * nV_nv;

    auto N_H2O_T = nH2O_L + nH2O_V;
    auto N_CO2_T = nCO2_L + nCO2_V;

    out << "Feed total não eletrolítico (compatível):\n";
    out << "  N_H2O^T = " << std::setprecision(12) << N_H2O_T
        << "  N_CO2^T = " << N_CO2_T << "\n";
    out << std::setprecision(10);
    out << "Íons fixos na fase líquida (a partir de m e n_H2O^L):\n";
    out << "  n(" << species_names_Liq[2] << ") = " << nPlus_L  << " mol\n";
    out << "  n(" << species_names_Liq[3] << ") = " << nMinus_L << " mol\n\n";

    // Feed (totais nos índices da fase vapor)
    Vec<double> n_feed(ncomp_Liq + ncomp_Vap, 0.0);
    n_feed[ncomp_Liq + 0] = N_H2O_T;
    n_feed[ncomp_Liq + 1] = N_CO2_T;

    MinimizationData min_data{
      penalizeObjFunc, /*print_log*/ true, /*bestFobj*/ 1.e20, /*bestIter*/ 0,
      temp, press, Pr, mfix,
      EsteqCoeff_ions, waterIdx, n_feed,
      ncomp_Liq, ncomp_Vap,
      parameters_Liq, parameters_Vap, G_std_Liq, G_std_Vap,
      SigmaComponents_Liq, SigmaComponents_Vap,
      species_names_Liq, species_names_Vap,
      sigma_function_of_T, kij_function_of_T, /*has_electrolytes=*/(nIonicSpecies>0)
    };
    min_data.n_ion_fixed = { nPlus_L, nMinus_L }; // íons FIXOS na fase líquida
    min_data.out_filename = filename;

    // ======== Variáveis de decisão: SOMENTE voláteis (íons fixos) ========
    auto nvar = nEquiComp; // H2O^L, CO2^L
    Vec<double> n(nvar, 0.0);

    // bounds (só voláteis)
    Vec<double> lb(nvar, 1.e-12), ub(nvar, 0.0);
    ub[0] = N_H2O_T;
    ub[1] = N_CO2_T;
    Vec<double> ineq_tol{1.e-12}; // tolerância para desigualdades
    n = Vec<double>{1.e-2, 1.e-2}; // chute inicial para DIRECT, é irelevante ele produz um chute interno. Só precisamos iniciar o vetor com valores não nulos.

    // Parâmetros comparação entre frações molares por otimização local e isofugacidade
    std::pair<double, String> compMolFrac_loc_isofug;
    auto tolCompLocIsofug = 1.e-12;

    // --------------------- OTIMIZAÇÃO GLOBAL ------------------
    nlopt::opt glob(nlopt::GN_ORIG_DIRECT_L, nvar); // aceita restrição desigualdade
    //nlopt::opt glob(nlopt::GN_DIRECT_L, nvar); // não aceita restrição desigualdade
    //nlopt::opt glob(nlopt::GN_DIRECT_L_RAND_NOSCAL, nvar);
    //nlopt::opt glob(nlopt::GN_ESCH, nvar);
    glob.set_lower_bounds(lb);
    glob.set_upper_bounds(ub);
    min_data.print_interval = 1;
    min_data.algo_name = glob.get_algorithm_name();
    min_data.algo_name = min_data.algo_name.substr(0, 10); // 10 primeiros caracteres
    glob.set_min_objective(gibbs_objective_fixedIons, &min_data);
    glob.add_inequality_mconstraint(xH2O_ge_50pct, &min_data, ineq_tol); // restrição de mínimo 50% H2O na fase líquida
    glob.set_maxeval(500);
    auto tol_abs_glob = 1.e-3;
    glob.set_xtol_abs(tol_abs_glob);
    glob.set_ftol_abs(tol_abs_glob);

    auto G_glob = 0.0, G_loc = 0.0, G_iso = 0.0;
    Vec<double> x_liq_glob(ncomp_Liq, 0.0), x_vap_glob(ncomp_Vap, 0.0);
    Vec<double> n_vap_calc(ncomp_Vap, 0.0);
    auto n_liq_total_glob = 0.0, n_vap_total_glob = 0.0;

    try {
      auto start = std::clock();  
      nlopt::result res_glob = glob.optimize(n, G_glob);
      auto duration = (std::clock() - start) / (double) CLOCKS_PER_SEC;

      for (auto i = 0; i < nEquiComp; i++)
        n_vap_calc[i] = n_feed[i] + n_feed[i + ncomp_Liq] - n[i];

      // totais por fase
      for (int i = 0; i < nEquiComp; ++i) {
        n_liq_total_glob += n[i];
        n_vap_total_glob += n_vap_calc[i];
      }
      for (int i = 0; i < nIonicSpecies; ++i)
        n_liq_total_glob += min_data.n_ion_fixed[i];

      // frações
      for (int i = 0; i < nEquiComp; ++i)
        x_liq_glob[i] = n[i] / n_liq_total_glob;
      for (int i = 0; i < nIonicSpecies; ++i)
        x_liq_glob[i + nEquiComp] = min_data.n_ion_fixed[i] / n_liq_total_glob;
      for (int i = 0; i < nEquiComp; ++i)
        x_vap_glob[i] = n_vap_calc[i] / n_vap_total_glob;

      // ===== Relatório Global =====
      out << "==================== GLOBAL ====================\n";
      out << "Algoritmo: " << glob.get_algorithm_name() << "\n";
      // Record the optimizer's return code in the report.
      out << "NLopt global status: " << static_cast<int>(res_glob) << '\n';
      out << "xtol_abs: " << std::scientific << tol_abs_glob << " | ftol_abs: " << std::scientific << glob.get_ftol_abs() << "\n";
      out << "Max eval: " << glob.get_maxeval() << " | Num evals: " << glob.get_numevals() << "\n";
      out << "Tempo: " << duration << " s\n";
      out << "G(global): " << std::scientific << G_glob << std::fixed << "\n\n";

      out << "Totais (mol): n_liq = " << n_liq_total_glob << " | n_vap = " << n_vap_total_glob << "\n";
      out << "Frações molares (líquido):\n";
      for (int i = 0; i < nEquiComp; ++i)
        out << "  x(" << species_names_Vap[i] << ") = " << x_liq_glob[i] << "\n";
      for (int i = 0; i < nIonicSpecies; ++i)
        out << "  x(" << species_names_Liq[i + nEquiComp] << ") = " << x_liq_glob[i + nEquiComp] << "\n";
      out << "Frações molares (vapor):\n";
      for (int i = 0; i < nEquiComp; ++i)
        out << "  y(" << species_names_Vap[i] << ") = " << x_vap_glob[i] << "\n";
      out << "========================================================\n\n";

      // --------------------- OTIMIZAÇÃO LOCAL ------------------
      //nlopt::opt loc(nlopt::LN_COBYLA, nvar);
      nlopt::opt loc(nlopt::LD_SLSQP, nvar);
      loc.set_lower_bounds(lb);
      loc.set_upper_bounds(ub);
      min_data.print_interval = 1;
      min_data.algo_name = loc.get_algorithm_name();
      min_data.algo_name = min_data.algo_name.substr(0, 10); // 10 primeiros caracteres
      loc.set_min_objective(gibbs_objective_fixedIons, &min_data);
      loc.add_inequality_mconstraint(xH2O_ge_50pct, &min_data, ineq_tol); // restrição de mínimo 50% H2O na fase líquida   
      auto tol_abs_loc = 1.e-15;
      loc.set_xtol_abs(tol_abs_loc);
      loc.set_ftol_abs(tol_abs_loc);
      loc.set_maxeval(1000);

      auto start_loc = std::clock();
      G_loc = G_glob; // começa do global
      // NLopt preserves its best point on a roundoff stop, which can still be polished.
      nlopt::result res_loc;
      try {
        res_loc = loc.optimize(n, G_loc);
      } catch (const nlopt::roundoff_limited &) {
        res_loc = loc.last_optimize_result();
      }
      auto duration_loc = (std::clock() - start_loc) / (double) CLOCKS_PER_SEC;

      // Verify isofugacity and refine the SLSQP split on the original feed basis.
      const GibbsPolishProblem problem{temp, press, {N_H2O_T, N_CO2_T}, min_data.n_ion_fixed,
        liquid_model, vapor_model, sigma_function_of_T, kij_function_of_T};
      const auto polish = polish_gibbs_split(problem, {n[0], n[1]});
      const auto &local = polish.state;
      out << std::scientific << std::setprecision(17)
          << "GIBBS_POLISH nlopt=" << static_cast<int>(res_loc)
          << " status=" << gibbs_polish_status_name(polish.status)
          << " iterations=" << polish.iterations
          << " r_before=" << polish.residual_before << " r_after=" << local.residual_norm
          << " g_before=" << polish.gibbs_before << " g_after=" << local.gibbs
          << " beta_before=" << polish.beta_before << " beta_after=" << local.beta()
          << " water_before=" << n[0] << " water_after=" << local.liquid_moles[0]
          << '\n' << std::fixed << std::setprecision(10);
      if (polish.status != GibbsPolishStatus::converged && polish.status != GibbsPolishStatus::already_converged) {
        out << "[ERRO] Polimento de Gibbs sem estado local aceito.\n";
        return 1;
      }

      // Report all local thermodynamic quantities from the accepted EOS evaluation.
      const auto &x_liq_loc = local.x;
      const auto &x_vap_loc = local.y;
      const auto n_liq_total_loc = local.liquid_total;
      const auto n_vap_total_loc = local.vapor_total;
      const auto beta_loc = local.beta();
      G_loc = local.gibbs;
      CO2molFrac[k] = x_liq_loc[1];

      // ===== Relatório Local =====
      out << "==================== LOCAL ====================\n";
      out << "Algoritmo: " << loc.get_algorithm_name() << "\n";
      out << "xtol_abs: " << std::scientific << tol_abs_loc << " | ftol_abs: " << std::scientific << loc.get_ftol_abs() << "\n";
      out << "Max eval: " << loc.get_maxeval() << " | Num evals: " << loc.get_numevals() << "\n";
      out << "Tempo: " << duration_loc << " s\n";
      out << "G(local): " << std::scientific << G_loc << std::fixed << "\n\n";

      out << "Totais (mol): n_liq = " << n_liq_total_loc << " | n_vap = " << n_vap_total_loc << " | beta = " << beta_loc << "\n";
      out << "Frações molares (líquido) - refinado:\n";
      for (int i = 0; i < nEquiComp; ++i)
        out << "  x(" << species_names_Vap[i] << ") = " << x_liq_loc[i] << "\n";
      for (int i = 0; i < nIonicSpecies; ++i)
        out << "  x(" << species_names_Liq[i + nEquiComp] << ") = " << x_liq_loc[i + nEquiComp] << "\n";
      out << "Frações molares (vapor) - refinado:\n";
      for (int i = 0; i < nEquiComp; ++i)
        out << "  y(" << species_names_Vap[i] << ") = " << x_vap_loc[i] << "\n";
      out << "========================================================\n\n";

      // --------------------- G nas frações do FLASH (Isofugacidade) ------------------
      calcular_G_para_fração_molar_equilibrio(n_liq_total_loc, n_vap_total_loc,
        xliqEqui, yVapEqui, temp, press, G_iso, &min_data);

      // --------------------- MATRIZ DE COMPARACAO (x, y, μ voláteis, G) ------------------
      // utilitário para calcular μ a partir de composições
      auto compute_mu = [&](Vec<double>& xL, Vec<double>& yV,
                            Vec<double>& muL, Vec<double>& muV)
      {
        Vec<double> dL(ncomp_Liq*ncomp_Liq,0.0), dV(ncomp_Vap*ncomp_Vap,0.0);
        double nL_=1.0,nV_=1.0;
        calculate_absolute_chemical_potentials(muL,dL,nL_,0,min_data.G_std_Liq,xL,ncomp_Liq,
            parameters_Liq,temp,press,Pr,
            sigma_function_of_T,SigmaComponents_Liq,
            kij_function_of_T,species_names_Liq);
        calculate_absolute_chemical_potentials(muV,dV,nV_,1,min_data.G_std_Vap,yV,ncomp_Vap,
            parameters_Vap,temp,press,Pr,
            sigma_function_of_T,SigmaComponents_Vap,
            kij_function_of_T,species_names_Vap);
      };

      Vec<double> muL_glob(ncomp_Liq), muV_glob(ncomp_Vap);
      Vec<double> muL_iso(ncomp_Liq),  muV_iso(ncomp_Vap);

      compute_mu(x_liq_glob, x_vap_glob, muL_glob, muV_glob);

      // composições do flash/isofug
      Vec<double> xL_iso = xliqEqui;
      Vec<double> yV_iso = yVapEqui;
      compute_mu(xL_iso, yV_iso, muL_iso, muV_iso);

      int iH2O = waterIdx, iCO2 = 1;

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
      col_str(out, "xL(" + species_names_Liq[nEquiComp + 0] + ")", W_NUM, /*left=*/false);
      col_str(out, "xL(" + species_names_Liq[nEquiComp + 1] + ")", W_NUM, /*left=*/false);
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
        col_num(out, xL[nEquiComp+0], W_NUM);
        col_num(out, xL[nEquiComp+1], W_NUM);
        col_num(out, yV[iH2O],        W_NUM);
        col_num(out, yV[iCO2],        W_NUM);
        col_num(out, muL[iH2O],       W_NUM);
        col_num(out, muV[iH2O],       W_NUM);
        col_num(out, muL[iCO2],       W_NUM);
        col_num(out, muV[iCO2],       W_NUM);
        col_num(out, Gval,            W_NUM);
        out << '\n';
      };

      print_row("Global", x_liq_glob, x_vap_glob, muL_glob, muV_glob, G_glob);
      // Use the potentials evaluated on the accepted density roots.
      print_row("Local", x_liq_loc, x_vap_loc, local.mu_liquid, local.mu_vapor, G_loc);
      print_row("Isofug", xL_iso,     yV_iso,     muL_iso,  muV_iso,  G_iso);
      compMolFrac_loc_isofug = comparar_fracoes_convergencia(x_liq_loc,x_vap_loc,xL_iso,yV_iso,tolCompLocIsofug);


      out << "==========================================================================\n\n";

      // ==================== MOLALIDADE FINAL DOS ÍONS (pós-local) ====================
      // Definição: m_i = n_i^L / (M_H2O * n_H2O^L)
      // Observação: neste "fixedIons", n_i^L é fixo; n_H2O^L (variável) saiu da otimização local.
      //            Portanto, m_i_final pode diferir de mfix. Aqui comparamos m_i_final vs alvo mfix*nu_i.

      // 2) n_H2O^L final: no seu caso, a água é a 1ª variável (waterIdx = 0)
      const auto nH2O_L_final = local.liquid_moles[0];

      // 3) Massa de solvente (água) no líquido
      auto mass_H2O_L_kg = M_H2O * nH2O_L_final;

      // 4) Relatório
      out << "Molalidade (final) dos íons no líquido (mol/kg de H2O):\n";
      out << "  m_set = " << std::setprecision(12) << mfix << "\n";
      out << std::setprecision(10);

      // 5) Para cada íon: m_final = n_ion^L / (MW_H2O * n_H2O^L)
      //    m_alvo = nu_i * mfix (para KCl, nu=1 para cada íon)
      for (int q = 0; q < nIonicSpecies; ++q) {
        auto nIon_L   = min_data.n_ion_fixed[q]; // para íon fixo
        auto m_final  = (mass_H2O_L_kg > 0.0) ? (nIon_L / mass_H2O_L_kg)
          : std::numeric_limits<double>::quiet_NaN();
        auto m_target = EsteqCoeff_ions[q] * mfix;  // normalmente = mfix (nu=1)

        auto ionName = species_names_Liq[nEquiComp + q];
        // >>> PUSH: guarda (nome, molalidade) para o sumário final
        IonMolalityByCase[k].push_back({ionName, m_final});
        out << "  " << ionName
            << ": m_final = " << m_final
            << " | alvo = " << m_target
            << " | Δ = " << (m_final - m_target) << "\n";
      }
      out << "\n";
      // ================================================================================         

    } catch (std::exception &e) {
      out << "[ERRO] NLOPT(Global + Local) falhou: " << e.what() << "\n";
    }
    
    // ---------- Método local convergiu? ----------
    out << "\n==================== CONVERGÊNCIA MÉTODO LOCAL ====================\n";
    out << "Método local " << compMolFrac_loc_isofug.second << " na comparação das frações molares com os resultados de isofugacidade.\n";
    out << "Valor máximo das diferenças entre as frações molares (local vs isofugacidade): "
        << std::scientific << compMolFrac_loc_isofug.first << "\n";
    out << "Tolerância = " << tolCompLocIsofug << "\n";
    out << "===================================================================\n";

    // ---------- Rodapé ----------
    std::time_t now = std::time(nullptr);
    char ts[64];
    std::strftime(ts, sizeof(ts), "%Y-%m-%d %H:%M:%S", std::localtime(&now));
    out << "\n==================== FIM DO RELATORIO ====================\n";
    out << "Termino: " << ts << "\n";
    out << "Elapsed Time: " << (now - start_time) << " s\n";
    out << "==========================================================\n\n";
      
  }
  
  // ==================== SUMÁRIO FINAL: x_CO2 (líquido) e molalidade dos íons ====================
  out << "================ LIQUID CO2 MOLAR FRACTION AND ION MOLALITIES ================\n";
  out << std::fixed << std::setprecision(12);
  out << "Case\t\tx_CO2(liq)\t\tIons (mol/kg de H2O)\n";

  for (int kk = 0; kk < nCases; ++kk) {
    out << (kk + 1) << "\t\t" << CO2molFrac[kk];

    // imprime pares "NomeIon=molalidade" na mesma linha
    if (!IonMolalityByCase[kk].empty()) {
      out << "\t\t";
      for (std::size_t p = 0; p < IonMolalityByCase[kk].size(); ++p) {
        const auto& pr = IonMolalityByCase[kk][p];
        out << pr.first << "=" << pr.second;
        if (p + 1 < IonMolalityByCase[kk].size()) out << "  ";
      }
    }
    out << "\n";
  }

  out.close();
  return 0;  
}
