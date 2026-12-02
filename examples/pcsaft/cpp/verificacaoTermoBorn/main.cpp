#include "../../../../PCSAFT/PCSAFT.hpp"
#include "../../../../databases/pcsaft/reading.hpp"

namespace
{
void sigma_function_of_T(int ncomp_changing_sigma, double T,
  const Vec<Pair<String,int>> &components, Vec<double> &sigma0,
  Vec<double> &sigma, Vec<double> &sigmaT, Vec<double> &sigmaTT)
{
  const double a1 = 0.9105631445e-3;
  const double a2 = -0.3084016918e-2;
  const double b1 = -0.2705386e-3;
  const double b2 = -0.2500475e-2;

  const auto exp_a2T = std::exp(a2*T);
  const auto exp_b2T = std::exp(b2*T);

  for (auto i = 0; i < ncomp_changing_sigma; ++i)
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

void kij_function_of_T(double T, const Vec<String> &components, Vec<double> &kij,
  Vec<double> &kijT, Vec<double> &kijTT, int n)
{
  const double Tstar = 298.15;
  std::fill(kij.begin(), kij.end(), 0.0);
  std::fill(kijT.begin(), kijT.end(), 0.0);
  std::fill(kijTT.begin(), kijTT.end(), 0.0);

  for (auto i = 0; i < n - 1; ++i)
  {
    for (auto j = i + 1; j < n; ++j)
    {
      auto a = 0.0;
      auto b = 0.0;

      if (((components[i] == "H2O") && (components[j] == "CO2")) ||
          ((components[i] == "CO2") && (components[j] == "H2O")))
      {
        a = 0.0122;
        b = 0.0003016;
      }
      else if (((components[i] == "Na+") && (components[j] == "HCO3-")) ||
               ((components[i] == "HCO3-") && (components[j] == "Na+")))
      {
        a = -0.514;
      }

      kij[j + i*n] = kij[i + j*n] = a + b * (T - Tstar);
      kijT[j + i*n] = kijT[i + j*n] = b;
      kijTT[j + i*n] = kijTT[i + j*n] = 0.0;
    }
  }
}

struct ComparisonStats
{
  std::size_t count = 0;
  double max_abs_error = 0.0;
  double max_rel_error = 0.0;
  String max_abs_name;
  String max_rel_name;
};

auto safe_rel_error(double analytic, double numeric) -> double
{
  const auto scale = std::max({1.0, std::abs(analytic), std::abs(numeric)});
  return std::abs(analytic - numeric)/scale;
}

auto first_central(double forward, double backward, double h) -> double
{
  return (forward - backward)/(2.0*h);
}

auto second_central_5pt(double value_mm, double value_m, double value_0,
  double value_p, double value_pp, double h) -> double
{
  return (-value_pp + 16.0*value_p - 30.0*value_0 + 16.0*value_m - value_mm)/
    (12.0*h*h);
}

auto third_central_5pt(double value_mm, double value_m, double value_p,
  double value_pp, double h) -> double
{
  return (value_pp - 2.0*value_p + 2.0*value_m - value_mm)/
    (2.0*h*h*h);
}

constexpr int sensitivity_label_width = 22;
constexpr int sensitivity_number_width = 24;

void write_sensitivity_value(std::ostream& out, double value)
{
  out << std::right << std::scientific << std::setprecision(12)
      << std::setw(sensitivity_number_width) << value;
}

void record_comparison(std::ostream& out, ComparisonStats& stats, const String& name,
  double analytic, double numeric)
{
  const auto abs_error = std::abs(analytic - numeric);
  const auto rel_error = safe_rel_error(analytic, numeric);

  out << std::left << std::setw(32) << name
      << std::right << std::scientific << std::setprecision(12)
      << std::setw(20) << analytic
      << std::setw(20) << numeric
      << std::setw(20) << abs_error
      << std::setw(20) << rel_error << '\n';

  ++stats.count;
  if (abs_error > stats.max_abs_error)
  {
    stats.max_abs_error = abs_error;
    stats.max_abs_name = name;
  }
  if (rel_error > stats.max_rel_error)
  {
    stats.max_rel_error = rel_error;
    stats.max_rel_name = name;
  }
}

auto ionic_model_name(IonicModel model) -> const char*
{
  return (model == IonicModel::DebyeHuckelBorn) ? "DebyeHuckelBorn" : "DebyeHuckelOnly";
}
}

int main()
{
  const auto database_path = "../../../../databases/pcsaft/pabsch_et_al.yml";
  const double T = 298.0;
  const double P = 101325.0;
  const Vec<String> components{"H2O", "CO2", "Na+", "HCO3-"};
  const Vec<double> x0{0.25, 0.25, 0.25, 0.25};
  const auto ncomp = static_cast<int>(components.size());

  param parameters;
  parameters.set_elements_size_ion(ncomp);
  parameters.ionic_model = IonicModel::DebyeHuckelBorn;

  Vec<String> pcsaft_type(ncomp);
  Map<String,PcsaftEOSModel> types{{"PCSAFT", PCSAFT}, {"A_PCSAFT", A_PCSAFT}, {"E_PCSAFT", E_PCSAFT}};
  read_pcsaft_database(ncomp, components, database_path, types, pcsaft_type, parameters);

  Vec<String> changing_sigma{"H2O"};
  Vec<Pair<String,int>> sigma_components(changing_sigma.size());
  getSigmaComponentsPair(ncomp, static_cast<int>(changing_sigma.size()),
    const_cast<Vec<String>&>(components), changing_sigma, sigma_components);

  auto solve_liquid_density = [&](IonicModel ionic_model) -> double
  {
    auto parameters_local = parameters;
    parameters_local.ionic_model = ionic_model;

    auto composition = x0;
    result_T_P roots;
    pcsaft_T_P(roots, T, P, composition, parameters_local, sigma_function_of_T,
      sigma_components, kij_function_of_T, components);

    if (roots.rho.empty())
    {
      return 0.0;
    }

    return *std::max_element(roots.rho.begin(), roots.rho.end());
  };

  auto evaluate = [&](IonicModel ionic_model, double temp, double dens,
    const Vec<double>& x) -> pcsaftProp
  {
    auto parameters_local = parameters;
    parameters_local.ionic_model = ionic_model;

    auto x_local = x;
    pcsaftProp results;
    pcsaft_T_rho(results, temp, dens, x_local, parameters_local, sigma_function_of_T,
      sigma_components, kij_function_of_T, components);
    return results;
  };

  const auto rho = solve_liquid_density(IonicModel::DebyeHuckelBorn);

  if (rho <= 0.0)
  {
    std::cerr << "Nenhuma raiz de densidade encontrada para o estado base.\n";
    return 1;
  }

  const auto h_rho = std::max(1.0e-3, rho*1.0e-6);
  const auto h_rho_third = rho*1.0e-5;
  const auto h_T = 1.0e-3;
  const auto h_T_curvature = 1.0e-1;
  const auto h_x = 1.0e-6;

  const auto base = evaluate(IonicModel::DebyeHuckelBorn, T, rho, x0);
  const auto rho_p = evaluate(IonicModel::DebyeHuckelBorn, T, rho + h_rho, x0);
  const auto rho_m = evaluate(IonicModel::DebyeHuckelBorn, T, rho - h_rho, x0);
  const auto rho_pp = evaluate(IonicModel::DebyeHuckelBorn, T, rho + 2.0*h_rho, x0);
  const auto rho_mm = evaluate(IonicModel::DebyeHuckelBorn, T, rho - 2.0*h_rho, x0);
  const auto rho_p3 = evaluate(IonicModel::DebyeHuckelBorn, T, rho + h_rho_third, x0);
  const auto rho_m3 = evaluate(IonicModel::DebyeHuckelBorn, T, rho - h_rho_third, x0);
  const auto rho_pp3 = evaluate(IonicModel::DebyeHuckelBorn, T, rho + 2.0*h_rho_third, x0);
  const auto rho_mm3 = evaluate(IonicModel::DebyeHuckelBorn, T, rho - 2.0*h_rho_third, x0);
  const auto T_p = evaluate(IonicModel::DebyeHuckelBorn, T + h_T, rho, x0);
  const auto T_m = evaluate(IonicModel::DebyeHuckelBorn, T - h_T, rho, x0);
  const auto T_p2 = evaluate(IonicModel::DebyeHuckelBorn, T + h_T_curvature, rho, x0);
  const auto T_m2 = evaluate(IonicModel::DebyeHuckelBorn, T - h_T_curvature, rho, x0);
  const auto T_pp2 = evaluate(IonicModel::DebyeHuckelBorn, T + 2.0*h_T_curvature, rho, x0);
  const auto T_mm2 = evaluate(IonicModel::DebyeHuckelBorn, T - 2.0*h_T_curvature, rho, x0);

  std::ofstream out("verificacao_termo_born.log");
  out << std::scientific << std::setprecision(12);
  out << "Estado base\n";
  out << "T [K] = " << T << '\n';
  out << "P [Pa] = " << P << '\n';
  out << "rho_liq [mol/m3] = " << rho << '\n';
  out << "x = [";
  for (std::size_t i = 0; i < x0.size(); ++i)
  {
    if (i > 0) out << ", ";
    out << x0[i];
  }
  out << "]\n\n";
  out << std::left << std::setw(32) << "Quantidade"
      << std::right << std::setw(20) << "Analitica"
      << std::setw(20) << "Numerica"
      << std::setw(20) << "Erro abs"
      << std::setw(20) << "Erro rel" << '\n';

  ComparisonStats stats;

  const auto num_PD = first_central(rho_p.P, rho_m.P, h_rho);
  const auto num_PDD = second_central_5pt(rho_mm.P, rho_m.P, base.P, rho_p.P,
    rho_pp.P, h_rho);
  const auto num_PDDD = third_central_5pt(rho_mm3.P, rho_m3.P, rho_p3.P,
    rho_pp3.P, h_rho_third);
  const auto num_PT = first_central(T_p.P, T_m.P, h_T);
  const auto num_PTT = second_central_5pt(T_mm2.P, T_m2.P, base.P, T_p2.P,
    T_pp2.P, h_T_curvature);

  const auto num_ZD = first_central(rho_p.Z, rho_m.Z, h_rho);
  const auto num_ZDD = second_central_5pt(rho_mm.Z, rho_m.Z, base.Z, rho_p.Z,
    rho_pp.Z, h_rho);
  const auto num_ZDDD = third_central_5pt(rho_mm3.Z, rho_m3.Z, rho_p3.Z,
    rho_pp3.Z, h_rho_third);
  const auto num_ZT = first_central(T_p.Z, T_m.Z, h_T);
  const auto num_ZTT = second_central_5pt(T_mm2.Z, T_m2.Z, base.Z, T_p2.Z,
    T_pp2.Z, h_T_curvature);

  const auto num_AresD = first_central(rho_p.Ares, rho_m.Ares, h_rho);
  const auto num_AresT = first_central(T_p.Ares, T_m.Ares, h_T);
  const auto num_AresTT = second_central_5pt(T_mm2.Ares, T_m2.Ares, base.Ares,
    T_p2.Ares, T_pp2.Ares, h_T_curvature);
  const auto num_GresD = first_central(rho_p.Gres, rho_m.Gres, h_rho);

  record_comparison(out, stats, "PD", base.PD, num_PD);
  record_comparison(out, stats, "PDD", base.PDD, num_PDD);
  record_comparison(out, stats, "PDDD", base.PDDD, num_PDDD);
  record_comparison(out, stats, "PT", base.PT, num_PT);
  record_comparison(out, stats, "PTT", base.PTT, num_PTT);
  record_comparison(out, stats, "AresD", base.AresD, num_AresD);
  record_comparison(out, stats, "AresT", base.AresT, num_AresT);
  record_comparison(out, stats, "AresTT", base.AresTT, num_AresTT);
  record_comparison(out, stats, "GresD", base.GresD, num_GresD);
  record_comparison(out, stats, "ZD", base.ZD, num_ZD);
  record_comparison(out, stats, "ZDD", base.ZDD, num_ZDD);
  record_comparison(out, stats, "ZDDD", base.ZDDD, num_ZDDD);
  record_comparison(out, stats, "ZT", base.ZT, num_ZT);
  record_comparison(out, stats, "ZTT", base.ZTT, num_ZTT);

  for (int j = 0; j < ncomp; ++j)
  {
    auto x_plus = x0;
    auto x_minus = x0;
    x_plus[j] += h_x;
    x_minus[j] -= h_x;

    const auto xp = evaluate(IonicModel::DebyeHuckelBorn, T, rho, x_plus);
    const auto xm = evaluate(IonicModel::DebyeHuckelBorn, T, rho, x_minus);
    const auto dPdx = (xp.P - xm.P)/(2.0*h_x);
    const auto dZdx = (xp.Z - xm.Z)/(2.0*h_x);

    record_comparison(out, stats, "Px[" + std::to_string(j) + "]",
      base.Pxj[j], dPdx);
    record_comparison(out, stats, "Zx[" + std::to_string(j) + "]",
      base.Zxj[j], dZdx);

    for (int i = 0; i < ncomp; ++i)
    {
      const auto idx = j + ncomp*i;
      const auto dlnphidx = (xp.ln_fugacity_coefficients[i] -
        xm.ln_fugacity_coefficients[i])/(2.0*h_x);
      const auto dlnfugdx = (xp.ln_fugacity[i] - xm.ln_fugacity[i])/(2.0*h_x);

      record_comparison(out, stats,
        "dlnphi_dx[" + std::to_string(i) + "," + std::to_string(j) + "]",
        base.D_ln_fugacity_coefficients_Dxj[idx], dlnphidx);
      record_comparison(out, stats,
        "dlnfug_dx[" + std::to_string(i) + "," + std::to_string(j) + "]",
        base.D_ln_fugacity_Dxj[idx], dlnfugdx);
    }
  }

  for (int i = 0; i < ncomp; ++i)
  {
    const auto dlnphi_drho = (rho_p.ln_fugacity_coefficients[i] -
      rho_m.ln_fugacity_coefficients[i])/(2.0*h_rho);
    const auto dlnphi_dT = (T_p.ln_fugacity_coefficients[i] -
      T_m.ln_fugacity_coefficients[i])/(2.0*h_T);
    const auto dlnphi_dP = (rho_p.ln_fugacity_coefficients[i] -
      rho_m.ln_fugacity_coefficients[i])/(rho_p.P - rho_m.P);

    record_comparison(out, stats, "dlnphi_drho[" + std::to_string(i) + "]",
      base.D_ln_fugacity_coefficients_Drho[i], dlnphi_drho);
    record_comparison(out, stats, "dlnphi_dT[" + std::to_string(i) + "]",
      base.D_ln_fugacity_coefficients_DT[i], dlnphi_dT);
    record_comparison(out, stats, "dlnphi_dP[" + std::to_string(i) + "]",
      base.D_ln_fugacity_coefficients_DP[i], dlnphi_dP);
  }

  out << "\nResumo\n";
  out << "Comparacoes realizadas = " << stats.count << '\n';
  out << "Maior erro absoluto = " << stats.max_abs_error << " em "
      << stats.max_abs_name << '\n';
  out << "Maior erro relativo = " << stats.max_rel_error << " em "
      << stats.max_rel_name << '\n';

  out << "\nAnalise de sensibilidade numerica em densidade\n";
  out << std::left << std::setw(sensitivity_label_width) << "Modelo"
      << std::setw(sensitivity_label_width) << "h_rho/rho"
      << std::setw(sensitivity_number_width) << "PDDD_num"
      << std::setw(sensitivity_number_width) << "PDDD_rel"
      << std::setw(sensitivity_number_width) << "ZDDD_num"
      << std::setw(sensitivity_number_width) << "ZDDD_rel"
      << std::setw(sensitivity_number_width) << "Px0_num"
      << std::setw(sensitivity_number_width) << "Px0_rel"
      << std::setw(sensitivity_number_width) << "dlnphi00_num"
      << std::setw(sensitivity_number_width) << "dlnphi00_rel" << '\n';

  const Vec<double> rho_step_factors{1.0e-7, 3.0e-7, 1.0e-6, 3.0e-6, 1.0e-5};
  const Vec<double> x_step_values{1.0e-7, 3.0e-7, 1.0e-6, 3.0e-6, 1.0e-5};
  const Vec<double> T_step_values{1.0e-3, 3.0e-3, 1.0e-2, 3.0e-2, 1.0e-1};
  const Vec<IonicModel> ionic_models{
    IonicModel::DebyeHuckelOnly,
    IonicModel::DebyeHuckelBorn
  };

  for (const auto ionic_model : ionic_models)
  {
    const auto rho_model = solve_liquid_density(ionic_model);
    const auto base_model = evaluate(ionic_model, T, rho_model, x0);

    out << "# Modelo " << ionic_model_name(ionic_model)
        << " em rho_liq = " << rho_model << " mol/m3\n";

    for (std::size_t k = 0; k < rho_step_factors.size(); ++k)
    {
      const auto local_h_rho = std::max(1.0e-3, rho_model*rho_step_factors[k]);
      const auto rho_model_p = evaluate(ionic_model, T, rho_model + local_h_rho, x0);
      const auto rho_model_m = evaluate(ionic_model, T, rho_model - local_h_rho, x0);
      const auto rho_model_pp = evaluate(ionic_model, T, rho_model + 2.0*local_h_rho, x0);
      const auto rho_model_mm = evaluate(ionic_model, T, rho_model - 2.0*local_h_rho, x0);

      auto x_plus = x0;
      auto x_minus = x0;
      x_plus[0] += x_step_values[k];
      x_minus[0] -= x_step_values[k];
      const auto xp = evaluate(ionic_model, T, rho_model, x_plus);
      const auto xm = evaluate(ionic_model, T, rho_model, x_minus);

      const auto num_PDDD_model = third_central_5pt(rho_model_mm.P, rho_model_m.P,
        rho_model_p.P, rho_model_pp.P, local_h_rho);
      const auto num_ZDDD_model = third_central_5pt(rho_model_mm.Z, rho_model_m.Z,
        rho_model_p.Z, rho_model_pp.Z, local_h_rho);
      const auto num_Px0_model = first_central(xp.P, xm.P, x_step_values[k]);
      const auto num_dlnphi00_model =
        first_central(xp.ln_fugacity_coefficients[0],
          xm.ln_fugacity_coefficients[0], x_step_values[k]);

      out << std::left << std::setw(sensitivity_label_width)
          << ionic_model_name(ionic_model)
          << std::setw(sensitivity_label_width) << rho_step_factors[k];
      write_sensitivity_value(out, num_PDDD_model);
      write_sensitivity_value(out, safe_rel_error(base_model.PDDD, num_PDDD_model));
      write_sensitivity_value(out, num_ZDDD_model);
      write_sensitivity_value(out, safe_rel_error(base_model.ZDDD, num_ZDDD_model));
      write_sensitivity_value(out, num_Px0_model);
      write_sensitivity_value(out, safe_rel_error(base_model.Pxj[0], num_Px0_model));
      write_sensitivity_value(out, num_dlnphi00_model);
      write_sensitivity_value(out, safe_rel_error(base_model.D_ln_fugacity_coefficients_Dxj[0],
        num_dlnphi00_model));
      out << '\n';
    }
  }

  out << "\nAnalise de sensibilidade numerica em temperatura\n";
  out << std::left << std::setw(sensitivity_label_width) << "Modelo"
      << std::setw(sensitivity_label_width) << "h_T [K]"
      << std::setw(sensitivity_number_width) << "PTT_num"
      << std::setw(sensitivity_number_width) << "PTT_rel"
      << std::setw(sensitivity_number_width) << "ZTT_num"
      << std::setw(sensitivity_number_width) << "ZTT_rel" << '\n';

  for (const auto ionic_model : ionic_models)
  {
    const auto rho_model = solve_liquid_density(ionic_model);
    const auto base_model = evaluate(ionic_model, T, rho_model, x0);

    out << "# Modelo " << ionic_model_name(ionic_model)
        << " em T = " << T << " K\n";

    for (const auto local_h_T : T_step_values)
    {
      const auto T_model_p = evaluate(ionic_model, T + local_h_T, rho_model, x0);
      const auto T_model_m = evaluate(ionic_model, T - local_h_T, rho_model, x0);
      const auto T_model_pp = evaluate(ionic_model, T + 2.0*local_h_T, rho_model, x0);
      const auto T_model_mm = evaluate(ionic_model, T - 2.0*local_h_T, rho_model, x0);

      const auto num_PTT_model = second_central_5pt(T_model_mm.P, T_model_m.P,
        base_model.P, T_model_p.P, T_model_pp.P, local_h_T);
      const auto num_ZTT_model = second_central_5pt(T_model_mm.Z, T_model_m.Z,
        base_model.Z, T_model_p.Z, T_model_pp.Z, local_h_T);

      out << std::left << std::setw(sensitivity_label_width)
          << ionic_model_name(ionic_model)
          << std::setw(sensitivity_label_width) << local_h_T;
      write_sensitivity_value(out, num_PTT_model);
      write_sensitivity_value(out, safe_rel_error(base_model.PTT, num_PTT_model));
      write_sensitivity_value(out, num_ZTT_model);
      write_sensitivity_value(out, safe_rel_error(base_model.ZTT, num_ZTT_model));
      out << '\n';
    }
  }

  out.close();

  std::cout << "Verificacao concluida.\n";
  std::cout << "rho_liq = " << std::scientific << rho << " mol/m3\n";
  std::cout << "Comparacoes = " << stats.count << '\n';
  std::cout << "Maior erro absoluto: " << stats.max_abs_error << " em "
            << stats.max_abs_name << '\n';
  std::cout << "Maior erro relativo: " << stats.max_rel_error << " em "
            << stats.max_rel_name << '\n';

  return 0;
}
