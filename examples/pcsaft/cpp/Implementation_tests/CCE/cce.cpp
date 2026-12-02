#include "../../../../../PCSAFT/PCSAFT.hpp"
#include "../../../../../Utilities/cce/cce.hpp"
#include "../../../../../databases/pcsaft/reading.hpp"

int main()
{
  // Configure a small binary system that already exists in the implementation tests.
  const auto input_file_name = String("../Bubble P/Bubble_P_met_isob.dat");
  const auto pcsaft_database_path = String("../../../../../databases/pcsaft/params-pcsaft.yml");
  const auto components_label = String("Methanol Isobutane");
  auto species_names = split_string(components_label);
  const auto ncomp = species_names.size();

  // Load PC-SAFT parameters and one reference composition from the existing bubble-point dataset.
  param parameters;
  parameters.set_elements_size_assoc(ncomp);
  Vec<String> pcsaft_type(ncomp);
  Map<String, PcsaftEOSModel> types{{"PCSAFT", PCSAFT}, {"A_PCSAFT", A_PCSAFT}};
  read_pcsaft_database(ncomp, species_names, pcsaft_database_path, types, pcsaft_type, parameters);
  parameters.kij.assign(ncomp * ncomp, 0.);
  parameters.kij[1] = parameters.kij[2] = 0.05;

  // Read a single liquid composition and temperature from the legacy bubble-point regression file.
  std::ifstream input_file(input_file_name);
  if (!input_file.is_open())
  {
    std::cout << "Error opening input data: `" << input_file_name << "`" << '\n';
    return 1;
  }
  input_file.ignore(500, '\n');
  input_file.ignore(500, '\n');
  input_file.ignore(500, '\n');
  input_file.ignore(500, '\n');
  double x0 = 0.;
  double x1 = 0.;
  double y0 = 0.;
  double y1 = 0.;
  double T = 0.;
  double P_ref = 0.;
  input_file >> x0 >> x1 >> y0 >> y1 >> T >> P_ref;
  if (!input_file)
  {
    std::cout << "Error reading the first bubble-point datum from `" << input_file_name << "`" << '\n';
    return 1;
  }
  (void)y0;
  (void)y1;

  // Build a small pressure path that starts above the bubble point and crosses into the two-phase region.
  Vec<double> z{x0, x1};
  Vec<double> pressures{
    1.03 * P_ref,
    1.01 * P_ref,
    P_ref,
    0.99 * P_ref,
    0.97 * P_ref,
    0.95 * P_ref
  };

  // Configure the generic CCE driver with quiet terminal output and bubble-volume normalization.
  CCEOpts cce_opts;
  createCCEOpts(cce_opts, true, 25, tol_new_bissec, false,
    CCEReferenceVolumeMode::BubblePointLiquid, true);
  CCEResult cce_result;
  if (!computeCCE(cce_result, T, pressures, z, parameters, cce_opts))
  {
    std::cout << "CCE calculation failed" << '\n';
    return 1;
  }

  // Write a compact report so the example doubles as a smoke test for the new observable.
  std::ofstream output_file("cce.out");
  if (!output_file.is_open())
  {
    std::cout << "Error opening output file: `cce.out`" << '\n';
    return 1;
  }
  output_file << std::scientific << std::setprecision(16);
  output_file << "T(K)\tP(Pa)\tbetaMol\tbetaVol\tVrel\tVtotal(m3/mol)\trhoTotal(mol/m3)\n";
  for (const auto &point : cce_result.points)
  {
    output_file << cce_result.T << '\t' << point.P << '\t' << point.beta_molar << '\t'
      << point.beta_volumetric << '\t' << point.relative_volume << '\t'
      << point.total_molar_volume << '\t' << point.total_molar_density << '\n';
  }

  // Keep terminal output minimal and focused on the operator-facing summary.
  std::cout << "CASE: Generic CCE smoke test for Methanol/Isobutane" << '\n';
  std::cout << "Bubble pressure (Pa): " << cce_result.bubble_pressure << '\n';
  for (std::size_t i = 0; i < cce_result.points.size(); ++i)
    std::cout << "Point " << (i + 1) << "/" << cce_result.points.size() << '\n';

  return 0;
}
