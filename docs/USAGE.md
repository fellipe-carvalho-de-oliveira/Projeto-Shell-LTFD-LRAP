# User guide

This guide covers building the PC-SAFT and electrolyte PC-SAFT libraries, reproducing example calculations, and checking their results. Run the commands from the repository root with a complete checkout, including `third_party/` and `databases/`.

## Requirements and portability

| Requirement | Version or source |
| --- | --- |
| C compiler | C99 support |
| C++ compiler | C++20 support |
| Fortran compiler | GNU Fortran recommended for the legacy routines |
| CMake | 3.26–3.31 recommended (3.22 is the project minimum, but `ctest --no-tests=error` needs 3.26; CMake 4.x rejects the bundled NLopt `cmake_minimum_required(VERSION 3.2)` unless configured with `-DCMAKE_POLICY_VERSION_MINIMUM=3.5`) |
| Python | 3.9 or newer (standard library only, for tests and example launcher) |
| Build tool | A generator supported by CMake, such as Make or Ninja |
| NLopt | 2.7.1 bundled in `third_party/nlopt/` |
| Threads and math library | Provided by the platform toolchain (`Threads::Threads` and `m` where applicable) |

The tested compiler family is GNU (GCC, G++ and GFortran 13.3.0 in the recorded Linux validation). The project builds DIRECT from `Utilities/direct/`, quadrature from `Utilities/ortho_poly_routines/`, and ODRPACK from `Utilities/odrpack/`. These numerical libraries, the parameter readers and the example data are included. No external YAML or JSON package is required. See [third-party notices](../THIRD_PARTY_NOTICES.md) for licenses.

- **Linux:** On Ubuntu, install `gcc`, `g++`, `gfortran`, `cmake`, `make` and `python3` through the package manager.
- **macOS:** Use a C99/C++20 toolchain and GNU Fortran, for example through Homebrew, together with CMake and Python. Select compatible C, C++ and Fortran compilers for the same architecture.
- **Windows:** WSL with the Linux toolchain is the recommended route. A native GNU toolchain with C, C++ and Fortran, CMake and Python may also be used. Native Windows and macOS builds have not been established by the Linux validation evidence.

Paths containing spaces are supported. Keep the versioned file line endings (the repository's Git attributes enforce this), since input and source hashes are checked. See the [README portability section](../README.md#portability).

## Configure and build

1. Configure an out-of-source Release build with examples and tests enabled.

   ```sh
   cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
   ```

2. Compile the libraries and all registered examples.

   ```sh
   cmake --build build --parallel 4
   ```

3. List the compiled example targets.

   ```sh
   python3 tools/run_example.py --build build --list
   ```

   The launcher reads the CMake-generated runtime inventory. For native Windows, use the Python 3 executable available in your shell in place of `python3` if necessary. Multi-configuration generators require configuration selection (`--config Release` for the build and launcher, `-C Release` for CTest).

Relevant CMake options:

| Option | Purpose |
| --- | --- |
| `CMAKE_BUILD_TYPE=Release` | Optimized build for a single-configuration generator |
| `BUILD_TESTING=ON` | Default; enables example executables, CTest and the runtime inventory. `OFF` builds the libraries without these targets. |
| `PCSAFT_USE_SYSTEM_NLOPT=OFF` | Default; builds the bundled shared NLopt with C++ algorithms enabled and other language bindings disabled. `ON` requires installed `nlopt.hpp` and the NLopt library and is intended for controlled comparisons. |
| `CMAKE_C_COMPILER`, `CMAKE_CXX_COMPILER`, `CMAKE_Fortran_COMPILER` | Specify the compilers at initial configuration if automatic discovery selects unsuitable ones. |

## Run tests

```sh
python3 tests/check_ci_partitions.py build
ctest --test-dir build -L '^engineering$' --no-tests=error --output-on-failure
ctest --test-dir build -L '^regression$' --no-tests=error --output-on-failure
ctest --test-dir build -L '^investigation$' --no-tests=error --output-on-failure
```

Every test belongs to one of the three categories below. The additional `smoke` label identifies the engineering smoke checks.

- `engineering` checks numerical-library smoke tests, initialization and bundled example inputs.
- `regression` compares consolidated reactive and derivative outputs with saved local reference values.
- `investigation` checks scientific and structural cases, including Pabsch, Gibbs, Born and other diagnostics. Failures are reported normally. A passing structural test establishes the checked properties only.

Run the whole suite with `ctest --test-dir build --output-on-failure`. The [recorded full-suite run](evidence/phase10/ctest-full-head.txt) passed 52 tests in about 51 minutes of wall time, with the engineering tests taking less than one second combined. The current CMake registry contains 54 tests (6 engineering, 5 regression and 43 investigation). Actual times depend on hardware and parallelism. CTest sets per-case timeouts and working directories. Use the [README validation history](../README.md#test-categories-and-validation) to understand the available scientific evidence.

## Tutorials

The example launcher prints a `Working directory:` under `build/example-runs/`, copies the inputs into a fresh directory with the required relative layout, runs the executable there, and preserves its outputs. The legacy reactive, Pabsch, Gibbs, CCE, logK and direct diagnostic CTest cases instead use isolated temporary runtime trees and check the outputs before removing them; the `quadrature_smoke`, `direct_smoke`, `odrpack_smoke` and `gibbs_polish_jacobian` tests run their executables directly. Use `--output-on-failure` or `-V` to inspect CTest diagnostics.

Output formats vary across the examples. The newer water–toluene–acetic acid driver writes `main_YYYY-MM-DD_HH-MM-SS.out` (Case Description, Variable Guide, Results, Summary, including elapsed time) and a corresponding `.log` (Case Description, Variable Guide, Execution Trace). The older examples below retain their original output names, report headings and terminal tables.

### 1. Pure-component PC-SAFT evaluation inside a CO₂ reservoir calculation

The examples do not provide a standalone pure-fluid executable. The open-reservoir driver contains a pure CO₂ vapor PC-SAFT evaluation at the specified temperature and pressure, using a one-component parameter vector and mole fraction equal to one. Run its first condition on a POSIX shell as follows.

```sh
CASE_START=0 CASE_COUNT=1 python3 tools/run_example.py --build build water_co2_NaHCO3_reservoir
```

Source: [`mainCo2reservoir.cpp`](../examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2_NaHCO3/mainCo2reservoir.cpp). The source defines the bicarbonate conditions and extracts CO₂ parameters from `databases/pcsaft/pabsch_et_al.yml`. The surrounding reactive calculation also reads `WaterCo2Equilibrium.json` in the same case directory. The pure-component helper `compute_pure_co2_vapor_lnphi` evaluates the vapor log fugacity coefficient; this fixes the reservoir fugacity at the imposed pressure. Pure water is evaluated in the liquid reference-state calculation.

Open `otimizacao_*.txt` in the printed working directory. Check the configuration `CO2 reservoir mode = pure_vapor_fixed_fugacity`, the final solver status (`Convergencia: Sim`), equation norm, liquid pH and the `reservoir_eq(CO2)` residual in `top_residuals_post_step`. A residual close to zero indicates equilibrium with the pure CO₂ reservoir. The separate `ln(fug_Liq/fug_Vap)` diagnostics compare against the reported vapor-phase composition, which in this case has negligible mole amounts. For the first condition (308.3 K, 10 bar), the observed equation norm was about `1.58e-10`, reservoir residual `1.41e-12`, and pH `3.503`. The report gives the resulting reactive state; the pure-fluid coefficient is used internally. Because CO₂ can enter and leave the system, global carbon and oxygen totals are open, while hydrogen and liquid charge balance are checked. This is a structural investigation.

### 2. Reactive water–CO₂ equilibrium

```sh
python3 tools/run_example.py --build build water_co2
ctest --test-dir build -R '^water_co2$' --output-on-failure
```

Source: [`main.cpp`](../examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2/main.cpp). Inputs are 37 temperature, pressure and comparison pH conditions defined in C++, the shared `databases/pcsaft/pabsch_et_al.yml` EOS table, and [`WaterCo2Equilibrium.json`](../examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2/WaterCo2Equilibrium.json) defining the carbonate reactions and species. The default ionic model is `DebyeHuckelBorn`.

The report `otimizacao_*.txt` contains the optimization heading, each case's conditions, initial state and `Resultados Finais do Solver Reativo` (final reactive solver results). Examine `Convergencia`, `Norma das equacoes`, liquid/vapor species amounts and mole fractions, the elemental and electroneutrality checks, and the final pH. The final `COMPARAÇÃO FINAL DE TODOS OS pH's` table compares calculated pH with experimental and published ePC-SAFT values. Compare pH across the 37 conditions and inspect the reaction and phase fugacity residuals for each converged state. Intermediate optimizer traces may be written to `nlopt_log*` files. The CTest checks the report against saved local regression metrics. In the local tutorial run, all 37 points converged and the largest absolute pH difference from the saved reference was approximately `5.37e-8`.

### 3. Pabsch nonreactive electrolyte flash (KNO₃)

```sh
python3 tools/run_example.py --build build pabsch_water_co2_k_no3
ctest --test-dir build -R '^pabsch_water_co2_k_no3$' --output-on-failure
```

Source: [`main.cpp`](../examples/pcsaft/cpp/electrolytes_pabsch_et_al/water_co2_k+_no3-/main.cpp). The shared database is `databases/pcsaft/pabsch_et_al.yml`. Three conditions are specified in the source at 313.15 K and 101315 Pa with salt molalities of 1, 2 and 3 mol/kg. Liquid species are `Water2B`, `CO2_induced`, `NO3-` and `K+`; the vapor contains water and CO₂ only.

`output.dat` has three whitespace-separated rows, each containing six mole fractions in order: liquid water, CO₂, nitrate and potassium, followed by vapor water and CO₂. The terminal gives iteration diagnostics and a final table of pressure in bar, temperature in K and dissolved CO₂ mole fraction (`xCO2`). Compare this fraction with the second column of the output file. For the supplied increasing molalities, the observed values were approximately `0.000322462`, `0.000316459` and `0.000311013`. The liquid and vapor fractions should each sum to one, and the two ion fractions should be equal. The physical stopping policy checks isofugacity, closure and stable pressure roots. See [Pabsch convergence policy](pabsch-convergence-policy.md) for thresholds and limitations. The CTest also compares the six-component rows to the saved reference.

### 4. Integrated Pabsch–Gibbs equilibrium (KNO₃)

```sh
ctest --test-dir build -V -R '^gibbs_k_no3_integrated$' --output-on-failure
```

The producer is the flash example above; the consumer is [`6-KNO3_CO2_H2O_minimization/main.cpp`](../examples/pcsaft/cpp/minimizationGibbsEnergyTest_Phase_Equilibrium/6-KNO3_CO2_H2O_minimization/main.cpp). The checker stages `pabsch_et_al.yml` and runs the producer, validates the fresh `output.dat`, then copies the exact bytes to the consumer as `molFracEquilibrium.dat`. The standard Gibbs terms in this consumer are zero. The consumer calculates the same three conditions and writes `otimizacao_*.txt` in the temporary runtime tree. The checker prints its per-case comparison, including global and local Gibbs objectives, vapor fraction (`beta`) and maximum log-fugacity difference, plus the generated and historical feed hashes. The scratch report is removed when the checker exits.

The report's `GIBBS_POLISH` records NLopt status, polishing status, iteration count, residuals (`r_before`, `r_after`), Gibbs energies and phase fractions before and after polishing. An accepted local solution requires a maximum absolute liquid–vapor log-fugacity difference of at most `1e-6` with fixed liquid ion amounts and stable pressure roots. The original local-versus-flash composition difference is also printed as a diagnostic. In the local tutorial run, all three conditions passed, with a largest reported log-fugacity difference of about `1.45e-8`. For context on the integration and historical reference, see [the pairing audit](pabsch-gibbs-integration.md).

## Set up a new calculation

These examples are C++ drivers linked to the thermodynamic libraries. Conditions are compiled into the drivers. Start from the closest example and use the API and its parameter setup as a template.

1. Choose the appropriate model and the species in each phase. Use the exact database names, consistent phase indices, normalized initial mole fractions and consistent feed amounts. For electrolytes, specify the ionic charges, salt stoichiometry and molality (mol/kg water).
2. Load the parameter table from `databases/pcsaft/`. `params-pcsaft.yml` contains conventional pure-component parameters, `pabsch_et_al.yml` the electrolyte flash set, `ascani2022.yaml` the Ascani parameter set, and the optional local `standardProps.yaml` the standard-state coefficients (Extended UNIQUAC data of Leal et al.). Preserve the source and units of any new parameter values.
3. Follow the existing table layout carefully. The `.yml` and `.yaml` tables use a custom line-oriented reader in [`reading.cpp`](../databases/pcsaft/reading.cpp). Each entry starts with `Name` and `PCSAFT_Type`, followed by ordered values. `PCSAFT` uses segment number `m`, segment diameter `sigma` (Å) and dispersion energy `epsilon` (K). `A_PCSAFT` adds `kappa`, `eassoc` (K) and donor/acceptor site counts. `E_PCSAFT` additionally includes charge and dielectric parameters. Preserve the two initial header lines, field names, order and formatting. `standardProps.yaml` has a different layout: each entry starts with `- species: <name>(<phase>)` (phase `l`, `aq`, `g` or `s`) followed by `a`, `b`, `c`, `G_r(J/mol)`, `H_r(J/mol)` and `Cp_r(J/mol/K)`. Binary interaction parameters and temperature-dependent corrections are supplied by the driver callbacks where required.
4. Set temperatures in K and pressures in Pa in the driver. For reactive cases, also supply the reaction JSON with species, phase, charge, stoichiometric coefficients and elemental counts, and the corresponding equilibrium-constant relationships as in the reactive example. Verify element and charge conservation.
5. For a custom C++ driver, use the matching existing CMake target definition as a template and link to `pcsaft` for EOS calculations or `equilibrium` for phase/reaction calculations. Reconfigure and rebuild with CMake. Run in a separate case directory with the database layout expected by the driver. The original example launcher validates the inventory of 37 versioned examples, so custom drivers should use their own runtime directory and input setup.
6. Inspect solver status, physical bounds, phase normalization, conservation and residuals. Save reproducible inputs and results when reporting a new calculation.

## Troubleshooting

| Message or symptom | Action |
| --- | --- |
| `Error opening Pcsaft database file:` or `Error opening standard properties file:` | Preserve the expected relative layout or use the launcher. For standard properties, see [external standard-state data](#external-standard-state-data). |
| `Component '…' not found in standard properties database.` | Check the exact component identifier and parameter source. |
| `No binary interaction parameters could be calculated between the components:` | Check whether the driver's interaction callback covers the selected species pair and temperature. |
| `build the selected executable first` | Configure with `BUILD_TESTING=ON` and complete the build before launching. |
| `select --config from the generated build configurations` | Select the built configuration with `--config Release` if using a multi-config generator. |
| `[ERRO] Falha ao abrir molFracEquilibrium.dat` | The Gibbs consumer lacks its flash feed. Use the integrated CTest to generate it. |
| `[ERRO] Polimento de Gibbs sem estado local aceito.` | Inspect the `GIBBS_POLISH` status and residuals, input conditions and EOS parameter consistency. |

For unresolved problems, open a [GitHub issue](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/issues) with the exact command, build configuration, relevant outputs and a minimal reproducible case. See [contributing guidelines](../CONTRIBUTING.md).

## External standard-state data

The repository does not distribute `databases/pcsaft/standardProps.yaml`.
Obtain Table 3 of Leal et al. (2024), *Using Reaktoro for mineral and gas
solubility calculations with the Extended UNIQUAC model*
([ChemRxiv DOI](https://doi.org/10.26434/chemrxiv-2024-b2hhb), CC BY-NC-ND 4.0).
Prepare a local file under the source's applicable terms using
[`standardProps.example.yaml`](../databases/pcsaft/standardProps.example.yaml).
Convert reference Gibbs energies and enthalpies from kJ/mol to J/mol, retain
the heat-capacity coefficients and reference heat capacity in the schema's
units, and omit pressure-correction coefficients α and β. Match the project's
species names and phases (for example `Water2B(l)`, `Water2B(g)`,
`CO2_induced(l)`, `CO2_induced(g)`), preserving the entry order expected by
the examples. See [third-party notices](../THIRD_PARTY_NOTICES.md) for naming conventions.

Place the file at `databases/pcsaft/standardProps.yaml` or set
`LTFD_STANDARD_PROPS` to its absolute path before launching examples or CTest.
The schema contains fictional values and must be replaced with sourced data.
The tests `gibbs_standard_tp_bundled` and `gibbs_binary_bundled` are registered
even without the file and skip at runtime if it is missing.
