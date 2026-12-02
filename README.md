# Projeto Shell LTFD LRAP

A C++ implementation of the PC-SAFT and electrolyte PC-SAFT equations of state. This initial repository contains the thermodynamic core, parameter readers, and diagnostics for temperature-dependent binary interactions and electrolyte derivatives. The water–CO₂ reactive equilibrium examples (salt-free, NaCl, KCl and NaHCO3) are included with saved PC regressions; other phase and chemical equilibrium cases remain pending.

Developed at UFRJ's Laboratory for Advanced Oil Recovery (LRAP). Project documentation credits Fellipe Carvalho de Oliveira.

## Build and run

Install a C compiler, C++20 compiler, Fortran compiler, CMake, NLopt with its C++ headers, and Python 3 for the validation script. On Ubuntu, the relevant packages are `gcc`, `g++`, `gfortran`, `cmake`, `libnlopt-cxx-dev`, and `python3`.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

Use `ctest --test-dir build -R born_term --output-on-failure` to run the Born-term comparison alone. GitHub Actions runs the engineering and consolidated regression checks separately from the unresolved scientific investigations. Regression tests compare their output against the saved local summaries; smoke tests have their own functional checks. The Born diagnostic uses the original Makefile’s `-O2` profile for its finite-difference comparison. `tests/local-source-sha256.json` records original and transferred source hashes and the portability edits.

- `PCSAFT/` contains the equations of state and analytical derivative routines.
- `databases/pcsaft/` contains parameter tables and their reader.
- `examples/pcsaft/cpp/` contains the diagnostic executables.
- `tests/` contains the diagnostic output checks.

## CI categories and open investigations

Every registered CTest test has exactly one CI category. The engineering workflow checks integrity, portable configuration, compilation/linking of all targets and functional smoke tests; its second job runs consolidated PC regressions. The separate scientific workflow runs the unresolved tests with their original strict failure behavior. Both run automatically on relevant changes and can be launched manually in Actions. Documentation-only changes do not start them. A red scientific workflow must not be interpreted as a red engineering workflow, and an engineering pass does not establish scientific correctness.

```sh
python3 tests/check_ci_partitions.py build
ctest --test-dir build -L '^engineering

The local DIRECT implementation is preserved in `Utilities/direct/` with its original AUTHORS, COPYING and README, and the [upstream NLopt copyright notice](Utilities/direct/NLOPT-COPYRIGHT). Its standalone smoke test checks a known convex objective. This is not a thermodynamic regression. The other deferred dependencies still require provenance and redistribution review.

The project also builds the authorized local quadrature and ODRPACK variants. A Fortran compiler (GNU gfortran is tested) is required in addition to C and C++20. The quadrature smoke test checks the integral of x² over [0,1]. The ODRPACK smoke test exercises the local C++/Fortran bridge and analytic Jacobians on an exact linear fit; neither smoke test establishes thermodynamic equivalence. Original author notices and local modifications are retained; private repository authorization is not a public license.

## Portability

The `sigma_temperature_smoke` test only exercises the original input initialization; the numerical derivative blocks in that source are commented out, and a corresponding numerical reference is not yet verified. It is not a regression approval.

The checkout may be located in any directory, including a path containing spaces. Do not hardcode machine-specific absolute paths, usernames, or installation locations in source files, build scripts, data references, or examples. Use paths relative to the project or case directory, CMake dependency discovery, and configurable inputs. CMake and runtime code may resolve absolute paths dynamically from the current checkout. Run the diagnostics with CTest so their working directories are set correctly.

## Water–CO₂ reactive equilibrium

The original salt-free case uses the published 37-point series from Ascani et al. (2022), supporting information, Table 7, pp. 12–14, with experimental data attributed to Peng et al. (2013), *Journal of Supercritical Fluids* 82, 129–137. The reaction JSON cites Duan (2008). The NaCl and KCl cases follow Tables 9 and 10, with experimental data attributed to Li et al. and Mutailipu et al., respectively. All 42 points passed the original local regression tolerances in Actions run 46915575473.

The NaHCO3 series follows Table 8. All 29 points reproduce the saved PC metrics within the original tolerances, but case 23 fails the original electroneutrality check both locally and remotely. The Gibbs-minimization variant uses its own 37-point PC reference; its pH regression and thermodynamic consistency remain unresolved (Actions run 46919239402). Neither is a scientific approval.

Run one case with `ctest --test-dir build -R '^water_co2$' --output-on-failure`.

## Project handoff

Start with [PROJECT_STATE.md](PROJECT_STATE.md) for the current status and working constraints. The [implementation and validation plan](docs/superpowers/plans/2026-12-02-pcsaft-implementation-validation.md) lists the planned executables and checks. The [source manifest](docs/import-manifest.json) records the files considered for import and the deferred cases.

## References

- Gross and Sadowski (2001), [10.1021/ie0003887](https://doi.org/10.1021/ie0003887)
- Held et al. (2014), [10.1016/j.cherd.2014.05.017](https://doi.org/10.1016/j.cherd.2014.05.017)
- Ascani et al. (2022), [10.1039/D2CC02943J](https://doi.org/10.1039/D2CC02943J)
- Duan and Li (2008), [10.1016/j.gca.2008.07.025](https://doi.org/10.1016/j.gca.2008.07.025)
- Leal et al. (2016), [10.1016/j.chemgeo.2016.05.029](https://doi.org/10.1016/j.chemgeo.2016.05.029)

All rights reserved until release.
 --no-tests=error --output-on-failure
ctest --test-dir build -L '^regression

The local DIRECT implementation is preserved in `Utilities/direct/` with its original AUTHORS, COPYING and README, and the [upstream NLopt copyright notice](Utilities/direct/NLOPT-COPYRIGHT). Its standalone smoke test checks a known convex objective. This is not a thermodynamic regression. The other deferred dependencies still require provenance and redistribution review.

The project also builds the authorized local quadrature and ODRPACK variants. A Fortran compiler (GNU gfortran is tested) is required in addition to C and C++20. The quadrature smoke test checks the integral of x² over [0,1]. The ODRPACK smoke test exercises the local C++/Fortran bridge and analytic Jacobians on an exact linear fit; neither smoke test establishes thermodynamic equivalence. Original author notices and local modifications are retained; private repository authorization is not a public license.

## Portability

The `sigma_temperature_smoke` test only exercises the original input initialization; the numerical derivative blocks in that source are commented out, and a corresponding numerical reference is not yet verified. It is not a regression approval.

The checkout may be located in any directory, including a path containing spaces. Do not hardcode machine-specific absolute paths, usernames, or installation locations in source files, build scripts, data references, or examples. Use paths relative to the project or case directory, CMake dependency discovery, and configurable inputs. CMake and runtime code may resolve absolute paths dynamically from the current checkout. Run the diagnostics with CTest so their working directories are set correctly.

## Water–CO₂ reactive equilibrium

The original salt-free case uses the published 37-point series from Ascani et al. (2022), supporting information, Table 7, pp. 12–14, with experimental data attributed to Peng et al. (2013), *Journal of Supercritical Fluids* 82, 129–137. The reaction JSON cites Duan (2008). The NaCl and KCl cases follow Tables 9 and 10, with experimental data attributed to Li et al. and Mutailipu et al., respectively. All 42 points passed the original local regression tolerances in Actions run 46915575473.

The NaHCO3 series follows Table 8. All 29 points reproduce the saved PC metrics within the original tolerances, but case 23 fails the original electroneutrality check both locally and remotely. The Gibbs-minimization variant uses its own 37-point PC reference; its pH regression and thermodynamic consistency remain unresolved (Actions run 46919239402). Neither is a scientific approval.

Run one case with `ctest --test-dir build -R '^water_co2$' --output-on-failure`.

## Project handoff

Start with [PROJECT_STATE.md](PROJECT_STATE.md) for the current status and working constraints. The [implementation and validation plan](docs/superpowers/plans/2026-12-02-pcsaft-implementation-validation.md) lists the planned executables and checks. The [source manifest](docs/import-manifest.json) records the files considered for import and the deferred cases.

## References

- Gross and Sadowski (2001), [10.1021/ie0003887](https://doi.org/10.1021/ie0003887)
- Held et al. (2014), [10.1016/j.cherd.2014.05.017](https://doi.org/10.1016/j.cherd.2014.05.017)
- Ascani et al. (2022), [10.1039/D2CC02943J](https://doi.org/10.1039/D2CC02943J)
- Duan and Li (2008), [10.1016/j.gca.2008.07.025](https://doi.org/10.1016/j.gca.2008.07.025)
- Leal et al. (2016), [10.1016/j.chemgeo.2016.05.029](https://doi.org/10.1016/j.chemgeo.2016.05.029)

All rights reserved until release.
 --no-tests=error --output-on-failure
ctest --test-dir build -L '^investigation

The local DIRECT implementation is preserved in `Utilities/direct/` with its original AUTHORS, COPYING and README, and the [upstream NLopt copyright notice](Utilities/direct/NLOPT-COPYRIGHT). Its standalone smoke test checks a known convex objective. This is not a thermodynamic regression. The other deferred dependencies still require provenance and redistribution review.

The project also builds the authorized local quadrature and ODRPACK variants. A Fortran compiler (GNU gfortran is tested) is required in addition to C and C++20. The quadrature smoke test checks the integral of x² over [0,1]. The ODRPACK smoke test exercises the local C++/Fortran bridge and analytic Jacobians on an exact linear fit; neither smoke test establishes thermodynamic equivalence. Original author notices and local modifications are retained; private repository authorization is not a public license.

## Portability

The `sigma_temperature_smoke` test only exercises the original input initialization; the numerical derivative blocks in that source are commented out, and a corresponding numerical reference is not yet verified. It is not a regression approval.

The checkout may be located in any directory, including a path containing spaces. Do not hardcode machine-specific absolute paths, usernames, or installation locations in source files, build scripts, data references, or examples. Use paths relative to the project or case directory, CMake dependency discovery, and configurable inputs. CMake and runtime code may resolve absolute paths dynamically from the current checkout. Run the diagnostics with CTest so their working directories are set correctly.

## Water–CO₂ reactive equilibrium

The original salt-free case uses the published 37-point series from Ascani et al. (2022), supporting information, Table 7, pp. 12–14, with experimental data attributed to Peng et al. (2013), *Journal of Supercritical Fluids* 82, 129–137. The reaction JSON cites Duan (2008). The NaCl and KCl cases follow Tables 9 and 10, with experimental data attributed to Li et al. and Mutailipu et al., respectively. All 42 points passed the original local regression tolerances in Actions run 46915575473.

The NaHCO3 series follows Table 8. All 29 points reproduce the saved PC metrics within the original tolerances, but case 23 fails the original electroneutrality check both locally and remotely. The Gibbs-minimization variant uses its own 37-point PC reference; its pH regression and thermodynamic consistency remain unresolved (Actions run 46919239402). Neither is a scientific approval.

Run one case with `ctest --test-dir build -R '^water_co2$' --output-on-failure`.

## Project handoff

Start with [PROJECT_STATE.md](PROJECT_STATE.md) for the current status and working constraints. The [implementation and validation plan](docs/superpowers/plans/2026-12-02-pcsaft-implementation-validation.md) lists the planned executables and checks. The [source manifest](docs/import-manifest.json) records the files considered for import and the deferred cases.

## References

- Gross and Sadowski (2001), [10.1021/ie0003887](https://doi.org/10.1021/ie0003887)
- Held et al. (2014), [10.1016/j.cherd.2014.05.017](https://doi.org/10.1016/j.cherd.2014.05.017)
- Ascani et al. (2022), [10.1039/D2CC02943J](https://doi.org/10.1039/D2CC02943J)
- Duan and Li (2008), [10.1016/j.gca.2008.07.025](https://doi.org/10.1016/j.gca.2008.07.025)
- Leal et al. (2016), [10.1016/j.chemgeo.2016.05.029](https://doi.org/10.1016/j.chemgeo.2016.05.029)

All rights reserved until release.
 --no-tests=error --output-on-failure
```

The investigations currently include Born, NaHCO3 and the water–CO2 Gibbs variant. They are not marked expected-fail, skipped, or allowed to fail silently. Promotion to consolidated regression requires recorded evidence under the original acceptance criteria and resolution of relevant scientific issues. The default unfiltered CTest command still runs all tests and returns failure if any test fails.

## Third-party components

The local DIRECT implementation is preserved in `Utilities/direct/` with its original AUTHORS, COPYING and README, and the [upstream NLopt copyright notice](Utilities/direct/NLOPT-COPYRIGHT). Its standalone smoke test checks a known convex objective. This is not a thermodynamic regression. The other deferred dependencies still require provenance and redistribution review.

The project also builds the authorized local quadrature and ODRPACK variants. A Fortran compiler (GNU gfortran is tested) is required in addition to C and C++20. The quadrature smoke test checks the integral of x² over [0,1]. The ODRPACK smoke test exercises the local C++/Fortran bridge and analytic Jacobians on an exact linear fit; neither smoke test establishes thermodynamic equivalence. Original author notices and local modifications are retained; private repository authorization is not a public license.

## Portability

The `sigma_temperature_smoke` test only exercises the original input initialization; the numerical derivative blocks in that source are commented out, and a corresponding numerical reference is not yet verified. It is not a regression approval.

The checkout may be located in any directory, including a path containing spaces. Do not hardcode machine-specific absolute paths, usernames, or installation locations in source files, build scripts, data references, or examples. Use paths relative to the project or case directory, CMake dependency discovery, and configurable inputs. CMake and runtime code may resolve absolute paths dynamically from the current checkout. Run the diagnostics with CTest so their working directories are set correctly.

## Water–CO₂ reactive equilibrium

The original salt-free case uses the published 37-point series from Ascani et al. (2022), supporting information, Table 7, pp. 12–14, with experimental data attributed to Peng et al. (2013), *Journal of Supercritical Fluids* 82, 129–137. The reaction JSON cites Duan (2008). The NaCl and KCl cases follow Tables 9 and 10, with experimental data attributed to Li et al. and Mutailipu et al., respectively. All 42 points passed the original local regression tolerances in Actions run 46915575473.

The NaHCO3 series follows Table 8. All 29 points reproduce the saved PC metrics within the original tolerances, but case 23 fails the original electroneutrality check both locally and remotely. The Gibbs-minimization variant uses its own 37-point PC reference; its pH regression and thermodynamic consistency remain unresolved (Actions run 46919239402). Neither is a scientific approval.

Run one case with `ctest --test-dir build -R '^water_co2$' --output-on-failure`.

## Project handoff

Start with [PROJECT_STATE.md](PROJECT_STATE.md) for the current status and working constraints. The [implementation and validation plan](docs/superpowers/plans/2026-12-02-pcsaft-implementation-validation.md) lists the planned executables and checks. The [source manifest](docs/import-manifest.json) records the files considered for import and the deferred cases.

## References

- Gross and Sadowski (2001), [10.1021/ie0003887](https://doi.org/10.1021/ie0003887)
- Held et al. (2014), [10.1016/j.cherd.2014.05.017](https://doi.org/10.1016/j.cherd.2014.05.017)
- Ascani et al. (2022), [10.1039/D2CC02943J](https://doi.org/10.1039/D2CC02943J)
- Duan and Li (2008), [10.1016/j.gca.2008.07.025](https://doi.org/10.1016/j.gca.2008.07.025)
- Leal et al. (2016), [10.1016/j.chemgeo.2016.05.029](https://doi.org/10.1016/j.chemgeo.2016.05.029)

All rights reserved until release.
