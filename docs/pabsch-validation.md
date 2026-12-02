# Pabsch electrolyte flash migration audit

Audited 2026-12-02. Reference: Pabsch, Held and Sadowski (2020), supporting information, Tables S2–S9, DOI 10.1021/acs.jced.0c00704.

All 164 new source conditions (T, P, molality) match the published tables exactly in order. All 984 reference values agree exactly with their original local raw tables; each normalized SHA-256 was independently recomputed. Only three include paths and the database path were changed per source. The original raw tables and the PDF remain outside Git. The output columns are xH2O, xCO2, x_anion, x_cation, yH2O, yCO2. Cation charge is +1 or +2 as applicable; anions have charge -1. All species are in the existing imported database. These facts do not establish an independent isofugacity residual.

| System | Table | Rows | Max liquid sum error | Max vapor sum error | Max charge error | Max cation molality equation error |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| KCl | S3 | 37 | 2.220446e-16 | 2.220446e-16 | 0.000000e+0 | 0.000000e+0 |
| MgCl2 | S4 | 4 | 5.000000e-12 | 5.000000e-12 | 9.999918e-13 | 4.375250e-13 |
| CaCl2 | S5 | 8 | 4.499956e-12 | 4.899969e-12 | 1.000006e-12 | 4.908920e-13 |
| NaNO3 | S6 | 24 | 6.700085e-12 | 4.499956e-12 | 0.000000e+0 | 4.171441e-12 |
| KNO3 | S7 | 3 | 4.849898e-12 | 3.999912e-12 | 0.000000e+0 | 2.175066e-13 |
| Mg(NO3)2 | S8 | 8 | 4.620082e-12 | 5.000000e-12 | 1.000006e-12 | 5.355161e-13 |
| NaHCO3 | S9 | 80 | 5.299983e-12 | 5.000000e-12 | 0.000000e+0 | 4.429269e-13 |

The raw table hashes and normalized hashes below refer to read-only source reports. The imported source/reference hashes are in tests/local-source-sha256.json.

| System | Raw SHA-256 | Normalized SHA-256 |
| --- | --- | --- |
| KCl | `ae9ada1da7dcca0e1fe60c4e18de75ccd30a288a559cf128365879bbe517a71f` | `53682639b3d74f9242d48e328233490dea5e3973cad7b1459889b6600ccb4a6a` |
| MgCl2 | `c5d6910986f0e6300b58c0b29495db23688ed904d84e4d40c6ad32a9011c968e` | `9d7fa3cb47c3cc870eae5d472813c67abca26de533c81490ce10b005cd2223f0` |
| CaCl2 | `e80f015337d58ee721d94d82b6a9bc689a4cd3a556839e751cad570bab85fe1a` | `2b187fd490245334075263c9e9309b1f8bed1efeb6a854f4d1a58661cea96e75` |
| NaNO3 | `0db0417f8615f7b10d7dd0e7bb8d487ad263e9b50ba6b5345428ae3accf9e385` | `2788c3e3907325e1322d55207d8a5dddace985f2da8e688cd8fce4eea8529927` |
| KNO3 | `a5e2d9c64092bf87728ad1aaaacc0c630ab5a1bea15a1189c0c542c45ff351d0` | `c0e944cd1b5c9f3d929367af0a660b64dcfccf7f4c5ecbc5b4ca6887d70d1aea` |
| Mg(NO3)2 | `69ad5a2c64994cdaa7a76c6167ce8110c425a82e4dfbf7c2f3678368c40e6351` | `6ad552676a2d9fd591e1a85a5c2bac577c94aa9e9644cf883daea9ceb9263cdc` |
| NaHCO3 | `a116ce20ff2657b95f59a96121ad0f1a9ce6e6b00544ca08394e6acf35c30345` | `bba02650c30ba94b0870053e9c488b11e9064e2718990a60f57136e9d6fd4ef7` |

## Solver caveats

NaCl (run 46930357644): all 47 rows and 282 numerical values reproduce the PC within the original tolerances; maximum difference per column [1.000000082740371e-11, 9.999999092680234e-12, 1.0000056338554941e-12, 1.0000056338554941e-12, 1.0399999750276834e-09, 1.0399999750276834e-09]. Eight points (8, 9, 10, 11, 12, 14, 15, 17) did not satisfy the original squared-change criterion 1e-28; max count 100, max err2 3.00604e-22. Do not promote NaCl or treat these results as converged. KCl uses the same routine with its own original 300-iteration and 1e-15 tolerance (squared 1e-30).

The six other examples use equilibrium_H2O_otherVolatileComponent_and_electrolytes (successive substitution) and 100 iterations. MgCl2 and CaCl2 set tol=1e-15; the nitrate and bicarbonate cases use tol_new_bissec. The existing code in Utilities/equilibrium/equilibrium.cpp tests:

```cpp
if ((std::fabs(dx0) < tol) && (std::fabs(dy0)) && (norm(diffElec,0) < tol)) break;
```

The middle condition tests nonzero dy0 rather than comparison to tol; it can accept a vapor change above tolerance and reject exact zero. This is a source-level finding, not proof of the magnitude of error in any specific result. Do not silently modify the solver or claim a reported success establishes numerical convergence. The wrapper checks the original reported success and iteration limit and the saved composition table independently. All eight cases remain in investigation pending remote evidence and resolution of relevant convergence issues. Future independent isofugacity and derivative diagnostics must use the original thermodynamic formulation. No new numerical tolerance has been substituted for any solver tolerance.
