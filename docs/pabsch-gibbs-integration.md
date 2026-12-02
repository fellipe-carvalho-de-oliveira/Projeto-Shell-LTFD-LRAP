# Pabsch–Gibbs integration audit — 2026-12-02

Commit fc5877feb691c191abdafb9c53dc355805ffef78: engineering/regressions 9/9 ([run 46941231015](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46941231015)); scientific 6/12 ([run 46941230889](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46941230889)). All 211 flash points and 1266 fractions pass the original numeric tolerances. NaCl has 8/47 and KCl 11/37 points failing squared change. KCl points 3,10,12,13,14,15,19,20,21,22,29; maximum squared change 1.33778e-22 against 1e-30, maximum count 300. The six successive-substitution tests passed their table and declared-convergence checks, but the documented dy0 stopping-condition finding remains. Do not promote yet.

## Pairing audit

All eight consumer source T/P/molality arrays agree exactly in value and order with the respective producer arrays. All eight original molFracEquilibrium.dat files differ numerically from the current producer references in every row. Comparing with the original producer regression rule (abs=1e-8 OR relative scaled by max(1, abs(a), abs(b)) <=1e-6), 69/211 historical rows fail. Neither the cause of the difference nor the historical producer source version is established. Do not treat new input as reproduction of old output.

| System | Rows | Distinct rows | Rows outside tolerance | Max absolute difference |
| --- | ---: | ---: | ---: | ---: |
| NaCl | 47 | 47 | 27 | 5.335692e-5 |
| KCl | 37 | 37 | 22 | 4.724163493763367e-5 |
| MgCl2 | 4 | 4 | 4 | 7.343662e-5 |
| CaCl2 | 8 | 8 | 5 | 7.127615e-5 |
| NaNO3 | 24 | 24 | 5 | 1.791547e-6 |
| KNO3 | 3 | 3 | 2 | 1.855085e-6 |
| Mg(NO3)2 | 8 | 8 | 4 | 3.918642e-6 |
| NaHCO3 | 80 | 80 | 0 | 7.75815e-7 |

The consumers have active standardProps.yaml reads, but all eight initialize G_std_Liq and G_std_Vap to zero. Verify dead-read status individually before removing a loader. The original report label "Molalidade (KCl)" occurs even for other salts; species and stoichiometry identify the actual system. The directory name 8-NaHNO3_CO2_H2O_minimization is legacy; source species are HCO3- and Na+. Do not infer thermodynamics from the name.

## KNO3 pilot

Original source and historical summary identified by the source hash manifest. Raw report SHA-256 79d90d825b2366d7aad86a99d76a418c1d5810120cf7f672793ca99df8b34a9a; normalized 0eb822f91100dc44bd70e12a4e83de653774d4fabcec679779c1ee28065dd728; historical input SHA-256 4efc1bfb8b61c7448a88001f57980ac81357ce35257e45466b6bd98e80a8b821. Local audit independently recomputed all hashes and reproduced 24/24 metrics and 18/18 isofugacity values. The three original reports all fail the local-versus-isofugacity criterion 1e-12: differences 7.3430328784e-7, 1.4706842257e-6 and 3.1195155955e-6. Maximum |muL-muV| for Local (in units printed by the source) 6.0712609000007633e-5. Historical run time 55 s. Raw report and input file remain outside Git.

Only six unused declarations/reads and their explanatory comment were changed. In the original source, standardPropsPath has exactly three occurrences; liquid_props and vapor_props each two. The loader mutates only the supplied vectors and emits console diagnostics; neither vector is used by the calculation. Standard Gibbs terms remain zero; no objective, constraints, algorithm, or tolerance modified. This intentionally removes an unused I/O dependency, not a standard-state thermodynamics correction. Legacy report label remains for traceability.

The integrated wrapper runs the actual flash in an isolated tree, validates all original producer checks, copies output.dat byte-for-byte to the consumer, checks the reported case order and isofugacity row against the actual generated feed, reports objective/beta/chemical-potential and molality differences, and requires the original local-vs-flash criterion. The historic report is not a new acceptance baseline. Historical audit mode requires the two exact original files and checks their hashes, metrics, and the original failed convergence criterion. No historical raw data is embedded. The producer's dy0 caveat prevents scientific promotion even if the integrated test passes. Compile/run pending on GitHub.

## Complete historical audit and integrated cases

All seven remaining reports, their exact input tables, and source files were audited. The normalized hashes match the historical summaries. All 208 additional points (1664 metrics and 1248 feed fractions) match exactly; combined with KNO3, 211 points, 1688 metrics and 1266 feed fractions. Every point fails the original local-versus-isofugacity criterion 1e-12. All three printed composition rows per point are finite, normalized and charge-balanced at the saved absolute tolerance. No new tolerance is introduced.

| System | Points (all fail) | Max local vs flash | Max local chemical-potential difference | Max molality deviation | Elapsed seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| na_cl | 47 | 0.000052613144462 | 0.00037001825 | 0.0002286817 | 630 |
| k_cl | 37 | 0.000046749328921 | 0.00048823543 | 0.000204453 | 518 |
| mg_cl2 | 4 | 0.000072562981879 | 0.00000146812 | 0.0003133249 | 45 |
| ca_cl2 | 8 | 0.000070578994028 | 0.0000319713 | 0.0003049861 | 83 |
| na_no3 | 24 | 0.0000017919240625 | 0.000070491437 | 0.0000055345 | 354 |
| mg_no3 | 8 | 0.0000022898391589 | 0.000481695531 | 0.000013768 | 162 |
| na_hco3 | 80 | 7.7430600082e-7 | 0.000150333347 | 8.237e-7 | 1357 |

Elapsed time is the final cumulative report time, not the sum of intermediate cumulative values. The exact raw report and feed hashes are stored in tests/gibbs_case_config.json; raw reports and feeds stay outside Git. In each source the six unused standard-property declarations/reads were verified individually and removed; the standard Gibbs terms stay zero. Each CTest uses the actual flash producer. For NaCl/KCl only, squared-change failures are retained and the otherwise verified feed may continue to Gibbs as an investigation; any such producer failure still fails the integrated test. Other producer errors stop execution. No substitution of saved input or historical objective targets. Divalent salts use the original anion-to-cation ratio of two. The legacy NaHNO3 directory actually contains NaHCO3. Remote build and execution remain unverified. Scientific CI splits disjoint core/flash and integrated-Gibbs subsets without relaxing failures.

## Remote pilot — 2026-12-02

Run [46949967018](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46949967018), commit 6e84bbb: real KNO3 producer completed, all 18 fractions passed (max absolute deviation 2e-11), then the actual consumer completed. The three local-vs-isofugacity differences were 6.4857657955e-7, 1.2282490879e-6, 2.8035898736e-7; all exceed 1e-12. Max chemical potential difference 0.000170010755; max molality delta 2.6446e-6. No numerical settings changed. Scientific failure, not an execution failure.
