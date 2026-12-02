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
