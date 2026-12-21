# logK: antes/depois (2026-12-05, Fase 2.1)

Antes (base d2e4e7f): constantes log10 K usadas como ln K; 12 modos ativos (corte absoluto 1e-15) para 9 reações.
Depois: log10 K convertido para ln K; corte relativo 1e-14 de A^T A; posto numérico reportado (9).

## Antes
[VALIDACAO] lnK fornecido vs. lnK reconstruido
M = 9 reacoes, N = 16 especies
max |d| = 1.536771e-12   rms = 8.763932e-13
idx   id   lnK_in         lnK_rec        diff
  0    1    -13.994800    -13.994800      0.000000
  1    2     10.339300     10.339300     -0.000000
  2    3     16.680700     16.680700     -0.000000
  3    4      1.978940      1.978940     -0.000000
  4    5    -11.809000    -11.809000     -0.000000
  5    6      2.928100      2.928100     -0.000000
  6    7     -9.831360     -9.831360     -0.000000
  7    8    -22.998700    -22.998700     -0.000000
  8    9     -8.501430     -8.501430     -0.000000

[mu_hat] potenciais quimicos padrao aparentes (J/mol):
  H2O(l) : 2.758820e+05
  H+(aq) : 4.530852e+04
  OH-(aq) : 2.652660e+05
  CO3-2(aq) : 2.163527e+05
  HCO3-(aq) : 2.360305e+05
  CO2(aq) : -1.026299e+04
  SO4-2(aq) : 2.634309e+05
  HSO4-(aq) : 3.038337e+05
  Mg+2(aq) : -3.835414e+05
  MgOH+(aq) : -1.236939e+05
  MgCO3(aq) : -1.744473e+05
  H4SiO4(aq) : -2.420134e+05
  H3SiO4-(aq) : -2.629504e+05
  H2SiO4-2(aq) : -2.756176e+05
  CaCO3(s) : 4.246415e+05
  Ca+2(aq) : 2.293635e+05


## Depois
Singular values (desc): 4.117515e+00 2.299255e+00 1.962381e+00 1.500136e+00 1.445860e+00 1.204507e+00 1.056790e+00 1.000000e+00 1.000000e+00 2.293850e-08 1.607666e-08 1.123039e-08 0.000000e+00 0.000000e+00 0.000000e+00 0.000000e+00
Numerical rank: 9 of 9 (max possible)
[VALIDACAO] lnK fornecido vs. lnK reconstruido
M = 9 reacoes, N = 16 especies
max |d| = 1.315392e-12   rms = 5.121296e-13
idx   id   lnK_in         lnK_rec        diff
  0    1    -32.224218    -32.224218      0.000000
  1    2     23.807118     23.807118     -0.000000
  2    3     38.408731     38.408731     -0.000000
  3    4      4.556678      4.556678      0.000000
  4    5    -27.191227    -27.191227     -0.000000
  5    6      6.742199      6.742199     -0.000000
  6    7    -22.637543    -22.637543      0.000000
  7    8    -52.956464    -52.956464      0.000000
  8    9    -19.575266    -19.575266     -0.000000

[mu_hat] potenciais quimicos padrao aparentes (J/mol):
  H2O(l) : -1.599688e+04
  H+(aq) : 4.073121e+04
  OH-(aq) : 2.315436e+04
  CO3-2(aq) : 1.320113e+04
  HCO3-(aq) : -5.084484e+03
  CO2(aq) : 1.544684e+04
  SO4-2(aq) : -1.471770e+04
  HSO4-(aq) : 1.471770e+04
  Mg+2(aq) : -2.388433e+03
  MgOH+(aq) : 8.289359e+03
  MgCO3(aq) : -5.900926e+03
  H4SiO4(aq) : -2.173356e+04
  H3SiO4-(aq) : -6.347269e+03
  H2SiO4-2(aq) : 2.808082e+04
  CaCO3(s) : -1.766256e+04
  Ca+2(aq) : 1.766256e+04

