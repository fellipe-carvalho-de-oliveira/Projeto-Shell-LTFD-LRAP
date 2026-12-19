# MgCl2 — polimento de Gibbs pós-SLSQP

Build Release com GCC 13.3 e NLopt 2.7.1. Os valores antes e depois vêm da linha `GIBBS_POLISH`, com reavaliação pela EOS. Os códigos NLopt 3 e 4 indicam, respectivamente, `FTOL_REACHED` e `XTOL_REACHED`.

| Série | Ponto | ‖r‖∞ antes | ‖r‖∞ depois | G/RT antes | G/RT depois | β antes | β depois | NLopt | Polimento | Iter. |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| Integrado | 1 | 3.593e-07 | 3.593e-07 | -3.061136514203626 | -3.061136514203626 | 0.486995105429 | 0.486995105429 | 3 | already_converged | 0 |
| Integrado | 2 | 1.810e-06 | 2.038e-12 | -3.392260054872089 | -3.392260054872120 | 0.474572858288 | 0.474572838977 | 4 | converged | 1 |
| Integrado | 3 | 2.900e-07 | 2.900e-07 | -2.252346047277224 | -2.252346047277224 | 0.486972438272 | 0.486972438272 | 3 | already_converged | 0 |
| Integrado | 4 | 1.997e-07 | 1.997e-07 | -2.541110353722373 | -2.541110353722373 | 0.474540617548 | 0.474540617548 | 3 | already_converged | 0 |
| Histórico | 1 | 5.952e-07 | 5.952e-07 | -3.061124288349279 | -3.061124288349279 | 0.486997615201 | 0.486997615201 | 3 | already_converged | 0 |
| Histórico | 2 | 1.175e-06 | 9.271e-13 | -3.392241928617493 | -3.392241928617503 | 0.474576258241 | 0.474576242717 | 3 | converged | 1 |
| Histórico | 3 | 9.050e-07 | 9.050e-07 | -2.252240705206452 | -2.252240705206452 | 0.487005821286 | 0.487005821286 | 3 | already_converged | 0 |
| Histórico | 4 | 1.239e-06 | 7.092e-13 | -2.540945359474802 | -2.540945359474728 | 0.474588633373 | 0.474588623153 | 4 | converged | 1 |

Os dois CTests MgCl2 passaram. O replay histórico também passou na comparação com a referência, com diferenças absolutas máximas de `1.74e-8` em β e `1.265e-7` em `max_abs_delta`. O maior aumento de G/RT foi `7.42e-14` no ponto histórico 4, ante o limite calculado de `2.54e-9`.

Uma build instrumentada registrou zero pedidos de alocação durante 12 iterações do laço de Newton em cada um de três estados de diagnóstico. A troca dos buffers iônicos preservou, bit a bit, as propriedades e derivadas da EOS em 54 avaliações finitas de misturas de dois, quatro e seis componentes.

O objetivo binário legado avalia a contração de Gibbs–Duhem na base fixa de moles do feed líquido. A contração se anula analiticamente em qualquer base molar. Essa escolha preserva o arredondamento do SLSQP e a contagem de avaliações da referência do CTest `gibbs_binary_bundled`.

## Jacobiano

O diagnóstico compara quatro entradas por estado com diferenças finitas centradas. O erro máximo é calculado por entrada como `|analítico − numérico| / |numérico|`. O limite do diagnóstico é `1e-5`.

| Estado | n líquido (mol) | n vapor (mol) | Erro relativo máximo do polidor | Erro relativo máximo da API legada |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0.480 | 0.527 | 1.659825e-08 | 1.659926e-08 |
| 2 | 1.233 | 0.773 | 1.191729e-08 | 1.197582e-08 |
| 3 | 0.764 | 0.940 | 1.029210e-08 | 1.026609e-08 |

## Reprodução

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build -V -R '^gibbs_(mg_cl2_(integrated|historical)|polish_jacobian)$'
ctest --test-dir build --output-on-failure -R '^(gibbs_total_derivatives|chemical_potential_derivatives)$'
ctest --test-dir build --output-on-failure -j 4 -E '^gibbs_.*_(integrated|historical)$|^water_co2_minG$'
```
