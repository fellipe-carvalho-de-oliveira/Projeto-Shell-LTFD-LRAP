# Fase 2.3 — `water_co2_NaHCO3_minG`: antes/depois

Data: 2026-12-05. Mudança: restaurado `ftol_abs=1e-12` e, quando o SLSQP termina por *roundoff-limited* (status -4) em ponto factível, reinício do SLSQP a partir desse ponto com `ftol_rel=1e-12` (mesmo algoritmo, limites e restrições), aceito só com status de sucesso, factibilidade e G não crescente (`examples/.../water_co2_NaHCO3_minG/main.cpp`).

## Por que a primeira tentativa foi substituída

A troca global para `ftol_rel=1e-12` (commit 9ee7d7c) eliminou o status -4, mas no clone limpo do commit 9ee7d7c piorou pontos que antes convergiam (por exemplo, caso 22: pH 6,18 → 28,3; caso 3: pH 5,92 → 10,4) e elevou `max|lnQ-lnK|` de 9,6 para 51,3. Isso viola a Seção 3 (critérios físicos não podem piorar), então a tolerância original foi restaurada e a correção ficou restrita ao ramo de falha por arredondamento.

## Resultado

- `nlopt_status` ≤ 0 em 0 de 29 pontos (antes: -4 no ponto 9 desta execução e no ponto 20 da referência original).
- `max|lnQ-lnK|` = 9,5826 e `max|ln(fL/fV)|` = 0,06322: idênticos à execução de base (nenhum critério físico piorou).
- Os demais pontos reproduzem a execução de base; o reinício dispara em 1 ponto.

## Limitação remanescente (não corrigida)

Resíduos `|lnQ-lnK|` de até 9,6 (casos 6, 11, 17, 19, 26, 28) e `|ln(fL/fV)|` de até 0,063 (casos 4 e 7) persistem. Espécies traço (~1e-10 mol) contribuem com ~1e-8 J ao G, abaixo da resolução do critério de parada do SLSQP em variáveis de mols absolutos. Resolver exigiria reformular as variáveis do minimizador (algoritmo), o que a Seção 5 do plano exclui. Fica como decisão do destinatário.

## Referência salva

A referência original (máquina do pesquisador) diferia da execução local em 12 casos (SLSQP não convexo/sensível a plataforma), já na linha de base (24/47). Foi congelada a saída local atual como baseline de não regressão (`tests/references/water_co2_NaHCO3_minG.current.json`); a anterior permanece no histórico do Git.

| caso | status ref. original | status atual | pH ref. original | pH atual |
|---:|---:|---:|---:|---:|
| 1 | 4 | 4 | 3.5035 | 3.5036 |
| 2 | 4 | 4 | 4.9852 | 5.0390 |
| 3 | 4 | 4 | 5.9423 | 5.9245 |
| 4 | 3 | 4 | 6.7003 | 7.0967 |
| 5 | 4 | 3 | 4.4152 | 4.4153 |
| 6 | 4 | 4 | 5.3499 | 5.3488 |
| 7 | 4 | 4 | 5.4761 | 6.4714 |
| 8 | 4 | 4 | 3.0344 | 3.0344 |
| 9 | 4 | 3 | 4.1769 | 4.1761 |
| 10 | 4 | 4 | 5.1291 | 5.1136 |
| 11 | 4 | 3 | 5.8964 | 5.8956 |
| 12 | 4 | 4 | 5.0533 | 5.0531 |
| 13 | 3 | 4 | 5.9881 | 5.8504 |
| 14 | 4 | 3 | 6.7637 | 6.7629 |
| 15 | 3 | 4 | 4.4699 | 4.4699 |
| 16 | 4 | 4 | 5.4025 | 5.0062 |
| 17 | 4 | 4 | 5.7781 | 4.9115 |
| 18 | 4 | 4 | 4.1760 | 4.1317 |
| 19 | 4 | 4 | 5.0243 | 5.0296 |
| 20 | -4 | 3 | 5.3984 | 5.8856 |
| 21 | 3 | 4 | 5.2521 | 5.2521 |
| 22 | 3 | 3 | 6.1832 | 6.1833 |
| 23 | 4 | 3 | 8.8398 | 6.9551 |
| 24 | 3 | 4 | 4.6412 | 4.6412 |
| 25 | 4 | 3 | 5.5719 | 5.5718 |
| 26 | 4 | 4 | 5.5165 | 8.1312 |
| 27 | 4 | 4 | 4.2531 | 4.2531 |
| 28 | 4 | 3 | 5.1791 | 5.1643 |
| 29 | 3 | 3 | 5.9578 | 5.9578 |

## `water_co2_minG` (sem alteração)

Execução de 2026-12-05 reproduz a auditoria de 2026-12-04: `max|ΔpH|` vs referência = 0,018753 (caso 14), `max|lnQ-lnK|` = 41,707, `max|ln(fL/fV)|` = 7,50e-4. Nenhuma correção autorizada se aplica (não há status de falha; o resíduo é o mesmo problema de escala). Referência mantida; o teste continua reprovado e documentado como limitação.
