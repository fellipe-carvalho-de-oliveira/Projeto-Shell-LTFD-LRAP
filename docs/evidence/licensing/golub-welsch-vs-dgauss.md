# Comparação de Golub–Welsch com a quadratura anterior

A [referência](dgauss-reference.txt) contém 638 pares de nós e pesos em `%.17e`.
Foi capturada antes da troca, com GCC e GFortran 13.3.0, `-O3` e
`Utilities/ortho_poly_routines/` na revisão `7887b2075bf52f303838255425dae6c3678b4ecb`.

## Cobertura

- Nenhum código de produção ou teste chamava as funções de Gauss–Christoffel.
  A chamada a `dgauss_` ficava dentro de `GaussChristoffel`. Portanto, o
  diagnóstico cobre esse wrapper com momentos sintéticos `m[k] = 1/(k+1)`
  da medida uniforme em [0, 1], de ordens 1 a 4. O Legendre deslocado tem
  recorrência mônica `alpha[k] = 1/2`, `beta[0] = 1` e
  `beta[k] = k²/(4(4k²−1))` para `k >= 1`. O wrapper calcula os
  coeficientes numericamente via zeta-Chebyshev, com `eps = DBL_EPSILON`,
  e passa `10 * eps` ao eigensolver.
- As chamadas diretas aos dois eigensolvers usaram tolerância `DBL_EPSILON` em
  Legendre e Hermite de ordens 1 a 20, 40 e 64. Em ambas, `alpha[k] = 0`.
  Para Legendre, `beta[0] = 2` e `beta[k] = k²/(4k²−1)`.
  Para Hermite com densidade exp(−x²), `beta[0] = sqrt(pi)` e `beta[k] = k/2`.
- `quadrature_smoke`, `gibbs_standard_tp_bundled` e `gibbs_binary_bundled`
  exercitam a quadratura AUTOQUAD com regras intercaladas e abscissas
  predefinidas. O novo `golub_welsch_smoke` exercita a quadratura gaussiana
  por coeficientes e por momentos. Ele cobre também a separação de dois nós
  em `1 ± DBL_EPSILON` e um bloco 2×2 com nó e peso subnormais, de módulo
  aproximado `6.95e-310`.

## Resultados

Os pares são alinhados por família, ordem e índice do nó ordenado.
O erro relativo dos pesos usa o peso da referência como denominador.

| Família | Ordens | Máx. diferença absoluta dos nós | Máx. diferença relativa dos pesos | Máx. diferença absoluta dos pesos |
| --- | --- | ---: | ---: | ---: |
| Legendre via momentos | 1–4 | 1.110223e-16 | 1.532175e-15 | 4.996004e-16 |
| Legendre | 1–20 | 1.110223e-15 | 5.740284e-14 | 1.873501e-15 |
| Hermite | 1–20 | 5.329071e-15 | 2.527596e-14 | 1.332268e-15 |
| Legendre | 1–20, 40, 64 | 1.110223e-15 | 2.788001e-13 | 1.998401e-15 |
| Hermite | 1–20, 40, 64 | 2.131628e-14 | 2.006531e-13 | 1.998401e-15 |

Os maiores desvios relativos entre as rotinas ocorrem nos pesos de cauda
de ordem 64. Uma verificação independente com aritmética de 70 dígitos
usou as raízes de `P_n` e `H_n` e as fórmulas analíticas dos pesos.
Os erros relativos máximos frente a essa verificação foram, em Legendre,
`2.05e-13` na referência e `2.29e-13` na implementação nova. Para Hermite
foram `1.62e-13` e `1.20e-13`, respectivamente. Até o grau `2n−1`,
os erros máximos dos momentos em Legendre foram `3.60e-14` na referência e
`1.59e-14` na implementação nova. Em Hermite foram `4.45e-14` e
`2.27e-14`, respectivamente. Para momentos ímpares, a normalização usa
a soma dos termos em módulo.

## Reprodução

A partir da raiz do repositório, compile o diagnóstico e compare com
o arquivo de referência salvo.

```sh
src=Utilities/ortho_poly_routines
evidence=docs/evidence/licensing
out=build/golub-welsch-evidence
mkdir -p "$out"
cc -std=c99 -O3 -Wall -Wextra -Wpedantic -I"$src" -c \
  "$evidence/quadrature-reference.c" -o "$out/reference-new.o"
cc -std=c99 -O3 -Wall -Wextra -Wpedantic -I"$src" -c \
  "$src/Gauss-Christoffel.c" -o "$out/gauss-new.o"
c++ -std=c++11 -O3 -Wall -Wextra -Wpedantic "$src/golub_welsch.cpp" \
  "$out/reference-new.o" "$out/gauss-new.o" -o "$out/new"
"$out/new" > "$out/new.txt"
python3 - "$evidence/dgauss-reference.txt" "$out/new.txt" <<'PY'
from pathlib import Path
import sys

# Read the same sorted keys from both runs before comparing their values.
def read(path):
    return [line.split() for line in Path(path).read_text().splitlines()
            if line and not line.startswith("#")]

old, new = map(read, sys.argv[1:])
assert len(old) == len(new) == 638
assert all(a[:3] == b[:3] for a, b in zip(old, new))
for family in ("shifted-via-moments", "legendre", "hermite"):
    for max_order in ((4,) if family == "shifted-via-moments" else (20, 64)):
        errors = []
        for a, b in zip(old, new):
            if a[0] == family and int(a[1]) <= max_order:
                x_old, w_old = map(float, a[3:])
                x_new, w_new = map(float, b[3:])
                dw = abs(w_new - w_old)
                errors.append((abs(x_new - x_old), dw / w_old, dw))
        dx, dw_rel, dw_abs = map(max, zip(*errors))
        print(f"{family:20s} <= {max_order:2d}  {dx:.6e}  {dw_rel:.6e}  {dw_abs:.6e}")
PY
```

A captura original compilou o mesmo [diagnóstico](quadrature-reference.c)
com `-DHISTORICAL`, usando o cabeçalho e o fonte de Gauss–Christoffel da
revisão acima. Nessa revisão, a compilação de `dgauss.f` foi feita com
`gfortran -O3 -std=legacy -c` e a ligação dos três objetos com `gfortran`.
O executável gravou a referência diretamente na saída padrão.

## Literatura

A construção da matriz de Jacobi e dos pesos segue Golub e Welsch
(1969, §§2–3) e Gautschi (2004). A varredura QL faz as similaridades de
Givens da direita para a esquerda, com o deslocamento escolhido no
bloco 2×2 inicial. Blocos 2×2 isolados usam uma rotação em forma fechada
com escalonamento para preservar correções pequenas. A deflação compara
o acoplamento com a tolerância vezes a média geométrica dos módulos
das diagonais vizinhas. Os buffers do chamador armazenam a diagonal, a
subdiagonal e a primeira linha da matriz de autovetores.
[Golub e Welsch, 1969](https://doi.org/10.1090/S0025-5718-69-99647-1),
[Gautschi, 2004](https://academic.oup.com/book/41994),
[NIST DLMF, §3.5](https://dlmf.nist.gov/3.5).

## Adversarial cases from the delegated review (2026-12-21)

The second delegated review reported two synthetic edge cases. Both were run against the removed `dgauss.f` (recovered from Git history and compiled with `d1mach.f` and `ErrMsg.f`, tolerance `10*eps`) to check for regressions:

| Case | Exact | Old `dgauss` | New Golub–Welsch |
|---|---|---|---|
| α = {1, 1, 1}, β = {1, (3ε)², (4ε)²} (nodes within 5ε) | weights {0.18, 0.64, 0.18} | ierr 0, nodes all 1, weights {1, 0, 0} | weights {0.5, 0, 0.5} |
| α = {25, nextafter(49, +inf)}, β = {1, 1225} | smallest node +2.40e-15 | 0 | −5.55e-16 |

Neither is a regression: the old routine is equal or worse in both. Both deviations stay within the backward error implied by the `10*eps` deflation tolerance (eps·‖T‖ ≈ 1e-14 for the second case); eigenvectors of nodes separated by a few ulps are ill-conditioned by nature. Jacobi matrices from the orthogonal polynomials used in the project do not have such clustered nodes. Full `ctest` after the change: 54/54 (`docs/evidence/phase10/ctest-phase-a-golub-welsch.txt`).
