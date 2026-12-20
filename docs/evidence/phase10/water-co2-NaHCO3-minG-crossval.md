# Validação cruzada de water_co2_NaHCO3_minG com Newton

Execução de 2026-12-20, sobre `b64a33f` com as alterações desta tarefa (terceira rodada de revisão). Build Release com GCC, `-O3 -DNDEBUG -Wall -Wextra -Wpedantic` e NLopt 2.7.1 bundled. Os dois drivers usam DebyeHuckelBorn na fase líquida, a mesma EOS, os mesmos estados de referência e as três reações do carbonato. A alimentação em cada um dos 29 pares T/P/molalidade contém 0,9 mol de H₂O, 0,1 mol de CO₂ e NaHCO₃ na molalidade publicada, na base da massa de água alimentada. Os casos 1 e 8 têm zero sal.

## Causa e correção

O SLSQP original já tinha as linhas de balanço de C/H/O/carga e de Na (com seleção de posto). A função objetivo `gibbs_objective_Ions_salt` excluía explicitamente o termo do Na+ e as suas contribuições ao gradiente. Mesmo com quantidade fixa, o potencial químico do Na+ varia com a composição. Logo a omissão de `n_Na μ_Na` muda os derivados do Gibbs nas direções reativas. Além disso, o critério de parada em G com variáveis de mols absolutos tolerava grandes erros nas espécies traço, conforme [a auditoria de 2026-12-04](../../audit-2026-12-04.md) e [a evidência da fase 2](../phase2/naHCO3-minG-before-after.md).

O SLSQP agora inclui todas as espécies líquidas, escala G e seu gradiente por RT e fixa Na pelos limites inferiores e superiores. As linhas independentes de C, H e carga asseguram O porque, para a ordem de espécies utilizada,

```text
O = H/2 + 2C + (Na − carga)/2.
```

O polidor reativo compartilhado com `water_co2_minG` usa nove quantidades molares e cinco coordenadas logarítmicas independentes. Para alimentação com Na positivo, as coordenadas são H+, OH−, CO₃²−, H₂O(V) e CO₂(L). As quantidades dependentes obedecem

```text
n_Na = Na_feed
n_HCO3 = Na_feed + n_H − n_OH − 2 n_CO3
n_H2O(L) = (H_feed − Na_feed)/2 − n_H2O(V) − n_H + n_CO3
n_CO2(V) = C_feed − n_CO2(L) − n_HCO3 − n_CO3
```

Para Na = 0, as coordenadas do caso sem sal reconstroem H+ diretamente e o Na fica exatamente zero. Nas derivadas de dispersão PC-SAFT, o peso de cada par contém o produto `x[i]*x[j]`. A divisão por esse mesmo produto nas derivadas de primeira e segunda ordem gerava `0/0` para os pares com Na ausente e propagava NaN aos coeficientes das espécies presentes. O ramo para fração exatamente zero cancela o produto analiticamente. Para todo par com frações positivas, a avaliação conserva o produto, os pesos e a ordem das operações originais, inclusive quando o produto sofre underflow.

A derivada do log da fugacidade total `D_ln_fugacity_Dxj` voltou à expressão do HEAD. O termo ideal fora da diagonal continua representado por `0/0` quando a espécie da linha está ausente. O polidor e o SLSQP usam as derivadas de `ln(phi)` e o polidor omite a linha do Na ausente.

Uma sonda compilada com GCC Release `-O3` comparou por `cmp` os resultados binários do HEAD e da correção em 375 estados com frações positivas. Foram 38.875 valores binários idênticos, incluindo P, Z, potenciais químicos, fugacidades e suas derivadas. A amostra cruzou 2, 4 e 7 componentes, 5 composições por mistura, 5 temperaturas entre 298,15 e 475 K e 5 densidades entre 50 e 38.000 mol/m³. Em 125 estados com Na = 0, a sonda encontrou 0 de 6.125 derivadas de coeficientes de fugacidade finitas no HEAD e 6.125 de 6.125 com a correção. O termo ideal fora da diagonal da linha do Na continuou NaN em todos esses estados.

O Newton resolve as três equações de reação e duas de isofugacidade com Jacobiano analítico em coordenadas logarítmicas, amortecimento e armazenamento pré-alocado. A aceitação exige resíduos internos químico e de fase ≤ 1e-10, raízes de densidade estáveis, pressão e limites respeitados, todos os cinco balanços dentro do arredondamento e G/RT não crescente além da tolerância de arredondamento escalada. Se o SLSQP retorna erro de balanço acima do arredondamento, a referência energética é a projeção factível que mantém todas as cinco coordenadas independentes. A saída registra a energia original, a energia da projeção, o código bruto do NLopt e a aceitação física do polidor. São elegíveis os códigos positivos e o código `-4` (roundoff). A publicação dos mols finais exige polimento aprovado em ambos os casos.

O verificador deriva os totais C/H/O/Na e os limites de mols da alimentação original fixada no CTest, com 0,9 mol de água, 0,1 mol de CO₂ e o NaHCO₃ da molalidade esperada. Usa esses valores para comparar a alimentação declarada e recalcular os balanços em aritmética exata a partir dos mols impressos. Testes de mutação confirmaram a rejeição de alimentação, mols e limites duplicados, limites inflados e mols desbalanceados. Os códigos NLopt −1, −2, −3, −5 e 0 foram rejeitados. O código −4 passou com o estado polido validado e foi rejeitado com o polimento marcado como inválido.

Na segunda rodada de revisão, o verificador aceitava um relatório em que os mols `after` foram trocados pelos mols de `energy_reference` (estado com resíduo químico 0,1786), porque os resíduos finais vinham do resumo sem vínculo com os mols polidos. Agora `check_salted_case` exige que o resumo final seja o arredondamento (13 algarismos, tolerância relativa 1e-12) do estado `after`: mols das nove espécies, frações molares recalculadas desses mols, totais de fase, molalidades de H+, HCO3− e CO2 na base de água do estado e pH = −log10(a_H+). O G do resumo deve ser igual a `R*T*G/RT_raw` do estado `after`, com R = 8,314462618 J/(mol K) de `PCSAFT/definitions.hpp`. Assim, o teste de consistência termodinâmica impresso pelo driver, recalculado a partir do estado do resumo, valida os resíduos do mesmo estado cujos balanços e limites o verificador conferiu. O script de regeneração também confere, caso a caso, o G salvo nas métricas contra o resumo e contra `R*T*G/RT_raw` antes de alterar a referência, e recusa a escrita se houver divergência. O commit base gravado em `regenerated.base_commit` deve existir como objeto de commit e ser ancestral do HEAD (`git cat-file -e` e `git merge-base --is-ancestor`); caso contrário a escrita é recusada. A referência atual registra `b64a33f5e68d4a3226af6c0d7c001660223e5ae3` (o valor anterior vinha de um clone externo e não existia neste repositório).

Na revisão independente da terceira rodada, adulterar apenas o G/RT de `after` (+1e-3) e o de `energy_reference` (+2e-3) ainda passava, porque esses G/RT só eram comparados entre si. O verificador agora vincula as energias de três formas. Primeiro, para `before`, `energy_reference` e `after`, recalcula `G/RT − G/RT_raw` a partir das raízes impressas (ρ, Pcalc/P − 1), dos totais de fase e de T e P, com a mesma correção de trabalho de pressão do polidor (kB·NA de `PCSAFT/definitions.hpp`), e exige concordância dentro de 64ε·max(1, gibbs_scale); o maior resíduo nos 29 pontos foi 0,7 % dessa tolerância. Segundo, quando os mols de `energy_reference` são idênticos aos de `before` (sem projeção), exige G/RT, G/RT_raw e gibbs_scale idênticos. Terceiro, quando há projeção, só as quantidades dependentes mudam; por Gibbs–Duhem em cada fase, dG/RT = Σ (μ_i/RT) dn_i, e |μ_i/RT|·n_i é um termo de `gibbs_scale`, logo em primeira ordem |ΔG/RT| ≤ max_i(|Δn_i|/n_i)·gibbs_scale. O limite aceito é o dobro disso (margem para o termo de segunda ordem) mais 64ε·max(1, gibbs_scale). Nos 21 pontos com projeção, a maior razão |ΔG/RT|/limite foi 0,49. O G/RT_raw de `after` continua vinculado ao G do resumo.

As três structs públicas e os pontos de entrada de `water_co2_minG` preservam as declarações anteriores. A variante salina tem structs e pontos de entrada próprios para o total de Na e a referência energética. O objetivo SLSQP e suas restrições compartilham os buffers de mols pré-alocados. Cada fase também reutiliza os buffers de atividades, fugacidade e derivadas. A instrumentação de `operator new` e `operator new[]` registrou 0 alocações em 3.804 chamadas aos callbacks nos 29 pontos, incluindo os dois pontos de Na = 0.

A execução de controle com o binário original concluiu os primeiros 16 pontos e foi interrompida durante o ponto 17 após estagnação prolongada. Os máximos históricos completos (9,5826 e 0,06322) são os da evidência da fase 2. A comparação antes/depois por ponto abaixo usa a reavaliação do SLSQP com a função objetivo corrigida imediatamente antes do Newton e os diagnósticos finais independentes após sua aceitação.

## Resultados

Os 29 pontos de minG e os 29 pontos de Newton foram aprovados. Os dois relatórios desta rodada vieram de árvores preparadas pelo mesmo launcher (`tools/run_example.py`) com as variáveis de ambiente dos CTests. O relatório minG difere do relatório usado na regeneração apenas nas linhas de tempo, e o comparador registrou diferença zero em todos os campos da referência. O hash normalizado muda entre execuções porque a linha `Tempo da minimizacao` não é excluída da normalização; o comparador não usa esse hash como critério. O verificador independente confirma limites de moles, raízes de densidade, energia na alimentação factível e balanços C/H/O/carga/Na.

| Modelo | Solver / estado | Máx. abs(lnQ − lnK) | Máx. abs(ln fL/fV) | Máx. norma das equações Newton |
|---|---|---:|---:|---:|
| DebyeHuckelBorn | SLSQP antes do polimento | 1.041565738e+00 | 2.184859456e-02 | — |
| DebyeHuckelBorn | minG polido (diagnóstico final) | 9.682317170e-10 | 9.662040057e-10 | — |
| DebyeHuckelBorn | Newton (diagnóstico final) | 7.130878998e-09 | 2.888276507e-09 | 7.971749291e-09 |

Máximo abs(ΔpH) = 9.120002531e-10, máximo abs(Δx, Δy) = 9.467000101e-11 considerando todas as nove frações molares. Os dois limites de validação cruzada são 1e-8. O máximo abs(Δm_CO2) foi 5,709e-9 mol/kg_H2O. O máximo ΔG/RT (depois − projeção factível) foi -8.881784197e-15. O máximo ΔG/RT em relação ao ponto bruto SLSQP foi +5.755396160e-13, e no ponto 21 o valor em relação à projeção foi -3.801403636e-13. A projeção desse ponto mudou G/RT em +9.556799796e-13.

Os códigos NLopt brutos foram 3 em 25 pontos, 4 em 4 pontos; todos os pontos foram aceitos pelo Newton (máximo de 3 iterações). A referência energética mudou em 19 pontos ao restaurar os balanços.

A comparação com a referência pré-polimento excedeu as tolerâncias originais em 183 campos. Máximos de diferença absoluta vs legado: pH 1.739383835e+00, m_CO2 6.353856311e-02, x_CO2 1.073180154e-03, y_CO2 8.711013326e-04, G 2.566144258e+01 J. As diferenças refletem a inclusão de Na no Gibbs, a escala do SLSQP e a convergência química e de fases. Após a validação cruzada passar, todos os campos da referência minG foram regenerados dos 29 pontos aceitos, incluindo a telemetria SLSQP (código e avaliações), com as métricas anteriores em `legacy_metrics`. As tolerâncias abs=1e-8/rel=1e-6 e a regra de comparação foram preservadas. O comparador aplicado ao relatório de regeneração apresentou diferença zero em todos os campos.

## pH e composição por ponto

### DebyeHuckelBorn

| Ponto | T (K) | P (bar) | m NaHCO3 (mol/kg) | pH minG | pH Newton | abs(ΔpH) | max abs(Δx,Δy) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 308.3 | 10.0 | 0 | 3.504283459389 | 3.504283459326 | 6.300027167e-11 | 4.000133558e-13 |
| 2 | 308.3 | 10.0 | 0.01 | 4.967928775057 | 4.967928775067 | 1.000000083e-11 | 8.759997935e-13 |
| 3 | 308.3 | 10.0 | 0.1 | 5.888915071505 | 5.888915071078 | 4.269997689e-10 | 5.999978292e-12 |
| 4 | 308.3 | 10.0 | 1 | 6.764750463159 | 6.764750463156 | 3.000266702e-12 | 1.100008973e-12 |
| 5 | 308.3 | 43.2 | 0.01 | 4.394769386526 | 4.394769386515 | 1.100008973e-11 | 9.999778783e-13 |
| 6 | 308.3 | 43.2 | 0.1 | 5.313964298178 | 5.313964298000 | 1.779998371e-10 | 3.799998510e-12 |
| 7 | 308.3 | 43.2 | 1 | 6.189192898059 | 6.189192898971 | 9.120002531e-10 | 3.747000279e-11 |
| 8 | 308.3 | 153.5 | 0 | 3.084347785042 | 3.084347784711 | 3.310001162e-10 | 5.800027125e-12 |
| 9 | 308.3 | 153.5 | 0.01 | 4.164699610298 | 4.164699610311 | 1.299937935e-11 | 1.120004089e-11 |
| 10 | 308.3 | 153.5 | 0.1 | 5.082187417388 | 5.082187417282 | 1.059996535e-10 | 1.218000006e-11 |
| 11 | 308.3 | 153.5 | 1 | 5.956073148804 | 5.956073149107 | 3.029994033e-10 | 9.467000101e-11 |
| 12 | 323.0 | 10.0 | 0.01 | 5.032152210303 | 5.032152210303 | 0.000000000e+00 | 1.699973495e-12 |
| 13 | 323.0 | 10.0 | 0.1 | 5.950930140811 | 5.950930140856 | 4.500044781e-11 | 1.500022329e-12 |
| 14 | 323.0 | 10.0 | 1 | 6.822211789525 | 6.822211789737 | 2.119993070e-10 | 1.010003192e-11 |
| 15 | 323.0 | 43.2 | 0.01 | 4.448726079305 | 4.448726079316 | 1.100008973e-11 | 1.800004590e-12 |
| 16 | 323.0 | 43.2 | 0.1 | 5.365985729811 | 5.365985729676 | 1.350004553e-10 | 3.899991441e-12 |
| 17 | 323.0 | 43.2 | 1 | 6.237537578713 | 6.237537578706 | 6.999734126e-12 | 2.700010354e-13 |
| 18 | 323.0 | 153.5 | 0.01 | 4.154729456213 | 4.154729456301 | 8.799982965e-11 | 1.359989898e-11 |
| 19 | 323.0 | 153.5 | 0.1 | 5.069913600151 | 5.069913600236 | 8.500045112e-11 | 1.553000090e-11 |
| 20 | 323.0 | 153.5 | 1 | 5.939967271382 | 5.939967271434 | 5.200018194e-11 | 1.200006761e-11 |
| 21 | 353.0 | 10.0 | 0.01 | 5.229126475588 | 5.229126475551 | 3.699973661e-11 | 7.999996499e-12 |
| 22 | 353.0 | 10.0 | 0.1 | 6.141839541481 | 6.141839541695 | 2.140003730e-10 | 2.534999988e-11 |
| 23 | 353.0 | 10.0 | 1 | 7.000756518818 | 7.000756518774 | 4.400035891e-11 | 3.800071369e-12 |
| 24 | 353.0 | 43.2 | 0.01 | 4.618218197340 | 4.618218197430 | 9.000000745e-11 | 2.600031301e-12 |
| 25 | 353.0 | 43.2 | 0.1 | 5.530089360397 | 5.530089360215 | 1.819993045e-10 | 5.800027125e-12 |
| 26 | 353.0 | 43.2 | 1 | 6.391772063385 | 6.391772063575 | 1.900000157e-10 | 8.499978499e-12 |
| 27 | 353.0 | 153.5 | 0.01 | 4.230112632383 | 4.230112632332 | 5.100009304e-11 | 5.050000348e-12 |
| 28 | 353.0 | 153.5 | 0.1 | 5.139807144597 | 5.139807144634 | 3.699973661e-11 | 9.500067399e-12 |
| 29 | 353.0 | 153.5 | 1 | 6.000297520037 | 6.000297519969 | 6.799982799e-11 | 3.600009180e-12 |
Máximo abs(ΔpH) = 9.120002531e-10 (ponto 7).
Máximo abs(Δx, Δy) = 9.467000101e-11 (ponto 11).

## Resíduos antes/depois por ponto

| Ponto | max químico antes | max fase antes | max químico final | max fase final | ΔG/RT (factível) | NLopt bruto | Iter. Newton |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1.785827934e-01 | 7.322660679e-04 | 6.478018122e-11 | 5.660005797e-11 | -9.899281395e-10 | 3 | 2 |
| 2 | 2.228430564e-01 | 1.084983858e-03 | 9.927347833e-11 | 9.858336369e-11 | -2.008183841e-09 | 4 | 2 |
| 3 | 1.421658537e-03 | 2.868601743e-04 | 9.682317170e-10 | 9.623111197e-10 | -1.438547059e-10 | 3 | 2 |
| 4 | 4.175567636e-03 | 1.220681418e-05 | 5.356781685e-11 | 5.987299545e-11 | -3.321787290e-13 | 3 | 1 |
| 5 | 4.759542726e-02 | 4.290085063e-03 | 2.912869945e-11 | 2.994227088e-11 | -1.455057950e-07 | 4 | 2 |
| 6 | 3.389050247e-01 | 2.184859456e-02 | 2.692353007e-10 | 2.566258317e-10 | -4.485313720e-08 | 3 | 2 |
| 7 | 3.939834843e-01 | 1.959017985e-06 | 1.697841867e-11 | 1.640287906e-11 | -8.933564999e-11 | 3 | 2 |
| 8 | 1.041565738e+00 | 1.492556736e-03 | 3.937792314e-10 | 1.743721834e-10 | -2.139233581e-07 | 3 | 2 |
| 9 | 2.058403153e-01 | 1.475890690e-03 | 3.295212991e-10 | 1.736842892e-10 | -3.553723982e-08 | 3 | 2 |
| 10 | 4.222993597e-01 | 1.939350348e-04 | 3.154738693e-10 | 1.604957278e-10 | -2.875903959e-09 | 3 | 2 |
| 11 | 1.141371395e-01 | 1.477061558e-06 | 1.279687467e-11 | 1.361675217e-10 | -2.909672503e-12 | 3 | 2 |
| 12 | 4.886748454e-01 | 6.346724066e-04 | 1.185433973e-10 | 1.212399070e-10 | -3.106853441e-09 | 3 | 2 |
| 13 | 2.543084458e-02 | 2.614333036e-04 | 1.163442676e-10 | 1.135379568e-10 | -1.027560259e-10 | 3 | 2 |
| 14 | 4.260306802e-01 | 2.407507438e-08 | 6.038902711e-11 | 6.282974141e-11 | -2.608153693e-10 | 3 | 2 |
| 15 | 3.004784105e-01 | 2.156361180e-03 | 3.725730835e-11 | 3.643485513e-11 | -3.152083927e-09 | 4 | 2 |
| 16 | 3.687784966e-01 | 6.976860925e-04 | 3.048192809e-10 | 2.970246271e-10 | -2.999615667e-09 | 3 | 2 |
| 17 | 5.353761123e-03 | 4.154285099e-06 | 2.392752663e-11 | 2.138023092e-11 | -7.727152251e-14 | 3 | 1 |
| 18 | 6.276915248e-02 | 5.013650680e-04 | 3.181419572e-10 | 8.066924906e-10 | -5.319141572e-09 | 3 | 2 |
| 19 | 3.850165281e-01 | 9.138471520e-03 | 1.668887251e-10 | 9.662040057e-10 | -2.076846979e-07 | 3 | 2 |
| 20 | 1.450124517e-03 | 4.293599631e-08 | 3.327009779e-10 | 7.530260859e-10 | -8.881784197e-15 | 3 | 1 |
| 21 | 8.532994149e-03 | 1.671911575e-05 | 1.568238872e-10 | 1.561328844e-10 | -3.801403636e-13 | 4 | 2 |
| 22 | 4.497061564e-02 | 2.368822484e-04 | 5.004565651e-10 | 4.974070045e-10 | -7.553602188e-11 | 3 | 2 |
| 23 | 1.238700422e-02 | 8.362628154e-06 | 8.022382758e-11 | 7.667466662e-11 | -6.270539643e-13 | 3 | 1 |
| 24 | 1.937147728e-01 | 5.356583350e-04 | 4.671107945e-11 | 4.570743783e-11 | -4.940858389e-09 | 3 | 2 |
| 25 | 1.232573489e-01 | 3.144373810e-04 | 4.091518235e-10 | 3.995603848e-10 | -4.441425006e-10 | 3 | 2 |
| 26 | 8.098424137e-04 | 6.286532575e-08 | 2.731326276e-11 | 2.662048360e-11 | -9.769962617e-15 | 3 | 1 |
| 27 | 1.242904911e-02 | 1.884750250e-03 | 2.905515828e-10 | 3.254641001e-10 | -4.265165021e-08 | 3 | 2 |
| 28 | 2.997899287e-01 | 6.449813566e-03 | 8.766321002e-11 | 6.658718021e-10 | -5.121835231e-07 | 3 | 3 |
| 29 | 9.916366184e-04 | 2.953612785e-07 | 3.130544712e-10 | 2.399822563e-10 | -2.753353101e-14 | 3 | 1 |

## Reprodução

Use os caminhos absolutos da sua cópia e build. Os executáveis leem os JSONs e bancos originais no diretório preparado pelo launcher de testes.

```sh
SRC="<SRC>"
BUILD="<BUILD>"
cd "$SRC"
cmake -S "$SRC" -B "$BUILD" -DCMAKE_BUILD_TYPE=Release
cmake --build "$BUILD" --parallel
mkdir -p "$BUILD/crossval"

run_case() {
    case_name="$1"
    report_path="$2"
    CASE_START=0 CASE_COUNT=29 Z_CO2_OVERALL=0.1 USE_NUMERICAL_JACOBIAN=0 \
        COMPARE_JACOBIANS=0 ENABLE_THERMO_DEBUG=0 \
        python3 -B tools/run_staged_test.py \
        "examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/$case_name/main.cpp" -- \
        sh -c 'report=$1; shift; "$@" && cp otimizacao_*.txt "$report"' \
        sh "$report_path" "$BUILD/$case_name"
}

run_case water_co2_NaHCO3_minG "$BUILD/crossval/"
run_case water_co2_NaHCO3 "$BUILD/crossval/newton.txt"
python3 -B tests/regenerate_water_co2_NaHCO3_minG.py \
    "$BUILD"/crossval/otimizacao_*.txt "$BUILD/crossval/newton.txt" --date 2026-12-20
python3 -B tests/check_water_co2_NaHCO3_minG_tamper.py "$BUILD"/crossval/otimizacao_*.txt
```

Para regenerar a referência, acrescente `--regenerate` ao comando de validação. A escrita só ocorre após a aprovação dos 29 pares e dos diagnósticos físicos. Atualize o SHA-256 da referência com `python3 -B tools/update_source_hash.py tests/references/water_co2_NaHCO3_minG.current.json "Regenerate after same-model reactive polish cross-validation."`.

Para preservar a origem do relatório no JSON, execute a regeneração com o nome original `otimizacao_*.txt`. A regeneração atualiza `source`, `normalized_log_sha256` e `commands`. Os metadados originais estão em `legacy_report`.

```sh
ctest --test-dir "$BUILD" -R 'water_co2|polish|gibbs|pabsch' --output-on-failure
python3 -B tests/check_diagnostic.py --check-sources
python3 -B tests/check_ci_partitions.py "$BUILD"
```

## Testes adversariais

O script `tests/check_water_co2_NaHCO3_minG_tamper.py <relatório minG>` aplica mutações ao primeiro ponto em que o estado `after` difere de `energy_reference` e exige que o mesmo verificador do CTest (`check_water_co2.parse_report`) rejeite cada uma. Também chama a função de regeneração com a referência redirecionada para um arquivo temporário e exige recusa sem escrita, além de conferir que o SHA-256 da referência salva não mudou. Resultado no relatório desta rodada:

| Mutação (ponto 1, salvo indicação) | Resultado |
|---|---|
| Relatório original | aceito |
| Mols `after` substituídos pelos de `energy_reference` | rejeitado: mols de H2O(L) do resumo não correspondem ao estado polido |
| G do resumo = 123456789 J | rejeitado: G do resumo difere de `R*T*G/RT_raw` (−19799,43 J) |
| Alimentação, mols e limites duplicados | rejeitado: alimentação declarada difere da alimentação original |
| G/RT de `after` +1e-3 e de `energy_reference` +2e-3 | rejeitado: G/RT de `energy_reference` difere de G/RT_raw + correção de pressão |
| G/RT e G/RT_raw de `after` +1e-3 e de `energy_reference` +2e-3 | rejeitado: referência energética deslocou 2e-3, acima do limite da projeção (1,7e-6) |
| G/RT e G/RT_raw de `energy_reference` +2e-3 (referência projetada) | rejeitado: mesmo motivo |
| G/RT e G/RT_raw de `energy_reference` +1e-12 no ponto 5 (referência copiada, sem projeção) | rejeitado: energia diferente da do estado SLSQP copiado |
| Status NLopt −1 | rejeitado: status NLopt sem sucesso |
| Status NLopt 0 | rejeitado: status NLopt sem sucesso |
| Status NLopt −4 com polimento `no_progress` | rejeitado: status do polimento |
| Status NLopt −4 com polimento validado | aceito |
| Regeneração com G do resumo adulterado | recusada, nenhum arquivo escrito |
| Regeneração com G das métricas adulterado | recusada, nenhum arquivo escrito |

Com o verificador e o script de regeneração da rodada anterior, as duas primeiras mutações foram aceitas e a regeneração com G adulterado prosseguiu até a etapa de escrita, o que reproduz os achados da revisão.

## Verificação do build e testes

A compilação Release usou `-O3 -DNDEBUG -Wall -Wextra -Wpedantic`. Os alvos `water_co2_NaHCO3_minG`, `water_co2_minG` e `water_co2_NaHCO3`, com as bibliotecas `pcsaft` e `equilibrium`, foram compilados em diretórios limpos a partir do HEAD e da árvore modificada. A comparação por arquivo e mensagem registrou 652 warnings em ambos, nenhum novo e nenhum removido. As alterações em C++ desta rodada são apenas comentários.

A validação das fontes (`tests/check_diagnostic.py --check-sources`) foi aprovada com o manifesto atualizado.

Após as correções da revisão independente (comentários em `main.cpp` e a constante nomeada `salted_tolerance` em `reactive_gibbs_polish.cpp`), a recompilação Release produziu executáveis `water_co2_NaHCO3_minG` e `water_co2_minG` byte a byte idênticos aos usados no CTest completo, sem novos warnings. Com o verificador reforçado, `ctest -R 'water_co2_NaHCO3_minG|polish'` passou 5/5 (log anexado ao mesmo arquivo).

### CTests selecionados

Os 41 testes do filtro `water_co2|polish|gibbs|pabsch` passaram (41/41) numa única execução `ctest -j 2` no build Release desta rodada, em 3286 s, incluindo `water_co2_NaHCO3_minG`, `water_co2_NaHCO3_minG_polish_jacobian`, `water_co2`, `water_co2_minG`, os demais testes de polimento e as oito séries Gibbs integradas e oito históricas. [Log](ctest-water-co2-NaHCO3-minG.txt). O log da rodada anterior com as séries Gibbs integradas e históricas após a correção da dispersão continua em [ctest-gibbs-after-association-fix.txt](ctest-gibbs-after-association-fix.txt).
