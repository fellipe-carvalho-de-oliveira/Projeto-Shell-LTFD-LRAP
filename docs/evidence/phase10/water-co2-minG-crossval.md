# Validação cruzada de water_co2_minG com o mesmo modelo iônico

Execução de 2026-12-20 sobre `50e23f6701af0af30afcd20a84001bdd60a3d489` (mesmo conteúdo de `3fe65b9`), com a seleção do modelo iônico adicionada aos dois drivers. Build Release (`-O3`, GCC, NLopt 2.7.1 bundled). Os 37 pares T/P coincidem nas duas implementações. Ambas usam 0,9 mol de H₂O e 0,1 mol de CO₂, equivalentes a 0,1 mol de C, 1,8 mol de H e 1,1 mol de O. Os JSONs das reações diferem apenas nos metadados. A EOS, os estados padrão e as relações de equilíbrio usam as mesmas entradas.

O formato `--ionic-model=DebyeHuckelOnly` ou `--ionic-model=DebyeHuckelBorn` seleciona o modelo da fase líquida reativa. Os padrões são DebyeHuckelOnly para minG e DebyeHuckelBorn para Newton. O relatório identifica o modelo efetivo. A validação usou o solver de Newton das equações de equilíbrio e o solver minG com polimento reativo pós-SLSQP (Jacobiano analítico), com suas políticas de convergência existentes.

## Resultados

Os quatro processos terminaram com código zero. O verificador independente `check_water_co2_minG_polish.py` aceitou 37/37 pontos em cada execução minG, incluindo os limites das quantidades molares, energia, raízes de densidade e balanços de C/H/O/carga. O script `regenerate_water_co2_minG.py` verificou o modelo, a alimentação, a ordem, a convergência e os resíduos de equilíbrio para os quatro relatórios, com T/P idênticos aos da referência antiga.

| Modelo | Solver | Máx. `abs(lnQ − lnK)` (diagnóstico final) | Máx. `abs(ln fL/fV)` (diagnóstico final) | Máx. norma das equações Newton |
|---|---|---:|---:|---:|
| DebyeHuckelOnly | minG | 3,296367623e-9 | 3,124774217e-9 | — |
| DebyeHuckelOnly | Newton | 5,364327649e-9 | 1,793583948e-9 | 6,763411631e-9 |
| DebyeHuckelBorn | minG | 9,474767637e-9 | 5,530050196e-9 | — |
| DebyeHuckelBorn | Newton | 1,522206361e-9 | 4,813389687e-10 | 1,782142588e-9 |

| Modelo | Máximo químico do polidor | Máximo de fase do polidor | Máx. ΔG/RT (depois − antes) | Máx. `abs(ΔpH)` minG − Newton | Ponto |
|---|---:|---:|---:|---:|---:|
| DebyeHuckelOnly | 3,302183416e-9 | 6,323469526e-11 | +6,217248938e-15 | 1,003899985e-8 | 3 |
| DebyeHuckelBorn | 9,473620111e-9 | 5,824966287e-9 | +5,329070518e-15 | 2,047999992e-9 | 29 |

Todos os 74 pares de pH passaram pelo limite absoluto de `1e-6` para a validação cruzada. A mudança de modelo elevou o pH dos 37 pontos em ambos os solvers. Em minG, pH(Born) − pH(Only) variou de 8,386858600e-5 a 2,303932696e-3 (máximo no ponto 7). Em Newton, o intervalo foi de 8,386857900e-5 a 2,303932410e-3. A concordância com o mesmo modelo confirma a origem da diferença sistemática entre os resultados padrão dos dois drivers.

O comparador original acusou 20 diferenças de pH com a referência pré-polimento minG, com máximo de 1,025271866e-2 no ponto 12. Após a validação cruzada, a referência foi regenerada exclusivamente com os pH finais de `water_co2_minG` no modelo padrão. Os valores anteriores estão em `legacy_metrics`, os metadados e as tolerâncias originais foram preservados, e `regenerated` registra data, commit, comando, modelo, fonte, hash normalizado do novo relatório e máximos da validação cruzada. O comparador original aplicado ao relatório que gerou a referência apresentou diferença zero em todos os campos. Os demais JSONs de referência permanecem intactos.

## pH por ponto

### DebyeHuckelOnly

| Ponto | T (K) | P (bar) | pH minG | pH Newton | abs(ΔpH) |
|---:|---:|---:|---:|---:|---:|
| 1 | 308.3 | 3.8 | 3.712938575613 | 3.712938575579 | 3.399991400e-11 |
| 2 | 308.3 | 6.1 | 3.610060717625 | 3.610060717599 | 2.600009097e-11 |
| 3 | 308.3 | 9.7 | 3.510434303239 | 3.510434313278 | 1.003899985e-08 |
| 4 | 308.3 | 24.3 | 3.318531816424 | 3.318531816417 | 7.000178215e-12 |
| 5 | 308.3 | 62.3 | 3.144419199245 | 3.144419199216 | 2.899991358e-11 |
| 6 | 308.3 | 92.8 | 3.108914585208 | 3.108914585286 | 7.800027291e-11 |
| 7 | 308.3 | 153.8 | 3.081917763554 | 3.081917763779 | 2.250000186e-10 |
| 8 | 323.0 | 3.8 | 3.748854350010 | 3.748854349977 | 3.299982509e-11 |
| 9 | 323.0 | 6.1 | 3.644516065757 | 3.644516065733 | 2.400035726e-11 |
| 10 | 323.0 | 9.8 | 3.541761156171 | 3.541761156155 | 1.599964605e-11 |
| 11 | 323.0 | 24.3 | 3.350846285224 | 3.350846287261 | 2.036999902e-09 |
| 12 | 323.0 | 62.3 | 3.172270403622 | 3.172270404334 | 7.120002365e-10 |
| 13 | 323.0 | 92.8 | 3.116241900225 | 3.116241900305 | 8.000000662e-11 |
| 14 | 323.0 | 153.6 | 3.079640354359 | 3.079640354389 | 3.000000248e-11 |
| 15 | 343.0 | 3.8 | 3.818705144425 | 3.818705144388 | 3.700018070e-11 |
| 16 | 343.0 | 6.1 | 3.709843812079 | 3.709843812049 | 3.000000248e-11 |
| 17 | 343.0 | 9.9 | 3.602039134105 | 3.602039134647 | 5.420002225e-10 |
| 18 | 343.0 | 24.3 | 3.409866371998 | 3.409866373254 | 1.256000193e-09 |
| 19 | 343.0 | 62.2 | 3.225663687598 | 3.225663687593 | 5.000000414e-12 |
| 20 | 343.0 | 92.8 | 3.160157625318 | 3.160157625786 | 4.679998611e-10 |
| 21 | 343.0 | 153.9 | 3.101743752363 | 3.101743752362 | 9.996448114e-13 |
| 22 | 368.1 | 6.0 | 3.827712460015 | 3.827712459982 | 3.299982509e-11 |
| 23 | 368.1 | 10.0 | 3.704433744100 | 3.704433744076 | 2.400035726e-11 |
| 24 | 368.1 | 24.2 | 3.506461793998 | 3.506461794379 | 3.810001203e-10 |
| 25 | 368.1 | 63.6 | 3.308763981846 | 3.308763981835 | 1.100008973e-11 |
| 26 | 368.1 | 93.0 | 3.239929783974 | 3.239929783968 | 6.000089314e-12 |
| 27 | 368.1 | 154.1 | 3.163504505394 | 3.163504505320 | 7.399991730e-11 |
| 28 | 398.3 | 10.0 | 3.875893016869 | 3.875893016846 | 2.299982427e-11 |
| 29 | 398.3 | 24.4 | 3.649510995484 | 3.649510995473 | 1.100008973e-11 |
| 30 | 398.3 | 62.9 | 3.440953334231 | 3.440953334225 | 6.000089314e-12 |
| 31 | 398.3 | 93.6 | 3.361498792284 | 3.361498800614 | 8.330000245e-09 |
| 32 | 398.3 | 153.6 | 3.272101789491 | 3.272101789425 | 6.599965019e-11 |
| 33 | 423.2 | 10.0 | 4.083799089962 | 4.083799089931 | 3.099920320e-11 |
| 34 | 423.2 | 24.4 | 3.795824111807 | 3.795824111798 | 9.000356016e-12 |
| 35 | 423.2 | 62.9 | 3.566104060495 | 3.566104060490 | 5.000000414e-12 |
| 36 | 423.2 | 93.6 | 3.479894116412 | 3.479894117447 | 1.035000086e-09 |
| 37 | 423.2 | 153.7 | 3.380127648963 | 3.380127648898 | 6.500000538e-11 |

Máximo |ΔpH| = 1.003899985e-08 (ponto 3).

### DebyeHuckelBorn

| Ponto | T (K) | P (bar) | pH minG | pH Newton | abs(ΔpH) |
|---:|---:|---:|---:|---:|---:|
| 1 | 308.3 | 3.8 | 3.713072391670 | 3.713072391631 | 3.899991441e-11 |
| 2 | 308.3 | 6.1 | 3.610275783444 | 3.610275783422 | 2.200017946e-11 |
| 3 | 308.3 | 9.7 | 3.510775172561 | 3.510775174446 | 1.885000156e-09 |
| 4 | 308.3 | 24.3 | 3.319362402434 | 3.319362402529 | 9.500000786e-11 |
| 5 | 308.3 | 62.3 | 3.146279995645 | 3.146279995792 | 1.469997457e-10 |
| 6 | 308.3 | 92.8 | 3.111064291904 | 3.111064291981 | 7.700018401e-11 |
| 7 | 308.3 | 153.8 | 3.084221696250 | 3.084221696189 | 6.100009387e-11 |
| 8 | 323.0 | 3.8 | 3.748962653356 | 3.748962653311 | 4.500000372e-11 |
| 9 | 323.0 | 6.1 | 3.644691196919 | 3.644691196894 | 2.500000207e-11 |
| 10 | 323.0 | 9.8 | 3.542042512514 | 3.542042512496 | 1.799982385e-11 |
| 11 | 323.0 | 24.3 | 3.351526910129 | 3.351526910122 | 6.999734126e-12 |
| 12 | 323.0 | 62.3 | 3.173822852634 | 3.173822852629 | 5.000000414e-12 |
| 13 | 323.0 | 92.8 | 3.118229472420 | 3.118229472278 | 1.419997453e-10 |
| 14 | 323.0 | 153.6 | 3.081884262912 | 3.081884262943 | 3.100009138e-11 |
| 15 | 343.0 | 3.8 | 3.818789013011 | 3.818789012967 | 4.399991482e-11 |
| 16 | 343.0 | 6.1 | 3.709982182578 | 3.709982182548 | 3.000000248e-11 |
| 17 | 343.0 | 9.9 | 3.602266464358 | 3.602266464341 | 1.699973495e-11 |
| 18 | 343.0 | 24.3 | 3.410417745102 | 3.410417745610 | 5.080003085e-10 |
| 19 | 343.0 | 62.2 | 3.226948195796 | 3.226948195791 | 5.000000414e-12 |
| 20 | 343.0 | 92.8 | 3.161877246224 | 3.161877246217 | 6.999734126e-12 |
| 21 | 343.0 | 153.9 | 3.103908220889 | 3.103908220948 | 5.899991606e-11 |
| 22 | 368.1 | 6.0 | 3.827815713176 | 3.827815713135 | 4.099964812e-11 |
| 23 | 368.1 | 10.0 | 3.704615662068 | 3.704615662046 | 2.200017946e-11 |
| 24 | 368.1 | 24.2 | 3.506913396298 | 3.506913396676 | 3.779998536e-10 |
| 25 | 368.1 | 63.6 | 3.309875504818 | 3.309875504806 | 1.200017863e-11 |
| 26 | 368.1 | 93.0 | 3.241437379211 | 3.241437379207 | 3.999911513e-12 |
| 27 | 368.1 | 154.1 | 3.165568662608 | 3.165568662537 | 7.100009469e-11 |
| 28 | 398.3 | 10.0 | 3.876027994903 | 3.876027994878 | 2.500000207e-11 |
| 29 | 398.3 | 24.4 | 3.649891336339 | 3.649891338387 | 2.047999992e-09 |
| 30 | 398.3 | 62.9 | 3.441929293875 | 3.441929293868 | 6.999734126e-12 |
| 31 | 398.3 | 93.6 | 3.362881073290 | 3.362881075210 | 1.919999715e-09 |
| 32 | 398.3 | 153.6 | 3.274100391130 | 3.274100391065 | 6.500000538e-11 |
| 33 | 423.2 | 10.0 | 4.083886942416 | 4.083886942379 | 3.699973661e-11 |
| 34 | 423.2 | 24.4 | 3.796151656297 | 3.796151656284 | 1.299982344e-11 |
| 35 | 423.2 | 62.9 | 3.567023845306 | 3.567023845300 | 6.000089314e-12 |
| 36 | 423.2 | 93.6 | 3.481231842387 | 3.481231842354 | 3.299982509e-11 |
| 37 | 423.2 | 153.7 | 3.382141627333 | 3.382141627610 | 2.769997565e-10 |

Máximo |ΔpH| = 2.047999992e-09 (ponto 29).

## Reprodução

Use `SRC` e `BUILD` com os caminhos absolutos da cópia do projeto e do build. Os relatórios são gravados depois de cada execução em uma árvore isolada com as entradas originais, por meio do launcher de testes existente.

```sh
SRC="<SRC>"
BUILD="<BUILD>"
cd "$SRC"
cmake -S "$SRC" -B "$BUILD" -DCMAKE_BUILD_TYPE=Release
cmake --build "$BUILD" --parallel --target water_co2 water_co2_minG reactive_gibbs_polish_allocations gibbs_mg_cl2
mkdir -p "$BUILD/crossval"

run_case() {
    case_name="$1"
    report_path="$2"
    shift 2
    python3 -B tools/run_staged_test.py \
        "examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/$case_name/main.cpp" -- \
        sh -c 'report=$1; shift; "$@" && cp otimizacao_*.txt "$report"' \
        sh "$report_path" "$BUILD/$case_name" "$@"
}

run_case water_co2_minG "$BUILD/crossval/ming-only.txt"
run_case water_co2 "$BUILD/crossval/newton-only.txt" --ionic-model=DebyeHuckelOnly
run_case water_co2_minG "$BUILD/crossval/ming-born.txt" --ionic-model=DebyeHuckelBorn
run_case water_co2 "$BUILD/crossval/newton-born.txt"

python3 -B tests/check_water_co2_minG_polish.py "$BUILD/crossval/ming-only.txt"
python3 -B tests/check_water_co2_minG_polish.py "$BUILD/crossval/ming-born.txt"
python3 -B tests/regenerate_water_co2_minG.py \
    "$BUILD/crossval/ming-only.txt" "$BUILD/crossval/newton-only.txt" \
    "$BUILD/crossval/ming-born.txt" "$BUILD/crossval/newton-born.txt" --date 2026-12-20
```

Para regenerar a referência, acrescente `--regenerate` ao último comando. A escrita ocorre somente depois da aprovação de todos os relatórios. Se repetir a regeneração, atualize o hash com `python3 -B tools/update_source_hash.py tests/references/water_co2_minG.current.json "Regenerate pH after same-model cross-validation."`. Os relatórios efetivos e os resultados da validação local estão em `<BUILD>/crossval/` (`ming-only.txt`, `newton-only.txt`, `ming-born.txt`, `newton-born.txt`, `cross-validation.log`, `regeneration.log` e logs CTest). O relatório default Born desta rodada foi conservado durante a execução de seu CTest.

```sh
ctest --test-dir "$BUILD" --output-on-failure -R '^water_co2_minG$|^water_co2$|polish'
python3 -B tests/check_diagnostic.py --check-sources
```

## Verificação do build e testes

A comparação dos warnings dos dois drivers com os arquivos do commit-base, usando as mesmas flags de compilação, encontrou zero novos avisos. Os warnings preexistentes continuam registrados no log de build. O script de validação rejeitou um relatório incompleto com `--regenerate` e o SHA-256 da referência antiga permaneceu idêntico.

Os CTests foram executados em grupos para preservar o relatório Newton e condicionar a execução minG ao resultado da validação cruzada.

| Teste | Resultado | Tempo (s) |
|---|---|---:|
| `water_co2` | Passed | 1475,80 |
| `water_co2_minG` | Passed | 290,38 |
| `reactive_gibbs_polish_jacobian` | Passed | 47,40 |
| `reactive_gibbs_polish_allocations` | Passed | 0,17 |
| `gibbs_polish_jacobian` | Passed | 0,54 |

Os cinco CTests selecionados passaram. A segunda execução de minG (`ming-ctest.txt`) reproduziu os 37 pH regenerados exatamente, com os mesmos máximos químicos e de fase e 37/37 pontos aprovados pelo verificador físico. Newton no modelo padrão reproduziu a referência original com máximo |ΔpH| = 5,369399991e-8 e máxima diferença de norma = 7,227212358e-9. O verificador de fontes confirmou 177 entradas, os 133 arquivos candidatos originais e os 162 blobs do NLopt. A partição do CTest também passou.
