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


## Experimentos A/B e avaliação independente do estado final — 2026-12-02

### Critério de parada de substituição sucessiva

[Actions 46966282157](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46966282157), commit 50b617d: as duas variantes foram compiladas e executadas com os critérios históricos inalterados, apenas em checkout descartável. Os seis casos de substituição sucessiva somam 127 pontos, e não 164 (164 inclui os 37 pontos KCl do método distinto). O teste temporário mede as três mudanças no ponto de saída com 17 dígitos. O controle declarado convergente violou a condição completa em oito pontos. O candidato altera apenas fabs(dy0) para fabs(dy0)<tol.

| Sistema | Pontos | Violações legado | Pontos com violação | Maior mudança/tol legado | Maior mudança/tol corrigido | Violações corrigido |
| --- | ---: | ---: | --- | ---: | ---: | ---: |
| MgCl2 | 4 | 4 | 1–4 | 9.707513 | 0.246331 | 0 |
| CaCl2 | 8 | 3 | 2, 4, 5 | 135.762929 | 0.999201 | 0 |
| NaNO3 | 24 | 0 | — | 0.998737 | 0.998737 | 0 |
| KNO3 | 3 | 0 | — | 0.374538 | 0.374538 | 0 |
| Mg(NO3)2 | 8 | 0 | — | 0.874118 | 0.874118 | 0 |
| NaHCO3 | 80 | 1 | 53 | 2.449794 | 0.775719 | 0 |
| Total | 127 | 8 | | | | 0 |

Controle 3/6 testes aprovados; candidato 6/6, incluindo as 762 frações históricas dentro das tolerâncias originais. Nenhum aumento dos limites de iteração. Máximo real de avaliações por caso (legado/corrigido): MgCl2 17/23, CaCl2 23/33, NaNO3 19/19, KNO3 10/10, Mg(NO3)2 11/11, NaHCO3 8/8.

### Verificação das fugacidades a partir das composições finais

[Actions 46967896634](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46967896634), commit 9b72941: 211 pontos por backend, com cópias de x, y e parâmetros e nova avaliação dos coeficientes de fugacidade PC-SAFT, sem usar K da iteração anterior. Resíduo por espécie volátil r_i=ln(x_i)+ln(phi_i^L)-ln(y_i)-ln(phi_i^V). Ambos os backends retornaram raízes e valores finitos em todos os pontos. A verificação usa a mesma EOS e seleção de raízes; não é validação independente da EOS ou da estabilidade global. O flag de densidade confirma existência de raiz, não precisão de pressão. Não existe critério histórico próprio para esses resíduos; magnitudes relatadas separadamente.

| Sistema | Máximo abs(r_i) legado | Máximo abs(r_i) corrigido |
| --- | ---: | ---: |
| NaCl | 7.03167975235619e-11 | 7.03167975235619e-11 |
| KCl | 7.296111631527324e-11 | 7.296111631527324e-11 |
| MgCl2 | 1.2212453270876722e-13 | 1.982303210468217e-13 |
| CaCl2 | 2.5437429940211587e-12 | 9.756639940405876e-13 |
| NaNO3 | 3.3913249986028404e-10 | 3.3913249986028404e-10 |
| KNO3 | 4.901952975477908e-11 | 4.901952975477908e-11 |
| Mg(NO3)2 | 1.5789614841305033e-10 | 1.5789614841305033e-10 |
| NaHCO3 | 3.50645890642709e-7 | 1.0945357037384085e-8 |

Máximos absolutos de normalização 2.220446049250313e-16, de equação de molalidade 2.7755575615628914e-17. Ambos jobs 6/8 nos comparadores históricos (NaCl/KCl reprovados pelo critério quadrático). O job de auditoria de fugacidade não reaplica a medição de dx/dy do primeiro experimento; portanto não confundir seu 6/8 com a aprovação do controle na condição completa. A correção reduziu o máximo de NaHCO3 em cerca de 32 vezes; MgCl2 apresenta aumento pequeno de resíduo absoluto, que não é prova de degradação significativa. Não promover ciência por comparação apenas de norma de passo.

### Outros dois executáveis Pabsch

[Actions 46968427800](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46968427800), commit a0c1609: ambos jobs 2/2 aprovados. Varredura de pressão NaCl (20 pontos, 400 K, 5 mol/kg): os 40 valores históricos foram reproduzidos exatamente em ambas as variantes. Máximo de abs(ln fL/fV) 2.471452775765215e-8 no legado e 6.226046789237216e-9 no corrigido, cerca de quatro vezes menor. Normalização e molalidades em precisão de máquina. O flash binário (18 pontos) reproduziu exatamente os xCO2 históricos, com 18/18 estados finitos, beta físico, índices de iteração externa de 7 a 13 (limite 50), máximo de abs(ln fL/fV) 1.963009621519518e-8 e máximo de balanço material 3.188994901481834e-11. Não há referência histórica de beta, status ou tolerância própria de isofugacidade; a nova evidência não inventa baseline histórico. A rotina binária usa tolerância de mudança 1e-9, mas o resíduo de fugacidade não é a mesma grandeza.

Total da família Pabsch auditada no estado final: 249 pontos por variante (211 salinos, 20 de varredura e 18 binários), 8/10 comparadores históricos aprovados, duas reprovações reais NaCl/KCl. Os fontes importados permanecem intactos. O experimento de parada está aprovado para os seis casos; sua promoção e os critérios físicos definitivos aguardam decisão de mudança numérica.

### Investigação separada NaCl/KCl

O método equilibrium_H2O_otherVolatileComponent_and_electrolytes3 usa deslocamento de Newton escalar e atualização de K de ambas fases. NaCl: 8/47 pontos violam err2<=1e-28, máximo 3.00604e-22, limite 100 avaliações; KCl: 11/37 violam err2<=1e-30, máximo 1.33778e-22, limite 300 avaliações. As composições e fugacidades são próximas do equilíbrio, mas não passam a condição original. A função newton_bissection em PCSAFT/math_algorithms.cpp usa |Pcalc/P-1|<1e-9, potencial fonte de ruído nas composições com tolerância externa 1e-14 ou 1e-15. A diferença de escala é uma hipótese de causa, não conclusão. O workflow [46968169059](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46968169059), commit 1005b70, testa apenas a tolerância interna de raiz de pressão (1e-9, 1e-12, 1e-14), sem alterar raiz de derivadas, equações, perfis, limites ou critério externo. Resultados reconciliados na seção seguinte. Não substituir tolerâncias originais no código de produção.


### Resultado do experimento de precisão de pressão

Actions 46968169059: todos os três jobs compilaram e executaram os 84 pontos. Nenhuma das precisões aprovou os dois testes. Os resultados abaixo contam violações do critério quadrático original, não meras diferenças de tabela.

| Tolerância relativa interna de pressão | NaCl: pontos reprovados / 47 | KCl: pontos reprovados / 37 | NaCl: maior err2 | KCl: maior err2 | NaCl: maior abs(ln fL/fV) | KCl: maior abs(ln fL/fV) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1e-9 (controle) | 8 | 11 | 3.00604e-22 | 1.33778e-22 | 7.03168e-11 | 7.29611e-11 |
| 1e-12 | 10 | 13 | 5.50336e-18 | 1.11554e-22 | 1.38672e-8 | 1.01541e-10 |
| 1e-14 | 10 | 14 | 5.46130e-18 | 5.06717e-23 | 1.38037e-8 | 8.57352e-11 |

Os critérios externos 1e-28/1e-30 e os limites 100/300 foram mantidos. Apertar a precisão interna isoladamente não resolve a causa e piora NaCl (especialmente o ponto 12). Não adotar alteração global de tolerância. A investigação deve considerar o acoplamento das fases, derivadas e ruído numérico da EOS.

### Candidato Newton acoplado em duas variáveis

Commits 9365051, 4312dab, 71bc52e e f19d367. Em checkout descartável, substitui apenas o núcleo da função escalar equilibrium_H2O_otherVolatileComponent_and_electrolytes3 por protótipo de Newton acoplado usando u=xCO2 e v=yH2O. xH2O=(1-u)/(1+a_c+a_a), x_c=a_c*xH2O, x_a=a_a*xH2O, yCO2=1-v; a_i=nu_i*m*M_H2O. Resolve os dois resíduos logarítmicos de isofugacidade com Jacobiano analítico a T,P fixos e regra da cadeia de todas as composições, usando a mesma EOS e as mesmas tolerâncias internas da versão legada. A busca linear mantém composições físicas e reduz o máximo resíduo; perto do limite de passo admite apenas passo cheio que já satisfaça a condição original. Mede tanto o passo integral proposto como a mudança quadrática real das seis frações; passo amortecido artificialmente pequeno não pode declarar sucesso. Não se adiciona tolerância de isofugacidade para aprovar o caso. Preserva comparador histórico, nMaxIter, tol e diagnóstico final de fugacidade; o novo status é verificado separadamente. Esse é um candidato experimental, não correção validada. A execução remota foi concluída; ver resultado abaixo.


O resultado remoto [46969360554](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46969360554) terminou reprovado: NaCl 20/47 e KCl 30/37 falharam o status de convergência do candidato; diferenças de composição chegaram a 0.90254 (NaCl) e 0.99990 (KCl), e máximos abs(ln fL/fV) 0.15958 e 0.46454. O protótipo acoplado a partir dos palpites originais NÃO é candidato a promoção. As falhas podem incluir bacias de atração distintas/soluções de composição incorretas; a mera redução do residual na busca linear não garante o ramo físico. O protótipo e os logs são preservados como evidência negativa.

### Experimento de admissão do passo Newton na raiz de pressão

A análise de math_algorithms.cpp identifica que bissection usa rho_tol=dbl_epsilon*max(1,abs(rho_c)), onde dbl_epsilon=sqrt(2.22e-16). Um passo Newton representável e dentro do intervalo pode ser rejeitado por ser menor que aproximadamente 1.49e-8 relativo, forçando bisseção; além disso, newton_bissection testa o incremento relativo contra dbl_epsilon²*1000 (aproximadamente 2.22e-13). A discrepância entre estas escalas e as tolerâncias externas não prova, isoladamente, que cause as falhas Pabsch. Em 89a793b e ed88d28 foi preparado experimento descartável [46969924268](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46969924268): guard-only permite passo representável estritamente no bracket contraído e retorna se o ponto inicial satisfizer o critério original, mantendo tolerância de pressão e limite de 50 iterações; guard-refined testa também tolerância interna de pressão 1e-13 e piso de passo epsilon de double. A função compartilhada bissection e os solvers de raízes de PD/PDD permanecem intactos. Ambos preservam a rotina escalar Pabsch e a tolerância externa de cada série, comparador histórico e diagnóstico de fugacidades. Resultado ainda não confirmado. Não modificar a implementação principal em função dessa hipótese.

### Reconciliação de 46970152932 — 2026-12-02

Na retomada, main estava em b1488b4b3da9310eec03300ef748a5ff9341ff63. A execução [46970152932](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46970152932) concluiu os dois jobs com falha de CTest (exit 8), após verificação de hashes, preparação do checkout e compilação bem-sucedidas. Não houve falha operacional. Ambos avaliaram 84 pontos e 504 frações.

| Variante | Sistema | Pontos acima de tol² | Maior err² | Maior abs(ln fL/fV) | Maior diferença absoluta de composição |
| --- | --- | ---: | ---: | ---: | ---: |
| guard-only | NaCl | 9/47 | 3.00980e-22 | 6.434113831999e-11 | 1.300000107562e-10 |
| guard-only | KCl | 13/37 | 4.86159e-22 | 8.888257577860e-11 | 4.287203508868e-10 |
| guard-refined | NaCl | 7/47 | 2.11337e-22 | 5.125399497180e-11 | 1.300000107562e-10 |
| guard-refined | KCl | 12/37 | 2.09455e-22 | 3.360489751053e-11 | 4.296966671369e-10 |

Pontos reprovados (índices de base 1):
- guard-only NaCl: 8,9,10,11,12,14,15,16,17; KCl: 10,11,12,13,14,15,16,17,18,20,21,22,29.
- guard-refined NaCl: 9,10,11,12,13,14,16; KCl: 10,11,12,13,14,17,18,19,20,21,22,33.

Os quatro testes atingiram seus respectivos limites originais de 100 ou 300 avaliações em pelo menos um ponto. Máximo erro de normalização 3.33e-16; equações de molalidade reportadas com erro zero. Comparações de tabela dentro das tolerâncias históricas; os critérios externos de 1e-28/1e-30 permanecem reprovados. A alteração isolada do guard não é candidata à promoção. O modo refinado não reduz o total de 19 reprovações em relação ao legado e redistribui os pontos problemáticos.

Rastreabilidade: jobs 143782204593 (guard-only) e 143782205388 (guard-refined). Os logs registram PC normalized table SHA-256 NaCl a7a7a6e126fadf52fa3024f49c1458da21a5b177873ea2fad15ba42b414f1157 e KCl ef502188c9999bd87f2a464d9cc0c9bb77c428dc7480aab6825b78dbcde97bc8. Este último diverge do hash normalizado KCl citado na tabela de auditoria acima (53682639...); reconciliar a definição/arquivo antes de atribuir identidade de hash. Não se alterou referência alguma. Hashes de saída NaCl/KCl: guard-only 6c0f18b0e3808f8a859651c286a8d1328084b9aeeb739557ead927cc96175766 / 529dc53f5d6ee9e634728744d9be7492cf330fa3b83ae1934e50cfd078bcee26; guard-refined ddb74889248f933f71562073aa05fa96091ed03f7e24435b2996e969f24e36d3 / 04416446a80383eacd25825c4f9c52aef6fb97153ecd0eae40858d6094fef5d6.

Próxima hipótese: distinguir o ruído de raiz de pressão/EOS do erro de iteração escalar. Medir a evolução de normalização da fase líquida, mudanças de K e resíduo de pressão em ambas as fases no estado de entrada de cada iteração. A rotina escalar aplica a derivada parcial em xH2O, embora simultaneamente atualize as demais frações e K de vapor; o Newton acoplado global já foi rejeitado. Não substituir a iteração por outro solver antes de testar um diagnóstico localizado na trajetória original, com critérios originais e referência independente.

### Reconciliação de proveniência KCl — 2026-12-02

Verificação direta, somente leitura, da pasta original no Google Drive: output.dat e regression/current.raw.log têm 5143 bytes e são idênticos byte a byte. O resumo regression/current.summary.json tem 7604 bytes. A partir dos bytes recuperados, Python recalculou:

| Artefato KCl | SHA-256 |
| --- | --- |
| output.dat e current.raw.log (bruto) | `53682639b3d74f9242d48e328233490dea5e3973cad7b1459889b6600ccb4a6a` |
| tabela normalizada (rstrip por linha, strip externo, LF final; nenhuma linha de tempo) | `ef502188c9999bd87f2a464d9cc0c9bb77c428dc7480aab6825b78dbcde97bc8` |
| current.summary.json original | `ae9ada1da7dcca0e1fe60c4e18de75ccd30a288a559cf128365879bbe517a71f` |

As 37 linhas e 222 frações do arquivo bruto são exatamente iguais às do JSON. O blob Git SHA-1 do JSON original é f90e19ff6e3970d8843346cf0bce8d4b92a939d4, idêntico ao arquivo no commit fc5877f e na main corrente. O manifesto de origem registra corretamente o SHA-256 do JSON. Portanto a primeira tabela de hashes deste relatório rotulou equivocadamente o SHA-256 do JSON como bruto e o SHA-256 bruto como normalizado na linha KCl. A presente seção retifica esses rótulos com evidência direta. Nenhuma referência, dado, fonte, tolerância ou manifesto foi modificado; não foram transferidos arquivos brutos nem identificadores privados de Drive ao Git.

### Transporte analítico de fugacidade — execução 46971986352

Os dois jobs compilaram e executaram os dois sistemas. O controle trace-only reproduziu os resultados legados (8/47 e 11/37 falhas). A instrumentação observou, por exemplo, no NaCl ponto 8, erro relativo de pressão da raiz líquida de aproximadamente 5.05e-10 a 5.89e-10 nas iterações 96–100 e variações de lnK da ordem de 1e-11. Isso indica contribuição do ruído da avaliação da pressão para a estagnação, sem demonstrar que seja a única causa.

| Variante | NaCl: falhas / 47 | KCl: falhas / 37 | NaCl: max err² | KCl: max err² | NaCl: max residual fugacidade bruto | KCl: max residual fugacidade bruto |
|---|---:|---:|---:|---:|---:|---:|
| trace-only | 8 | 11 | 3.00604e-22 | 1.33778e-22 | 7.03167975e-11 | 7.29611163e-11 |
| pressure-transport | 0 | 1 | 9.35008e-29 | 8.89938e-30 | 2.770128237906e-9 | 1.545107958245e-9 |

Transport: 83/84 pontos atingiram os critérios quadráticos históricos, NaCl em no máximo 21 iterações; KCl ponto 16 atingiu o teto de 300. Erro máximo absoluto das composições em relação às tabelas: 1.300000107562e-10 e 4.269170572613e-10, respectivamente. Normalização <=2.22e-16; equações de molalidade sem erro reportado. Contudo os resíduos de fugacidade da EOS sem transporte pioraram: não promover a variante. O CTest registrou 0/2 nos dois jobs: além das falhas reais de convergência, a leitura do diagnóstico do último ponto incluía linhas numéricas do resumo final. Esse defeito do leitor não altera os resultados do comparador histórico; será corrigido separadamente.

KCl ponto 16: iterações 296–300 alternam densidade líquida próxima de 5.42009339711635e4, erro de pressão relativo 1.54042e-9 / 1.57619e-9, delta lnKH2O +/-5.55112e-15, delta lnKCO2 +/-4.26326e-14, F=delta=0 e err²=8.89937561458657e-30. O cancelamento em F é hipótese, não conclusão.

Hashes normalizados das tabelas produzidas:
- trace-only NaCl: 953ce60ff9f5c14dfcce52b80bf507d520625e9f56cc1eb629080ee14ea4ea35; KCl: afd1e25e9f8ae8068b3cf84a534842fca79b854abf600b860ae8518622101e50.
- pressure-transport NaCl: c30964f8d3208231db7fda51083136dbcb586f3c5863a81d653f69676905f6d1; KCl: 78ae48d6df8c29d250a1eebf3518d9b3a740d07018eddbb5a636f451036f94bc.

### Próximo teste discriminante: matriz de refinamento

Commits 4707d41a3ea0e5a8aac959066d08915861c24c87 e a524539edd6233d42815b787f20d334ab5a0f618. Quatro variantes em checkout descartável: transport-only (leitor corrigido), transport-stable (F reescrito em long double e complemento exato do vapor), refined-transport (guarda refinada de pressão combinada com transporte) e refined-stable (ambas intervenções). Não há mudança do critério quadrático externo, dos tetos de iteração, das tabelas ou dos critérios de comparação. O derivado escalar legado permanece inalterado. A auditoria de fugacidade final permanece sem transporte, com a raiz correspondente ao modo de pressão. O objetivo é separar efeito de ruído de pressão e cancelamento aritmético, sem assumir que convergência do iterado implica equilíbrio físico. A promoção de alterações numéricas permanece condicionada a decisão explícita e validação completa.

### Refinamento combinado — execução 46972662388

O leitor corrigido permitiu aprovação CTest de NaCl nas duas variantes executadas. KCl continua reprovado. Transport-only reproduziu os resultados anteriores. Refined-transport: NaCl 47 pontos, max count=21, max err²=9.47619e-29, max abs(ln fL/fV)=4.479990683980972e-11; KCl 37 pontos, max count=300, max err²=5.54669e-30, max abs(ln fL/fV)=4.416587928712801e-11. Máximas diferenças absolutas nas tabelas 1.3000001075624823e-10 e 4.26916835216673e-10; normalização até 2.220446049250313e-16 e resíduos de molalidade zero. Hashes normalizados: NaCl c30964f8d3208231db7fda51083136dbcb586f3c5863a81d653f69676905f6d1; KCl fc5167daf60c3f64d2ecf811990211262946c8c5030a31086dec4c9972ae5a59. A combinação recupera resíduos de fugacidade em relação ao controle, mas não fecha o critério de KCl. Os jobs stable não executaram teste científico: git diff --check recusou espaço final herdado da linha original alterada pelo overlay. Correção exclusivamente textual em 31e4b3a88aacb87117391415b3807149048d7994; novo run [46973125906](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46973125906) em execução nesta atualização. Nenhuma tolerância externa alterada, nenhum fonte de produção promovido.

### Reexecução após correção textual — 46973125906

Os três jobs abaixo foram concluídos, compilaram e executaram ambos os sistemas. O quarto (transport-only) ainda executava na verificação. Todos os três aprovaram NaCl e reprovaram KCl no comparador original.

| Variante | max err² NaCl | max err² KCl | max abs(ln fL/fV) NaCl | max abs(ln fL/fV) KCl |
|---|---:|---:|---:|---:|
| transport-stable | 9.93375e-29 | 8.89938e-30 | 2.850296075552e-9 | 1.580834425169e-9 |
| refined-transport | 9.47619e-29 | 5.54669e-30 | 4.479990683981e-11 | 4.416587928713e-11 |
| refined-stable | 9.91223e-29 | 5.54669e-30 | 4.479990683981e-11 | 3.830169861829e-11 |

Os tetos de iteração observados foram 21/300 nas três variantes. A reexpressão de F em long double e o complemento exato do vapor, isoladamente ou combinados, não eliminam a estagnação de KCl. A variante refined-stable apresenta resíduos finais comparáveis ou menores que refined-transport, mas não satisfaz o critério de KCl e não pode ser promovida. Hashes normalizados KCl: transport-stable 22555e5a35c0a370e87c88b8af8a76d2beca77f815127e671963056748438227; refined-transport fc5167daf60c3f64d2ecf811990211262946c8c5030a31086dec4c9972ae5a59; refined-stable e2f64a7df77784322d54df67eb420ebf107aa904f3d0e0591aaabc36d88446ec. NaCl mantém c30964f8d3208231db7fda51083136dbcb586f3c5863a81d653f69676905f6d1. Próximo teste: separar cancelamento/precisão de avaliação de ln(phi) e lnK, inclusive a reconstrução da densidade e da pressão na EOS, em vez de modificar somente F ou o critério de parada. Não usar média de ciclo, arredondamento dos iterados ou aumento de tolerância como substituto de solução física. Não promover automaticamente as correções numéricas.

O quarto job (transport-only) também concluiu: NaCl aprovado, KCl reprovado, reprodução exata de 46972662388 (max err² 9.35008e-29/8.89938e-30 e resíduos máximos 2.770128237906e-9/1.545107958245e-9, hashes iguais a 46971986352). Matriz integral concluída: quatro jobs compilaram, executaram 84 pontos cada e aprovaram NaCl; nenhum aprovou KCl. Total de 336 avaliações; 4/8 CTests aprovados. Não há mais jobs pendentes nesta matriz.
