# Polimento reativo pós-SLSQP de water_co2_minG

Build Release com -O3, NLopt bundled e modelo iônico DebyeHuckelOnly. A referência Newton usa DebyeHuckelBorn. As diferenças de pH entre as referências incluem essa diferença de modelo.

## Método e critérios

- Newton amortecido nas cinco coordenadas logarítmicas OH⁻, HCO₃⁻, CO₃²⁻, H₂O(v) e CO₂(l). H⁺, H₂O(l) e CO₂(v) são reconstruídos a partir da alimentação e da eletroneutralidade. O balanço de O é verificado explicitamente.
- O Jacobiano usa evaluate_phase_fugacity e a transformação analítica das derivadas de composição da EOS. As atividades usam a mesma referência do objetivo minG. A avaliação inicial prepara os buffers do polidor e da EOS para as seis espécies do líquido e as duas do vapor. O zbrak reutiliza buffers dimensionados para até oito extremos de pressão, nove raízes de pressão e dez extremos de intervalo; os resultados da avaliação de fase reservam capacidade para todas as raízes, inclusive quando a quantidade de raízes varia durante o Newton.
- O aceite verifica positividade, limites originais, líquido rico em água, phase_root_is_valid nas duas fases, resíduos químicos ≤ 1e-8 e de fase ≤ 1e-6, conservação de C/H/O/carga e G/RT. Para cada balanço j, exige-se |b_j depois| ≤ max(|b_j antes|, τ_j), com τ_j = 64 ε S_j, ε = 2,220446049250313e-16 (double) e S_j igual ao total de alimentação do elemento C, H ou O. Para a carga, S_j = n(H⁺) + n(OH⁻) + n(HCO₃⁻) + 2n(CO₃²⁻) do candidato. A tolerância energética permanece escalada pela soma dos módulos dos termos do objetivo.
- A avaliação de fase exige densidade positiva e finita, erro relativo de pressão ≤ 1e-9 e dP/dρ positivo e finito antes de extrair as derivadas implícitas a pressão constante. A EOS evita divisões por dP/dρ nulo ou não finito nas avaliações de densidade, inclusive durante o bracketing. Se o polimento for rejeitado, o driver registra o status, pula os diagnósticos termodinâmicos desse ponto, mantém a posição na tabela final e retorna falha ao fim da série.
- G/RT antes e depois é reavaliado na mesma convenção de potenciais padrão, com raízes de densidade refinadas a uma meta de erro relativo de pressão de 1e-14. A energia de aceite é F + P V à pressão imposta. Para cada fase, usando e = Pcalc/P − 1, aplica-se a correção N[ln(1+e) − e P/(ρ RT_EOS)] ao valor direto da EOS, com RT_EOS = k_B N_A T. O relatório registra G/RT_raw e os resíduos finais recalculados pelo diagnóstico legado.
- No teste preliminar do ponto 11, a diferença direta de G/RT era +5,516e-13 e a diferença calculada à pressão imposta era −5,054e-13. O termo ln(Z) da fugacidade amplifica o arredondamento de pressão da raiz líquida. O critério de arredondamento do polidor permanece 64 ε.

## Verificação das correções da revisão

A verificação de fronteira de `preserves_constraints` exercitou, para cada um dos quatro balanços, o limite τ quando o erro inicial era τ/2, o valor imediatamente acima desse limite, uma melhora de 2τ para 1,5τ e o valor imediatamente acima de 2τ. Os 16 resultados corresponderam ao critério especificado.

O diagnóstico de alocação e identidade numérica usou duas bibliotecas Release (-O3), uma construída imediatamente após a aplicação do patch inicial e outra após as correções. As chamadas a `evaluate_phase_fugacity` alternaram o líquido de seis componentes e o vapor de dois componentes, com os parâmetros, os callbacks de σ(T)/kij(T) do driver e a meta de pressão de 1e-14. Após uma avaliação de aquecimento de cada fase a 423,2 K e 153,7 bar (x(CO₂) = 0,02, y(H₂O) = 0,05), a grade combinou T = 308,3, 323, 343, 368,1, 393,2 e 423,2 K, P = 3,8, 6,1, 9,7, 24,3, 62,3, 92,8 e 153,8 bar e três fatores a = 0,5, 1 e 1,5 por condição (126 estados bifásicos). Com P em bar, x(CO₂) = 0,00015 a P, x(HCO₃⁻) = 1e-5, x(OH⁻) = 1e-9, x(CO₃²⁻) = 1e-12, x(H⁺) = 1e-5 + 1e-9 + 2e-12, x(H₂O) por fechamento e y(H₂O) = min(0,2, 0,08 a/P).

| Medida | Patch inicial | Após revisão |
|:---|---:|---:|
| Avaliações válidas após aquecimento | 252 | 252 |
| Alocações via `operator new` nas avaliações | 5 | 0 |
| Valores binários de 64 bits comparados | 9072 | 9072 |

Os 72.576 bytes serializados (validade, densidade, erro de pressão, dP/dρ, ln φ e derivadas analíticas em P, T e x) foram idênticos por `cmp`; SHA-256 de ambos os arquivos = `3155955b00b3a92ea6ea6c99484bacec3dc6d92a462feb5197f940d3a5b295da`. Os dois testes com sementes inválidas (densidade negativa e pressão incompatível com a densidade sem possibilidade de refinamento local) retornaram falha, deixando os vetores de derivadas inalterados.

Os diagnósticos locais estão em `build/polish-review/eos_probe.cpp`, `eos-before.bin`, `eos-after.bin`, `eos-before.alloc`, `eos-after.alloc` e `balance_probe.cpp`. A pré-alocação cobre a rota zbrak/fugacidade do polidor e reutiliza o armazenamento existente da associação e dos demais termos da EOS. A memória de chamadas independentes à EOS, com dimensões novas ou outras rotas de cálculo, continua sendo preparada conforme a necessidade de cada chamada.

## Resultados por ponto

### Rodada 3

O polidor valida as dimensões de todos os vetores da EOS e normaliza as duas fases antes de chamar a EOS, rejeitando totais inválidos e frações nulas por subfluxo. Aceita um estado original viável que já satisfaz os critérios e, nos demais casos, reduz a perturbação da semente até respeitar os limites. Compara explicitamente ΔG/RT à tolerância escalada.

O build Release completo não introduziu novas categorias de avisos, na comparação por arquivo e mensagem com os logs anteriores. A inclusão de `pcsaft_association.hpp` passou para os arquivos de implementação que dependem dela. O alvo `reactive_gibbs_polish_allocations` compilou sem avisos. Os três CTests selecionados por `polish|allocation` passaram em 21,68 s. A falha de refinamento de um extremo foi exercitada por `evaluate_phase_fugacity` em um estado com T e ε escalados, amplificando o erro absoluto de dP/dρ na raiz arredondada. A rota silenciosa e a ausência de bracket registraram zero alocações e nenhum `density.log`. A mesma avaliação com o controle padrão registrou `newton_bissectionD` no log.

A execução integral por `tools/run_example.py water_co2_minG --build build` terminou com código zero e tempo de 384 s no relatório. O verificador físico aprovou 37/37 pontos, com máximos químico de 3,302183416e-9 e de fase de 6,323469526e-11, iguais aos da rodada 2. O maior ΔG/RT foi +6,217248938e-15. O comparador original, aplicado ao relatório com `--report`, retornou código 1 exclusivamente pelas 20 divergências conhecidas de pH, com T/P idênticos. O manifesto de fontes e a partição CTest também passaram. Os registros locais estão em `build/round3-minG.log`, `build/round3-physical.log`, `build/round3-comparison.log` e `build/round3-ctest-polish.log`.

### Rodada 2

O build Release completo da rodada 2 introduziu avisos `-Wunused-variable` no novo alvo de alocação, provenientes da inclusão transitiva de `pcsaft_association.hpp` por `math_algorithms.hpp`. Os dois testes de Jacobiano e o teste de alocação passaram. O teste registrou zero alocações via `operator new` na ausência de bracket e na chamada direta ao refinamento de um extremo, e confirmou a escrita de `density.log` com o controle padrão.

O CTest integral comparou os 37 pontos em 852,10 s e reportou apenas as 20 divergências históricas de pH. O verificador físico aprovou 37/37 pontos. Os máximos químico e de fase foram 3,302183416e-9 e 6,323469526e-11, iguais aos da revisão anterior. O maior ΔG/RT corrigido foi +6,217248938e-15 e ficou abaixo da tolerância. O campo `density_failures` do relatório contou zero avaliações rejeitadas por falha de raiz na série.

### Rodada anterior

O CTest da revisão atingiu o limite operacional de 1.700 s do comparador após 35 pontos concluídos e aprovados. Um diagnóstico isolado utilizou a mesma implementação e as mesmas bibliotecas Release, alterando apenas o início do laço de casos para o ponto 30 e os índices da tabela final. Os pontos 31–35 tiveram registros de polimento idênticos aos da execução CTest; o primeiro ponto dessa execução (30) teve trajetória NLopt diferente e foi mantido o resultado original do CTest. O relatório composto reuniu os pontos 1–35 do CTest e 36–37 do diagnóstico. A segunda execução integral de `water_co2_minG` em prioridade normal completou os 37 pontos em 903,77 s. Todas as métricas e linhas da tabela abaixo, extraídas dessa execução integral, coincidiram com o relatório composto por `cmp`.

**37/37 pontos aprovados fisicamente na revisão anterior.** O verificador da rodada 2, `tests/check_water_co2_minG_polish.py`, recalcula C/H/O/carga antes e depois a partir dos oito moles e dos totais de alimentação no relatório. Verifica o limite individual de cada balanço, a positividade, os limites originais e a fração de água no líquido. Confere também as raízes e os resíduos publicados. Para a energia, usa os valores corrigidos de G/RT e as somas dos módulos dos termos do objetivo registrados pelo solver. Calcula ΔG/RT e retorna erro se ΔG/RT exceder 64 ε × max(1, escala antes, escala depois).

O CTest integral retornou falha exclusivamente por 20 divergências de pH frente à referência minG histórica, reproduzindo o resultado do comparador original sobre o relatório composto de 37 casos. Os valores de temperatura e pressão coincidiram em todos os casos. A tabela apresenta os três valores de pH e as diferenças assinadas.

Os máximos antes são assinados e identificados por reação, íons participantes e volátil. R1 = CO₂ + H₂O ⇌ HCO₃⁻ + H⁺, R2 = HCO₃⁻ ⇌ CO₃²⁻ + H⁺ e R3 = H₂O ⇌ H⁺ + OH⁻. ΔpH = pH polido − pH da referência. Os limites ativos reportados ajudam a identificar os traços mal resolvidos.

| Ponto | lnQ−lnK máx. antes (reação) | máx. abs. depois | ln(fL/fV) máx. antes (volátil) | máx. abs. depois | G/RT antes | G/RT depois | ΔG/RT raw | pH minG ref. | pH polido | pH Newton ref. | ΔpH minG | ΔpH Newton | Limites ativos antes | NLopt / avaliações | Polimento / it. |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---|:---|:---|
| 1 | -1.360e+01 (R3, OH⁻/H⁺) | 5.748e-12 | -4.476e-05 (CO₂) | 3.435e-12 | -7.817535955000440e+00 | -7.817535955004952e+00 | -7.916e-12 | 3.7128733728 | 3.7129385756 | 3.7130723916 | +6.520284e-05 | -1.338160e-04 | — | 4 / 172 | converged / 8 |
| 2 | -3.029e+00 (R3, OH⁻/H⁺) | 7.418e-12 | +9.549e-06 (CO₂) | 4.396e-12 | -7.771204718412354e+00 | -7.771204718414297e+00 | -4.014e-12 | 3.6152328643 | 3.6100607176 | 3.6102757834 | -5.172147e-03 | -2.150658e-04 | — | 4 / 193 | converged / 3 |
| 3 | -9.370e-01 (R2, CO₃²⁻/H⁺) | 2.395e-11 | +3.808e-06 (H₂O) | 1.237e-12 | -7.726910348205821e+00 | -7.726910348206074e+00 | -3.634e-12 | 3.5104422018 | 3.5104343032 | 3.5107751743 | -7.898598e-06 | -3.408711e-04 | — | 3 / 233 | converged / 2 |
| 4 | -8.863e+00 (R3, OH⁻/H⁺) | 1.344e-11 | -3.701e-04 (CO₂) | 2.640e-14 | -7.644442953467924e+00 | -7.644442954338447e+00 | -8.704e-10 | 3.3185334014 | 3.3185318164 | 3.3193624025 | -1.584929e-06 | -8.305860e-04 | — | 4 / 124 | converged / 6 |
| 5 | -1.384e+00 (R2, CO₃²⁻/H⁺) | 3.734e-12 | +5.310e-07 (CO₂) | 1.534e-13 | -7.574657450061697e+00 | -7.574657450062087e+00 | -3.038e-13 | 3.1346127359 | 3.1444191992 | 3.1462799957 | +9.806463e-03 | -1.860796e-03 | — | 3 / 183 | converged / 2 |
| 6 | -3.953e+00 (R3, OH⁻/H⁺) | 1.080e-11 | -2.505e-06 (H₂O) | 1.353e-13 | -7.558095580339510e+00 | -7.558095580340506e+00 | -6.670e-13 | 3.1089162898 | 3.1089145852 | 3.1110642918 | -1.704624e-06 | -2.149707e-03 | — | 4 / 117 | converged / 3 |
| 7 | +1.045e-01 (R3, OH⁻/H⁺) | 1.945e-10 | +3.496e-06 (H₂O) | 2.848e-12 | -7.539072456800029e+00 | -7.539072456800054e+00 | +9.770e-15 | 3.0819133768 | 3.0819177636 | 3.0842216961 | +4.386802e-06 | -2.303932e-03 | — | 4 / 175 | converged / 1 |
| 8 | -4.897e+00 (R2, CO₃²⁻/H⁺) | 1.554e-11 | +1.138e-06 (CO₂) | 1.957e-12 | -7.624947464299803e+00 | -7.624947464305225e+00 | -5.651e-12 | 3.7488547654 | 3.7488543500 | 3.7489626533 | -4.153940e-07 | -1.083032e-04 | — | 4 / 120 | converged / 4 |
| 9 | -6.054e-01 (R3, OH⁻/H⁺) | 2.203e-11 | -1.113e-05 (H₂O) | 2.422e-12 | -7.577674235668828e+00 | -7.577674235669541e+00 | -2.787e-12 | 3.6445193456 | 3.6445160658 | 3.6446911966 | -3.279837e-06 | -1.751309e-04 | — | 4 / 99 | converged / 2 |
| 10 | +6.627e-01 (R3, OH⁻/H⁺) | 2.480e-11 | -1.321e-06 (CO₂) | 9.235e-13 | -7.531571978233999e+00 | -7.531571978235065e+00 | -7.638e-14 | 3.5417589060 | 3.5417611562 | 3.5420425124 | +2.250171e-06 | -2.813562e-04 | — | 4 / 93 | converged / 2 |
| 11 | -1.311e+00 (R2, CO₃²⁻/H⁺) | 9.102e-12 | +5.461e-07 (H₂O) | 6.794e-13 | -7.448009712994368e+00 | -7.448009712994874e+00 | +5.516e-13 | 3.3508124877 | 3.3508462852 | 3.3515269101 | +3.379754e-05 | -6.806248e-04 | — | 4 / 101 | converged / 2 |
| 12 | -6.194e+00 (R2, CO₃²⁻/H⁺) | 3.302e-09 | -3.382e-06 (H₂O) | 1.981e-13 | -7.373725393339439e+00 | -7.373725393340587e+00 | -1.748e-12 | 3.1620176850 | 3.1722704036 | 3.1738228525 | +1.025272e-02 | -1.552449e-03 | — | 4 / 123 | converged / 4 |
| 13 | -2.158e+00 (R3, OH⁻/H⁺) | 1.026e-09 | +5.490e-07 (CO₂) | 1.430e-13 | -7.349968348907034e+00 | -7.349968348907774e+00 | -8.624e-13 | 3.1162419520 | 3.1162419002 | 3.1182294722 | -5.179000e-08 | -1.987572e-03 | — | 3 / 185 | converged / 2 |
| 14 | -9.260e+00 (R3, OH⁻/H⁺) | 1.830e-12 | -6.728e-04 (CO₂) | 5.240e-14 | -7.328289796992244e+00 | -7.328289829688019e+00 | -3.270e-08 | 3.0796418334 | 3.0796403544 | 3.0818842628 | -1.479077e-06 | -2.243908e-03 | — | 4 / 191 | converged / 6 |
| 15 | -4.171e+01 (R2, CO₃²⁻/H⁺) | 2.569e-11 | -6.619e-04 (CO₂) | 1.080e-12 | -7.413497176325025e+00 | -7.413497177238488e+00 | -9.135e-10 | 3.8187252052 | 3.8187051444 | 3.8187890129 | -2.006074e-05 | -8.386850e-05 | CO3--(L) (lower) | 4 / 87 | converged / 6 |
| 16 | -2.166e+00 (R3, OH⁻/H⁺) | 9.376e-12 | +3.467e-05 (CO₂) | 6.447e-13 | -7.363900320266577e+00 | -7.363900320276131e+00 | -1.075e-11 | 3.7098448872 | 3.7098438121 | 3.7099821825 | -1.075084e-06 | -1.383704e-04 | — | 4 / 71 | converged / 3 |
| 17 | -1.409e+01 (R2, CO₃²⁻/H⁺) | 2.585e-09 | -2.215e-06 (CO₂) | 1.076e-12 | -7.315106869427948e+00 | -7.315106869433430e+00 | -4.926e-12 | 3.6020392377 | 3.6020391341 | 3.6022664665 | -1.035590e-07 | -2.273324e-04 | — | 4 / 129 | converged / 8 |
| 18 | -6.219e+00 (R3, OH⁻/H⁺) | 1.004e-11 | +1.624e-07 (H₂O) | 6.956e-13 | -7.229589445185984e+00 | -7.229589445193450e+00 | -7.698e-12 | 3.4098805205 | 3.4098663720 | 3.4104177450 | -1.414849e-05 | -5.513730e-04 | — | 3 / 210 | converged / 5 |
| 19 | -1.141e+01 (R3, OH⁻/H⁺) | 7.507e-12 | +3.296e-05 (H₂O) | 5.701e-14 | -7.150338669100609e+00 | -7.150338669109142e+00 | -8.692e-12 | 3.2256660481 | 3.2256636876 | 3.2269481957 | -2.360551e-06 | -1.284508e-03 | — | 4 / 141 | converged / 7 |
| 20 | -1.005e+01 (R3, OH⁻/H⁺) | 6.133e-10 | -6.972e-04 (CO₂) | 6.323e-11 | -7.122105121461779e+00 | -7.122105131929885e+00 | -1.047e-08 | 3.1601581625 | 3.1601576253 | 3.1618772461 | -5.372310e-07 | -1.719621e-03 | — | 4 / 167 | converged / 6 |
| 21 | -6.997e-01 (R3, OH⁻/H⁺) | 4.448e-12 | +3.427e-07 (CO₂) | 5.551e-15 | -7.092966903604831e+00 | -7.092966903605356e+00 | -5.516e-13 | 3.1017494103 | 3.1017437524 | 3.1039082210 | -5.657951e-06 | -2.164469e-03 | — | 3 / 75 | converged / 2 |
| 22 | -2.726e+00 (R2, CO₃²⁻/H⁺) | 2.631e-11 | +3.253e-06 (CO₂) | 1.572e-12 | -7.164361910334990e+00 | -7.164361910337679e+00 | -1.612e-12 | 3.8277219248 | 3.8277124600 | 3.8278157129 | -9.464821e-06 | -1.032529e-04 | — | 4 / 82 | converged / 3 |
| 23 | -7.912e+00 (R2, CO₃²⁻/H⁺) | 3.151e-11 | +2.235e-06 (CO₂) | 9.814e-14 | -7.108170884658437e+00 | -7.108170884695918e+00 | -3.762e-11 | 3.7043663276 | 3.7044337441 | 3.7046156619 | +6.741648e-05 | -1.819178e-04 | — | 4 / 124 | converged / 5 |
| 24 | +5.615e-02 (R2, CO₃²⁻/H⁺) | 1.811e-09 | +9.172e-08 (CO₂) | 3.864e-14 | -7.018851671450617e+00 | -7.018851671450618e+00 | +7.905e-14 | 3.5064604619 | 3.5064617940 | 3.5069133965 | +1.332060e-06 | -4.516025e-04 | — | 4 / 146 | converged / 1 |
| 25 | -1.013e+01 (R3, OH⁻/H⁺) | 9.081e-12 | +7.048e-07 (H₂O) | 3.997e-14 | -6.931390301008593e+00 | -6.931390301024128e+00 | -1.555e-11 | 3.3078829765 | 3.3087639818 | 3.3098755047 | +8.810054e-04 | -1.111523e-03 | — | 3 / 169 | converged / 7 |
| 26 | +6.238e-04 (R2, CO₃²⁻/H⁺) | 3.851e-12 | +2.180e-07 (CO₂) | 9.964e-14 | -6.900857416821940e+00 | -6.900857416821941e+00 | -5.329e-14 | 3.2399351695 | 3.2399297840 | 3.2414373791 | -5.385500e-06 | -1.507595e-03 | — | 4 / 203 | converged / 1 |
| 27 | -1.165e+01 (R3, OH⁻/H⁺) | 1.587e-11 | -5.262e-04 (CO₂) | 1.104e-13 | -6.864366487346906e+00 | -6.864366496880532e+00 | -9.534e-09 | 3.1533216795 | 3.1635045054 | 3.1655686627 | +1.018283e-02 | -2.064157e-03 | — | 4 / 156 | converged / 7 |
| 28 | +5.577e-01 (R2, CO₃²⁻/H⁺) | 2.925e-11 | +1.091e-07 (CO₂) | 8.815e-14 | -6.940865882235234e+00 | -6.940865882235467e+00 | -1.144e-12 | 3.8829646294 | 3.8758930169 | 3.8760279948 | -7.071613e-03 | -1.349779e-04 | — | 4 / 113 | converged / 2 |
| 29 | -7.605e-01 (R2, CO₃²⁻/H⁺) | 2.718e-11 | +2.562e-07 (CO₂) | 1.013e-13 | -6.837567447038612e+00 | -6.837567447038809e+00 | -5.924e-13 | 3.6495120613 | 3.6495109955 | 3.6498913382 | -1.065823e-06 | -3.803427e-04 | — | 3 / 113 | converged / 2 |
| 30 | -1.295e+01 (R3, OH⁻/H⁺) | 5.993e-12 | -7.501e-04 (CO₂) | 3.265e-13 | -6.743113617998148e+00 | -6.743113620558875e+00 | -2.561e-09 | 3.4409550504 | 3.4409533342 | 3.4419292938 | -1.716208e-06 | -9.759596e-04 | — | -4 / 13 | converged / 8 |
| 31 | -1.436e+00 (R2, CO₃²⁻/H⁺) | 1.335e-11 | +1.901e-06 (H₂O) | 5.179e-14 | -6.706817109137519e+00 | -6.706817109138163e+00 | -4.805e-13 | 3.3615008957 | 3.3614987923 | 3.3628810753 | -2.103440e-06 | -1.382283e-03 | — | 3 / 207 | converged / 2 |
| 32 | -1.170e-04 (R2, CO₃²⁻/H⁺) | 8.377e-12 | +2.261e-07 (CO₂) | 5.296e-14 | -6.663924318609442e+00 | -6.663924318609435e+00 | +1.066e-14 | 3.2720937603 | 3.2721017895 | 3.2741003909 | +8.029225e-06 | -1.998601e-03 | — | 4 / 205 | converged / 1 |
| 33 | +1.978e+00 (R2, CO₃²⁻/H⁺) | 6.953e-11 | -1.191e-06 (CO₂) | 1.034e-12 | -6.872790532878375e+00 | -6.872790532884061e+00 | -5.826e-12 | 4.0841157905 | 4.0837990900 | 4.0838869423 | -3.167005e-04 | -8.785229e-05 | — | 4 / 110 | converged / 2 |
| 34 | +8.445e-04 (R2, CO₃²⁻/H⁺) | 1.398e-11 | -3.195e-08 (CO₂) | 5.477e-13 | -6.740468462961227e+00 | -6.740468462961235e+00 | +1.856e-13 | 3.7958233864 | 3.7958241118 | 3.7961517100 | +7.253910e-07 | -3.275982e-04 | — | 3 / 110 | converged / 1 |
| 35 | -6.698e-01 (R2, CO₃²⁻/H⁺) | 1.647e-11 | +2.234e-07 (H₂O) | 1.811e-13 | -6.634850362835963e+00 | -6.634850362836082e+00 | +1.386e-13 | 3.5661051013 | 3.5661040605 | 3.5670238452 | -1.040816e-06 | -9.197847e-04 | — | 4 / 121 | converged / 2 |
| 36 | -1.200e-02 (R2, CO₃²⁻/H⁺) | 9.583e-10 | +8.545e-07 (CO₂) | 1.004e-13 | -6.594576069995725e+00 | -6.594576069995730e+00 | -2.576e-14 | 3.4806608003 | 3.4798941164 | 3.4812318424 | -7.666839e-04 | -1.337726e-03 | — | 3 / 117 | converged / 1 |
| 37 | -1.505e+00 (R2, CO₃²⁻/H⁺) | 2.284e-12 | +1.502e-06 (H₂O) | 1.776e-13 | -6.545890630390769e+00 | -6.545890630391217e+00 | -3.206e-13 | 3.3801198079 | 3.3801276490 | 3.3821416274 | +7.841043e-06 | -2.013978e-03 | — | 3 / 101 | converged / 2 |

## Resumo numérico

- Máximo químico antes 4.170724950e+01 (ponto 15), depois 3.302183416e-09 (ponto 12).
- Máximo de fase antes 7.501137289e-04 (ponto 30), depois 6.323469526e-11 (ponto 20).
- Reavaliação pelo diagnóstico legado com máximo químico 3.296367623e-09 (ponto 12) e máximo de fase 3.124774217e-09 (ponto 13).
- Maior G/RT depois − antes à pressão imposta = +6.217248938e-15 (ponto 32).
- Maior G/RT_raw depois − antes = +5.515587986e-13 (ponto 11), antes da correção do arredondamento de pressão.
- Máximo erro relativo de pressão após o polimento = 2.755573547e-12, com dP/dρ positivo nas duas fases.
- A semente interior foi acionada no ponto 15. O CO₃²⁻ partiu do limite inferior de 1,000000e-30 mol, com resíduo da reação 2 igual a −41,70724950, e chegou a 1,298483e-12 mol. O máximo químico depois desse ponto foi 2,569e-11.
- O maior erro de isofugacidade ocorreu no ponto 30, para CO₂ (−7,501137289e-4). NLopt retornou −4 (ROUNDOFF_LIMITED) após 13 avaliações. O polimento chegou ao equilíbrio em oito iterações, reduzindo o máximo de fase para 3,265e-13. Os códigos 3 e 4 correspondem a FTOL_REACHED e XTOL_REACHED.
- Máximo |ΔpH| minG = 1.025271866e-02 (ponto 12), Newton = 2.303932497e-03 (ponto 7).

| Balanço | Máximo abs. antes (mol) | Máximo abs. depois (mol) | Máx. abs(depois) / max(abs(antes), τ) | Máx. abs(depois)/τ |
|:---|---:|---:|---:|---:|
| C | 1.805731942e-15 | 1.365417111e-17 | 9.608269e-3 | 9.608269e-3 |
| H | 3.823981062e-16 | 2.076247160e-16 | 8.116828e-3 | 8.116828e-3 |
| O | 5.495712392e-15 | 1.384526174e-16 | 8.857033e-3 | 8.857033e-3 |
| Carga | 3.643771640e-15 | 9.625413689e-22 | 9.573238e-4 | 4.511517e-3 |

A magnitude do erro aumentou em 13 pontos de C, 15 de H, 13 de O e um de carga, sempre abaixo de τ. Os 148 balanços individuais satisfizeram o novo limite. O maior |ΔG/RT| corrigido foi 3,269577498e-8 (ponto 14, redução).

O relatório individual registra os oito moles, os limites ativos e as raízes antes/depois, os cinco resíduos assinados, os quatro balanços e o status NLopt/polimento. O relatório integral da revisão está em `build/polish-review/reports/pcsaft_test_hytwa1vb_otimizacao_2026-12-19_21-19-36.txt`. A checagem independente está em `build/polish-review/metrics-full.txt` e o resultado CTest em `build/polish-review/ctest-retry-minG.log`. Os relatórios anteriores estão em `build/polish-review/reports/`, `build/polish-review/tail-run/` e `build/polish-review/minG-combined-report.txt`.

## Jacobiano

reactive_gibbs_polish_jacobian (investigation) usa diferenças finitas centradas com h = 1e-4 nas mesmas coordenadas logarítmicas do Newton. Erro por elemento = |J analítico − J numérico| / max(1, |J analítico|, |J numérico|). Limite de aceite 5e-6.

| Ponto | Erro máximo escalado |
|---:|---:|
| 1 | 1.672910669e-07 |
| 14 | 4.779496660e-07 |
| 23 | 2.525716753e-07 |
| 37 | 2.867512164e-07 |

Máximo = 4.779496660e-07.

## Testes da revisão

- Configuração/build Release (-O3), `tests/check_diagnostic.py --check-sources` e `tests/check_ci_partitions.py build` passaram. A comparação dos warnings por caminho e mensagem entre os builds do patch inicial e da revisão encontrou zero categorias novas. O polidor não emitiu warnings próprios.
- `ctest --test-dir build --output-on-failure -R 'polish|^water_co2_minG$'` — dois Jacobianos passaram (`reactive_gibbs_polish_jacobian`, 61,91 s; `gibbs_polish_jacobian`, 0,95 s). O `water_co2_minG` chegou ao limite operacional de 1.700 s com 35 pontos concluídos. O diagnóstico isolado dos pontos 30–37 completou em 195 s e o comparador original aplicado ao relatório composto confirmou exclusivamente 20 diferenças de `ph_final` (37 casos, T/P idênticos). A execução direta integral de contingência foi interrompida após essa confirmação para liberar CPU para os demais testes. A repetição do CTest integral em prioridade normal completou a série em 903,77 s, com 37/37 pontos fisicamente aprovados e falha exclusivamente de pH.
- A rodada ampla `ctest -j 8` foi iniciada em prioridade reduzida durante a execução minG, para usar a CPU disponível. Terminou com 25 aprovados e nove limites operacionais (oito casos longos e o Jacobiano reativo). As reexecuções em prioridade normal aprovaram KCl (541,13 s), NaCl (801,23 s), NaHCO₃ (477,19 s) e o Jacobiano reativo (61,91 s). Também passaram `water_co2_NaHCO3_reservoir` (477,63 s), `water_toluene_acetic_acid` (1.246,23 s) e `water_co2_NaHCO3_expe_data` (1.502,40 s). O `water_co2_NaHCO3_minG` também passou (1.324,02 s). O `water_co2` foi reexecutado com o binário Release integral (`tools/run_example.py water_co2`, 2.703 s) e validado pelo mesmo comparador original com `--report`: 37/37 casos, diferença absoluta máxima de pH 5,3694e-8 e de norma 7,2272e-9, T/P idênticos. Os 34 testes da rodada ampla foram, portanto, aprovados após reexecuções (33 pelo CTest e um pela execução integral e aplicação do comparador original ao relatório).

Os logs estão em `build/polish-review/ctest-polish.log`, `build/polish-review/ctest-other.log`, `build/polish-review/ctest-retry-1.log`, `build/polish-review/ctest-retry-2.log`, `build/polish-review/ctest-retry-reservoir.log`, `build/polish-review/ctest-retry-salted-minG.log`, `build/polish-review/water_co2-direct.log`, `build/polish-review/water_co2-comparison.log` e `build/polish-review/ctest-retry-minG.log`.

## Reprodução

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure -R 'polish|^water_co2_minG$'
python3 tests/check_ci_partitions.py build
python3 tests/check_diagnostic.py --check-sources
python3 tools/run_example.py water_co2_minG --build build
python3 tests/check_water_co2_minG_polish.py /caminho/do/relatorio/otimizacao_DATA.txt
```

O `run_example.py` imprime o diretório que guarda o relatório da execução. O teste `reactive_gibbs_polish_allocations` mede as alocações de C++ após aquecer a EOS, tanto quando a pressão carece de bracket quanto quando falha o refinamento de um extremo pela rota `evaluate_phase_fugacity`. A repetição com o controle padrão exige uma entrada `newton_bissectionD` em `density.log`. O teste verifica a ausência desse arquivo na rota silenciosa, a rejeição de alimentação incompatível em três escalas, as dimensões dos parâmetros, o domínio das composições e o tratamento de sementes próximas aos limites.
