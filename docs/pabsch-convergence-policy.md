# Política experimental de convergência física Pabsch

## Decisão e escopo

Em 2026-12-02 o pesquisador aprovou explicitamente a revisão científica do critério de convergência, após a comparação dos resíduos de isofugacidade de KCl com a norma de mudança de composição. Base da revisão: b3250fb1b5c1dca4d4796573498c78545e2db705. Esta autorização permite desenvolver e validar a política abaixo; não equivale a afirmar que todos os casos passaram, nem autoriza alterar referências ou suprimir resultados históricos.

## Critérios fixados antes da próxima execução

| Grandeza | Critério experimental |
| --- | --- |
| Isofugacidade dos dois voláteis, max abs(ln(x_i phi_i^L / (y_i phi_i^V))) | <= 1e-10 |
| Normalização, max(abs(sum(x)-1), abs(sum(y)-1)) | <= 1e-12 |
| Eletroneutralidade líquida, abs(sum(z_i*x_i)) | <= 1e-12 |
| Molalidade, max abs(x_ion - nu_ion*m*M_H2O*x_H2O) | <= 1e-12 |
| Balanço material binário, max abs((1-beta)*x_i+beta*y_i-z_i) | <= 1e-12 |
| Pressão das duas raízes, abs(Pcalc/P-1) | <= 1e-9 (alvo existente de raiz de pressão, não novo limite afrouxado) |
| Domínio | frações e beta finitos em [0,1], frações dos voláteis positivas, raízes de densidade positivas, mecanicamente estáveis (dP/drho > 0) |

A norma logarítmica é adimensional, equivale à diferença de potencial químico dividida por RT e, perto de zero, à diferença relativa de fugacidade. Um limite de 1e-10 é uma meta numérica conservadora, não uma inferência da incerteza experimental nem tolerância universal para outras famílias de algoritmos. A normalização, carga e molalidade são resíduos absolutos em fração molar; a extensão a balanço material binário é uma decisão operacional explícita usando a mesma escala. O limite de pressão é o alvo já existente em PCSAFT/definitions.hpp; distinguir erro de pressão, erro de fugacidade e estabilidade global. A existência de uma raiz ou PD positivo não prova estabilidade global (TPD, G mínimo, seleção de fase), que requer verificação própria. A reavaliação do estado final deve usar novamente a EOS, sem os K armazenados pelo solver nem transporte analítico como substituto. Não confundir tolerâncias de regressão histórica de tabela (inalteradas), limites de passo originais ou precisão de máquina com estes novos critérios.

A norma de mudança original (incluindo err² <= 1e-28 para NaCl e <= 1e-30 para KCl) e a condição original de substituição sucessiva ficam como diagnósticos históricos. Não transformar uma falha de CTest legado em sucesso, nem declarar convergência pelo simples atingimento do limite de iterações. Relatar separadamente residual físico, regressão, status/limite, raiz de pressão e estabilidade. O solver de produção e os comparadores legados permanecem inalterados durante a validação experimental.

## Reavaliação dos logs existentes

Fonte: jobs 143773944526 (corrected, run 46967896634) e 143775892011 (corrected, run 46968427800). São resultados do solver legado NaCl/KCl e da correção dy0 para substituição sucessiva, não do candidato de transporte. A análise lê todos os 249 diagnósticos finais, inclusive 18 binários. Para sais, a carga pode ser reconstruída pela diferença dos resíduos de molalidade, z_c*r_c-r_a, pois os termos estequiométricos cancelam (z_c*nu_c=nu_a). O novo teste deverá medir diretamente a carga e pressão; a leitura atual não verifica estabilidade global nem precisão de pressão, portanto o resultado é aprovação parcial de resíduos, não certificação integral.

| Sistema | N | Fora dos limites de resíduos | Máximo abs(ln fL/fV) | Máximo dos outros resíduos avaliados |
| --- | ---: | ---: | ---: | ---: |
| NaCl | 47 | 0 | 7.03167975235619e-11 | 2.220446049250313e-16 |
| KCl | 37 | 0 | 7.296111631527324e-11 | 2.220446049250313e-16 |
| MgCl2 | 4 | 0 | 1.982303210468217e-13 | 0 |
| CaCl2 | 8 | 0 | 9.756639940405876e-13 | 6.938893903907228e-18 |
| NaNO3 | 24 | 17 | 3.3913249986028404e-10 | 2.220446049250313e-16 |
| KNO3 | 3 | 0 | 4.901952975477908e-11 | 0 |
| Mg(NO3)2 | 8 | 2 | 1.5789614841305033e-10 | 2.220446049250313e-16 |
| NaHCO3 | 80 | 60 | 1.0945357037384085e-8 | 2.220446049250313e-16 |
| Varredura NaCl | 20 | 16 | 6.226046789237216e-9 | 2.220446049250313e-16 |
| Binário CO2-H2O | 18 | 18 | 1.963009621519518e-8 | 3.188994901481834e-11 |

Total: 136/249 dentro dos limites avaliáveis, 113 fora. Todos os 18 binários excedem a isofugacidade; o último também excede o balanço material. NaCl/KCl passam os resíduos sem necessidade de transporte, que continua experimental. Nenhuma promoção científica integral antes dos testes adicionais. Pontos acima dos limites (base 1):
- NaNO3: 1–11, 16–18, 22–24.
- Mg(NO3)2: 4, 8.
- NaHCO3: 1–15, 17–30, 32–35, 38–50, 52–55, 58–62, 66–67, 71–72, 77.
- Varredura: 3–7, 10–20.
- Binário: 1–18.

## Próxima etapa

Aplicar os critérios físicos ao estado atual do iterado, com raízes e fugacidades recém avaliadas e sem extrapolação; testar em checkout descartável o mesmo algoritmo de atualização e limites de iteração. Registrar o resultado histórico em controle separado. Validar todos os pontos salinos e a varredura, depois adaptar/testar o binário e conferir estabilidade de fases, regressões e portabilidade antes de qualquer promoção. Não modificar o limite escolhido por causa da quantidade de reprovações.

## Experimento de parada física, 2026-12-02

O protótipo `research/pabsch_stopping/prepare_physical_policy.py` usa o overlay de auditoria corrected previamente validado. O controle instrumenta sem alterar o critério de parada (exceto a correção dy0 já experimental); o candidato físico usa a EOS recém avaliada no estado corrente, antes de atualizar as frações, com o mesmo algoritmo de atualização e teto original de iterações. O candidato não usa transporte de fugacidade. A norma legada continua reportada; a aprovação experimental é independente do erro de passo. O comparador histórico no repositório permanece intacto. O teste final reavalia as fugacidades com cópias do estado e dos parâmetros; a rotina captura pressão calculada, densidade e derivada PD da raiz efetivamente selecionada, e o comparador cruza o resultado C++ com os resíduos impressos em precisão completa. A estabilidade mecânica local não equivale a TPD ou estabilidade global. O teste usa 231 pontos (8 sais + varredura), não modifica o binário. O backend physical exige parada explicitamente física antes do teto de iterações. Uma falha de raiz ou de qualquer critério físico não é substituída por aprovação histórica.

Commits 0d39704, ddd529e (protótipo e verificação cruzada), b327a8b, dad06bb (workflow e correção de expressão YAML/CTest), 57e75ce (remoção do espaço final herdado no overlay). Runs 46976706343 e 46976734207 interrompidos antes dos cálculos (respectivamente YAML e git diff --check); não são resultados científicos. Nova execução [46976917235](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46976917235) em andamento na leitura. Não houve alteração de fontes ou referências de produção.

## Resultado da execução 46976917235

Ambos os jobs (controle 143806882154, físico 143806882603) verificaram hashes, compilaram e executaram todos os 231 pontos. A leitura usa os registros PABSCH_PHYS e PABSCH_FUG, contando pontos, não mensagens de erro duplicadas. A coluna físico requer estado final conforme e parada explícita antes do teto. A estabilidade global continua não testada.

| Série | Controle conforme / N | Físico conforme / N | Máx. abs(ln fL/fV) físico | Máx. abs(Pcalc/P-1) físico |
| --- | ---: | ---: | ---: | ---: |
| NaCl | 46/47 | 46/47 | 9.75468e-11 | 2.82193e-9 |
| KCl | 35/37 | 35/37 | 9.83671e-11 | 1.52407e-9 |
| MgCl2 | 4/4 | 4/4 | 9.15573e-11 | 7.54708e-10 |
| CaCl2 | 8/8 | 8/8 | 7.90310e-11 | 9.58322e-10 |
| NaNO3 | 7/24 | 24/24 | 6.08266e-11 | 6.39165e-10 |
| KNO3 | 3/3 | 3/3 | 9.34907e-11 | 5.42498e-10 |
| Mg(NO3)2 | 6/8 | 8/8 | 7.44186e-11 | 4.63558e-10 |
| NaHCO3 | 11/80 | 70/80 | 1.22637e-10 | 5.68429e-9 |
| Varredura NaCl | 4/20 | 20/20 | 9.96483e-11 | 7.55192e-10 |
| Total | 124/231 | 218/231 | | |

Controle 3/9 CTests; candidato 6/9 CTests. Nenhuma mudança de critérios. A diferença de 94 pontos satisfazendo critérios locais é evidência de benefício de parada física, não certificação global. As falhas remanescentes são NaCl ponto 13, KCl 15/16 e NaHCO3 62/63/65/67/68/69/70/76/78/79 (base 1). Todos excedem pressão líquida 1e-9, embora PD seja positivo e a pressão do vapor satisfaça o limite. Somente NaHCO3 ponto 65 também excede isofugacidade (1.22637e-10); os outros 12 satisfazem isofugacidade. Em NaCl 13 e KCl 16, as fugacidades são iguais até cerca de 1e-16, mas a pressão líquida não satisfaz a meta. O teto é alcançado nessas 13 condições; não se pode declará-las convergidas. A varredura reproduz os 40 valores históricos exatamente no candidato.

### Próximos experimentos publicados

- Commit f74d321: prepare_root_polish.py, refinamento local somente se o erro da raiz selecionada exceder 1e-9. Usa delta=(P-Pcalc)/PD analítico, até oito passos dentro de 1e-5 da densidade original, exige PD>0, restaura o melhor estado efetivamente calculado. A região de confiança e o teto de oito passos são escolhas experimentais de segurança, não tolerâncias físicas novas. Não usa transporte de fugacidade, não arredonda nem altera a seleção de fase. Commit 3ed8a02: workflow compara local-polish com guard-refined anterior sob a mesma política física, [run 46986627782](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46986627782). Os dois jobs já verificaram fontes e overlays e compilarão/testarão as nove séries; resultado ainda pendente.
- Commit 5e94a32: prepare_binary_policy.py. O flash binário original interrompe a iteração de Rachford-Rice com base em mudança de beta antes de aplicar beta_new, e interrompe o loop externo antes de atualizar fugacidades. O experimento usa residual RR <=1e-13 (meta interna mais estrita, escolhida para o balanço 1e-12), Newton com bracket [0,1], conserva os tetos de 50 iterações e atualiza o estado antes da aceitação. Critério externo de isofugacidade, balanço, normalização e pressão idêntico à política já aprovada. O comparador histórico do xCO2 é preservado. Reavalia ambas as raízes e fugacidades no retorno; mantém também o diagnóstico anterior não polido no main, que em modo physical-polish serve apenas como contraste com a raiz polida. A referência histórica de beta/status permanece ausente. Workflow 6f53569 teve erro de expressão YAML/CTest (run 46986844177, sem ciência); corrigido em 83d6591, [run 46986867111](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46986867111) compara control, physical, physical-polish nos 18 casos. Resultados pendentes.
Nenhuma alteração de fontes ou referências de produção. Não promover sem verificar logs, comparadores e estabilidade global.

## Recuperação das raízes e aprovação local integral — 46986627782

Jobs 143842012678 (local-polish) e 143842013239 (refined-guard) terminaram com sucesso integral: cada um compila e executa 231 pontos, 231/231 com parada física explícita, 9/9 CTests e referências históricas preservadas. 462 avaliações; nenhuma violação de critério físico ou de domínio. A tabela fornece máximos por série em ambas variantes.

| Série | max fug local-polish | max pressão local-polish | max fug refined-guard | max pressão refined-guard |
| --- | ---: | ---: | ---: | ---: |
| NaCl | 9.47676e-11 | 9.21177e-10 | 9.50678e-11 | 4.71057e-11 |
| KCl | 9.83671e-11 | 9.18168e-10 | 9.79163e-11 | 4.45055e-11 |
| MgCl2 | 9.15573e-11 | 7.54708e-10 | 9.15350e-11 | 8.71525e-14 |
| CaCl2 | 7.90310e-11 | 9.58322e-10 | 7.90781e-11 | 1.15907e-13 |
| NaNO3 | 6.08266e-11 | 6.39165e-10 | 5.98679e-11 | 7.01950e-12 |
| KNO3 | 9.34907e-11 | 5.42498e-10 | 6.64481e-11 | 4.83801e-11 |
| Mg(NO3)2 | 7.44186e-11 | 4.63558e-10 | 5.91568e-11 | 4.02860e-11 |
| NaHCO3 | 9.60730e-11 | 9.87523e-10 | 9.40033e-11 | 6.33493e-11 |
| Varredura | 9.96483e-11 | 7.55192e-10 | 9.96723e-11 | 3.53551e-12 |

Máximo dos demais resíduos em ambas variantes 1.39222e-13 (normalização NaCl), carga líquida zero reportada. Máximo count=21 em ambas; NaCl<=17, KCl<=16, NaHCO3<=10. A varredura reproduz exatamente os 40 valores históricos. refined-guard tem máximo de erro de pressão 6.33493e-11 contra 9.87523e-10 local-polish, e tempos CTest menores nesta execução (não benchmark controlado); o alvo interno 1e-13 não foi alcançado em todos os pontos, mas o limite físico de 1e-9 foi cumprido. local-polish é intervenção de escopo menor, recupera apenas as raízes que excedem o limite. A escolha para produção deverá considerar os demais consumidores da rotina global de densidade, custos e portabilidade. A aprovação é local, não certificação de estabilidade global.

## Binário — execução 46986867111 (dois jobs concluídos)

Controle 143842873508: 18/18 pontos executados, todos violam isofugacidade, último também balanço; max fug 1.96301e-8, pressão 9.93093e-10, max count=13, CTest reprovado pela nova política. O candidato physical 143842873742 compilou e passou 1/1 CTest; 18/18 pontos com parada física explícita antes do teto, max fug 9.55418e-11, pressão 9.92956e-10, balanço material 1.11022e-16, max count=16. Comparação com a planilha parcial: 16/18 xCO2 impressos idênticos, dois diferem 1e-9 (casos 4 e 12), sem tolerância histórica definida. Não criar baseline de beta ou tolerância retroativa. A variante physical-polish ainda estava em execução. Assim, há pelo menos um candidato local aprovado para cada uma das dez séries Pabsch (249/249), mas a estabilidade global e a proveniência parcial do binário permanecem abertas, sem alteração da biblioteca de produção.

### Resultado final do binário e triagem TPD

O terceiro job (143842873370, physical-polish) de 46986867111 terminou com 18/18 paradas explícitas e CTest aprovado, exatamente os mesmos máximos de fugacidade (9.554179669635232e-11), pressão (9.929559396937293e-10), balanço (1.1102230246251565e-16), contagem máxima 16 e diferença xCO2 (9.999999994736442e-10) do candidato physical. A matriz total executou 54 pontos, 2/3 CTests; o controle falhou como esperado. O polimento é desnecessário nesses 18 pontos, mas compatível. Confirmação local integral: 249/249 condições em uma combinação compatível de overlays.

Para investigar estabilidade além da raiz mecânica local, foi publicado prepare_stability_screen.py (d0796de), workflow f5e0cd4. Usa TPD adimensional sum(w_i*(ln(w_i)+ln(phi_i(w))-h_i)), h_i da fase líquida final, com potenciais dos voláteis mapeados para as duas espécies na fase sem sal. Para ensaios aquosos, parametrização m e razão CO2/H2O mantém estequiometria e carga neutra; grade de m=0.001 a 10 mol/kg, razão expressa pela fração CO2 entre voláteis de 1e-6 a 0.99 e vizinhança do estado final (variações de m de até 10% e de fração relativa de CO2 de até 10% do menor componente). Para ensaios sem sal, amostragem de fração CO2 próxima de ambos limites, 25 valores predefinidos e vizinhanças das composições finais, em ambas as seleções de densidade. Limites da grade escolhidos para triagem computacional, não limites de validade do modelo nem prova global. Relata mínimo, composição, ramo, contagens de avaliações válidas e inválidas; não esconde avaliações inválidas, nem interpreta ausência de TPD negativo na grade como certificação global. Usa EOS sem transporte e refinamento local para raízes acima da tolerância. Mantém CTest de resíduos separado da interpretação TPD. A triagem pode sinalizar instabilidade ou domínio inválido; minimização global e tratamento de fronteiras permanecem necessários se a evidência for insuficiente.


## Promoção para produção (2026-12-05)

Por decisão do pesquisador (plano de finalização, itens 11 e 24), a política física passou a ser o critério de parada do código de produção, com a correção `dy0` e o refinamento local da raiz:

- `getlnFugAndDerivfromTP` (`Utilities/equilibrium/equilibrium.cpp`) refina a raiz de densidade selecionada somente quando o erro de pressão excede 1e-9 (Newton com `dP/drho` analítico, no máximo 8 passos, dentro de 1e-5 da densidade original, exigindo `dP/drho > 0` e restaurando o melhor estado avaliado). Devolve opcionalmente a qualidade da raiz (`PhaseRootQuality`).
- Os dois solvers salinos (Newton escalar e substituição sucessiva) param quando o estado corrente, com fugacidades recém avaliadas, satisfaz os critérios da tabela acima; a norma de passo e o critério `dy0` corrigido (`|dy0| < tol`) permanecem como diagnóstico impresso.
- O flash binário (`flashAtConst_T_and_P_finding_beta`) usa, com `FlashOpts::PhysicalStopPolicy = true` (ativado em `electrolytes_pabsch_et_al/water_co2`), Rachford-Rice com resíduo ≤ 1e-13 e Newton limitado por intervalo, e aceita o estado só depois de reavaliar as fugacidades. A política é opt-in: aplicada ao CCE, ela trocou beta≈0 por beta=1 nos pontos abaixo da pressão de bolha, portanto os demais consumidores mantêm o critério legado.
- Os testes (`tests/pabsch_policy.py`) aplicam os critérios físicos (isofugacidade 1e-10, fechamentos 1e-12, pressão 1e-9, estabilidade, parada explícita antes do teto). Os diagnósticos `PABSCH_FUG`, `PABSCH_PHYS` e `PABSCH_BINARY_PHYS` só são impressos com `PCSAFT_PABSCH_DIAGNOSTICS` definida. O comparador histórico (norma de passo ao quadrado e tabela de referência) continua impresso como diagnóstico.

Resultados antes/depois: [docs/evidence/phase3/pabsch-before-after.md](evidence/phase3/pabsch-before-after.md). Estabilidade global (TPD) permanece fora do escopo.
