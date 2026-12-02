# Política experimental de convergência física Pabsch

## Decisão e escopo

Em 2026-12-02 o pesquisador aprovou explicitamente a revisão científica do critério de convergência, após a comparação dos resíduos de isofugacidade de KCl com a norma de mudança de composição. Base da revisão: b559758cb47d8ca97712d4460c623080c375da07. Esta autorização permite desenvolver e validar a política abaixo; não equivale a afirmar que todos os casos passaram, nem autoriza alterar referências ou suprimir resultados históricos.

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

Commits ab6e9cc, fdc9790 (protótipo e verificação cruzada), fe00568, 05c10ce (workflow e correção de expressão YAML/CTest), 29a0171 (remoção do espaço final herdado no overlay). Runs 46976706343 e 46976734207 interrompidos antes dos cálculos (respectivamente YAML e git diff --check); não são resultados científicos. Nova execução [46976917235](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46976917235) em andamento na leitura. Não houve alteração de fontes ou referências de produção.
