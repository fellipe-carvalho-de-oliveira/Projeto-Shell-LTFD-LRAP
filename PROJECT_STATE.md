# Estado do Projeto Shell LTFD LRAP

Atualizado em 2026-12-02. Este arquivo guarda o ponto de retomada do trabalho. O projeto reúne o núcleo C++ de PC-SAFT/ePC-SAFT e exemplos de equilíbrio de fases e químico para água, CO₂ e sais.

O [plano de implementação e validação](docs/superpowers/plans/2026-12-02-pcsaft-implementation-validation.md) contém a lista de executáveis, os critérios de comparação com o PC e as condições de inclusão.

## Decisões em vigor

- O destino é o repositório privado pessoal `fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP`. Trabalhar em `main` com commits normais. O bloqueio de force-push foi adiado.
- A árvore `Programas_posdoc` é a fonte original. Os exemplos ficam em `examples/pcsaft/cpp`, e os módulos e bancos ficam na raiz do projeto. Consultar a árvore local somente para leitura. A preparação do envio ocorre em memória, e o GitHub Actions compila e executa os casos.
- Conferir os arquivos enviados com a origem local. Para cada caso incluído, comparar os resultados remotos com a referência local verificável, usando os critérios e tolerâncias do projeto. Ajustes nos fontes da cópia estão limitados à portabilidade aprovada. Alterações nos cálculos exigem autorização.
- Manter fora `paper/`, petróleo, frações pesadas, PVT, dados de laboratório, PDFs, credenciais, caminhos pessoais, binários e saídas geradas. Tratar a aprovação do recorte como condicionada à verificação da origem e redistribuição. A licença do código próprio está pendente.

- A origem atual está no Google Drive, na pasta `Programas_posdoc` (identificador privado disponível ao pesquisador). A informação anterior sobre Dropbox está obsoleta. Usar o Google Drive exclusivamente em leitura; não gravar identificadores privados de arquivos da origem no código publicado.
- **Portabilidade obrigatória:** nenhum caminho absoluto fixo de computador, usuário, sistema ou instalação nos arquivos publicados. Usar caminhos relativos à árvore/caso, descoberta de dependências por CMake e parâmetros de execução configuráveis. Caminhos absolutos calculados automaticamente em execução/configuração, sem valor fixo no código, são permitidos. Não modificar equações ao adaptar caminhos. Validar também a execução em uma árvore arbitrária, inclusive com espaços no nome.

## Último estado verificado

O commit de código `b0e939581fa5a9a7fd68b340601977f60a651a94` contém o núcleo e três diagnósticos. Dos 27 arquivos vindos da origem, 24 mantêm os mesmos bytes e três têm ajustes documentados de caminho. O [registro dos hashes](tests/local-source-sha256.json) e as [referências de regressão](tests/local-results.json) ficam em `tests/`.

| Diagnóstico | Resultado no GitHub Actions |
| --- | --- |
| `kij(T)` | Compilou, executou e reproduziu o SHA-256 da saída normalizada do PC. |
| Derivadas eletrolíticas | Compilaram, executaram e reproduziram o SHA-256 da saída normalizada do PC. |
| Termo de Born | Compilou e executou. Foram 66 comparações em ambos. Maior erro absoluto no PC de 0,38064742391 em `Px[0]` e no GitHub de 0,3085677623749 em `Px[1]`. A diferença persistiu com o perfil `-O2` do Makefile original. |

A checagem de Born mantém a falha de regressão e as tolerâncias originais. A compilação registrou avisos nos fontes existentes. [Última execução verificada](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46897343527)

## Investigação de Born — 2026-12-02

As execuções [46896785138](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46896785138) e [46897343527](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46897343527) produziram as mesmas métricas remotas: 66 comparações; erro absoluto máximo 0,3085677623749 em `Px[1]`; erro relativo máximo 6,589064597228e-05 em `dlnphi_dT[2]`. A referência local corrente tem erro relativo máximo 6,589049358918e-05 na mesma grandeza. A diferença de máximos relativos (1,523831e-10) não demonstra equivalência das derivadas analíticas; os máximos absolutos e seus rótulos continuam divergentes. GCC 13.3.0 foi identificado na execução inicial.

O comparador foi preparado para imprimir o relatório completo de Born e a saída do executável no Actions, inclusive quando a comparação falhar, e impedir a leitura de um relatório antigo. O critério de regressão, os fontes C++ e as referências salvas permanecem inalterados. A execução [46903214661](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46903214661) foi concluída: 27 hashes verificados, dois diagnósticos aprovados, Born ainda falha com as mesmas métricas. O [relatório de investigação](docs/born-regression-investigation.md) registra a análise do relatório completo, riscos de compilação e triagem das dependências. O acesso somente leitura à origem via Google Drive foi confirmado em 2026-12-02. O log corrente de Born corresponde ao SHA-256 normalizado salvo e o main.cpp original tem o SHA-256 registrado. A comparação individual dos 66 valores analíticos do PC e GitHub apresentou discrepância escalada máxima de 4,254500016e-10; as diferenças finitas ainda divergem, e o critério de regressão original permanece reprovado. Consultar a investigação atualizada.

A causa continua aberta: sensibilidade das diferenças finitas, diferenças de ambiente e correspondência entre versão dos fontes e referência local são hipóteses a testar. Para concluir, obter o relatório local completo correspondente, os hashes dos fontes e o perfil de compilação original; comparar estado base, valores analíticos, diferenças finitas e varreduras de passo por grandeza. Não substituir a referência nem flexibilizar tolerâncias.

## Portabilidade e diagnóstico sigma(T) — 2026-12-02

O Actions [46907359484](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46907359484) verificou os 27 hashes, mas a nova checagem de caminhos teve falso positivo em URL científica de definitions.hpp:7 (antes de compilar). Foi ajustada para excluir URLs e delimitar letras de unidade, sem liberar caminhos absolutos fixos. O workflow passa a usar uma pasta de checkout com espaço no nome, para testar a portabilidade efetivamente.

A execução 46908949111 confirmou os 28 hashes, mas a expressão regular de portabilidade falhou na compilação por um caractere # em modo verbose. Corrigida e testada em Python com exemplos de URL, caminhos relativos, Unix, Windows e UNC; incluída autoverificação no validador. A nova execução ainda deve ser conferida.

Inspeção da origem: `equilibrium.hpp` depende de DIRECT, ODRPACK e `standardProp.hpp`, que inclui o wrapper de AUTOQUAD. O arquivo COPYING de DIRECT confirma licença MIT para o código original e exigência de preservar os avisos; os nove arquivos foram posteriormente conferidos e importados conforme a seção seguinte. Quad.c e Gauss-Christoffel.c creditam Paulo Lage e não apresentam licença de redistribuição nos cabeçalhos examinados; a autorização continua necessária. Não foram transferidas dependências bloqueadas.

O fonte original de `teste_sigma_as_T_func/main.cpp` foi localizado no Google Drive e copiado com três ajustes de caminhos relativos, registrados no manifesto. As seções de diferenças finitas e avaliação de propriedades estão comentadas na origem; o código ativo inicializa parâmetros e retorna. Incluído como `sigma_temperature_smoke`, sem declarar equivalência científica nem inventar referência. Compilação e execução remotas ainda devem ser verificadas. A origem, o núcleo C++ e tolerâncias de Born permanecem inalterados.

## Validação portátil e DIRECT — 2026-12-02

A execução [46909296961](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46909296961) verificou 28 hashes e 30 arquivos quanto a caminhos fixos, configurou e compilou em pasta contendo espaço. Kij(T), derivadas eletrolíticas e smoke de sigma(T) passaram; Born manteve a única falha de regressão, sem mudança de métricas. Três de quatro testes CTest passaram, sendo dois de regressão termodinâmica e um smoke.

DIRECT: foram conferidos os nove arquivos candidatos e a licença original em COPYING (MIT), coincidente com a versão upstream NLopt; o [aviso de copyright upstream](https://github.com/stevengj/nlopt/blob/master/COPYRIGHT) é preservado separadamente para a conversão C. Os nove arquivos locais foram importados sem alteração de bytes. O teste isolado da implementação C em ambiente auxiliar encontrou x=(0,23; -0,37) com objetivo 7,70371977755e-34, status 1 (limite de avaliações). O novo CTest verifica esse problema convexo conhecido com critérios próprios, não altera tolerâncias termodinâmicas. A execução remota deste commit ainda precisa ser confirmada. Avisos do código de terceiros permanecem preservados; não foram modificados algoritmos. ODRPACK e quadratura ainda aguardam análise/autorização de redistribuição.

## Autorização e quadratura — 2026-12-02

O pesquisador confirmou expressamente possuir as autorizações necessárias para incluir os componentes de terceiros no repositório privado, inclusive as rotinas de Paulo Lage. Determinou execução autônoma, com consulta apenas para decisões críticas. Preservar autoria, avisos e escopo privado; a autorização não implica adoção de uma licença pública nem autorização de alterar equações ou tolerâncias. A exclusão dos materiais fora do recorte permanece vigente.

A execução [46909971816](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46909971816) confirmou 37 hashes, 39 arquivos na verificação de caminhos e compilação portátil. DIRECT, kij(T), derivadas eletrolíticas e sigma(T) smoke passaram; somente Born falhou pelo critério original.

Os 14 arquivos candidatos de quadratura foram recuperados da origem Google Drive. Os hashes SHA-256 de origem e destino foram calculados; 12 foram preservados byte a byte, e dois tiveram somente o prefixo de caminho absoluto de comentários RCS removido. Integração C/Fortran e testes ainda pendentes. Nenhum binário ou saída gerada foi importado.

## Integração C/Fortran e ODRPACK — 2026-12-02

Os oito arquivos ODRPACK candidatos foram recuperados da árvore autorizada, com hashes calculados e sem modificações. São preservadas as variantes locais (incluindo interface IDX e callbacks), não substituídas pelo upstream. Quadratura e fontes Fortran do ODRPACK passaram pela compilação isolada com GCC/gfortran em ambiente auxiliar. A quadratura integrou x² em [0,1], retornando 0,333333333333333 e erro absoluto 3,88578058618805e-16. A integração CMake adiciona bibliotecas estáticas e o smoke da quadratura; o workflow instala gfortran. A checagem de caminhos foi ajustada para não interpretar delimitadores FORMAT Fortran como caminhos. ODRPACK ainda necessita teste funcional e integração com os casos de equilíbrio. A validação deste commit no Actions ainda não foi concluída.

## Evidência remota e teste funcional ODRPACK — 2026-12-02

A execução [46911487816](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46911487816), do commit `f4611532aeac95b6b73ee3fc27e7dea26b132fa2`, concluiu verificação dos fontes, configuração e compilação C/C++/Fortran em checkout com espaço. Cinco de seis testes passaram: quadratura, DIRECT, kij(T), derivadas eletrolíticas e sigma(T) smoke. Born foi a única falha, com as mesmas métricas. A compilação de ODRPACK não constituía teste funcional.

Foi registrado um smoke adicional de ODRPACK por regressão linear sintética exata, usando a interface C++/Fortran original, índices por observação e Jacobianos analíticos de parâmetros e variáveis independentes. O teste verifica recuperação de beta=(2,3) a partir de (1,1), com tolerância própria de 1e-6, valores finitos e chamadas efetivas dos Jacobianos. A execução remota deste novo teste ainda deve ser conferida. Nenhum fonte original ou critério termodinâmico foi alterado.

## Importação das rotinas comuns de equilíbrio — 2026-12-02

Seis fontes de equilíbrio, reação e propriedades padrão foram recuperados da árvore completa Programas_posdoc no Drive, conferidos por tamanho, SHA-256 local e identidade de blob Git. Todos foram preservados byte a byte e registrados no manifesto de hashes. Os includes são relativos. O CMake passa a compilar a biblioteca estática equilibrium com dependências pcsaft, DIRECT, quadratura e ODRPACK. A compilação remota e a ligação por um executável de equilíbrio ainda precisam de validação. Não foram importados dados experimentais, binários ou saídas; nenhuma equação foi alterada. As derivadas de flash/bolha e os casos de equilíbrio permanecem pendentes.

## Validação funcional ODRPACK e primeiro caso de equilíbrio — 2026-12-02

A execução [46912956240](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46912956240) confirmou beta=(2,3), com 7 chamadas de valores, 3 do Jacobiano de parâmetros e 3 do Jacobiano de variáveis independentes. A execução [46913453090](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46913453090), do commit `88227e86210cdd32afbda006555cd12ad0880952`, verificou 65 arquivos e compilou equilibrium; seis de sete testes aprovados, apenas Born reprovado.

O caso water_co2 foi recuperado da origem, com main.cpp e WaterCo2Equilibrium.json preservados byte a byte. Os 37 pontos (T, P, pH experimental, pH modelado) correspondem integralmente à Tabela 7, pp. 12–14 do suplemento de Ascani et al. (2022), DOI 10.1039/D2CC02943J, que atribui medições a Peng et al. (2013), J. Supercrit. Fluids 82, 129–137. São dados publicados, não dados internos de laboratório. O JSON referencia Duan (2008). O banco standardProps.yaml é mencionado em variável não utilizada neste caso e permanece fora desta importação até verificação de proveniência.

A referência corrente local foi conferida contra o relatório bruto de 20/03/2026, SHA-256 9989cdb6c90cc2f44e41bb07d310e9c058279388bd1674132bc841a85be1e53a. Os 37 registros coincidem exatamente com o resumo, todos convergiram e registraram eletroneutralidade OK; o SHA-256 normalizado reproduz 1701b778447b2578dcd6f7cad9df5f1218a7e950ef370f6258eb42273af829f2. Só o resumo verificado, não o relatório bruto, foi transferido para tests/references/water_co2.current.json. O teste exige relatório novo e completo, 37 casos em ordem, convergência, registros de conservação e eletroneutralidade, frações finitas e compara todas as métricas do resumo com as tolerâncias locais (1e-8 absoluta, 1e-6 relativa escalada). A execução remota ainda precisa ser verificada; não se declara equivalência antes dela.

## Casos salinos NaCl e KCl — 2026-12-02

Incluídos os fontes originais water_co2_NaCl e water_co2_KCl e respectivos resumos correntes, todos byte a byte. Proveniência: Tabelas 9 e 10 do suplemento de Ascani et al. (2022), p. 15, com dados de Li et al. (2018) e Mutailipu et al. (2021), respectivamente; conferidos os três pontos NaCl (343 K, 10 bar, 1/3/5 mol/kg) e os dois KCl (298 K, 9 bar, 2/4 mol/kg). Os dois relatórios brutos locais, SHA-256 1c71bd6488c6302ac6e6bc114c74ddc9936b125b2e361711e839bd3d258adb71 e 8077fa6b39a604b9e4bf7a910dc286e84cfd4a5ada67c444f575509db8748f90, reproduzem integralmente os resumos e hashes normalizados; todos os cinco pontos convergiram e registraram eletroneutralidade OK. Os relatórios brutos ficam na origem. O comparador comum foi ampliado para verificar molalidades e frações de dez espécies, sem mudar a regra de regressão nem tolerâncias. A validação remota desses dois executáveis ainda precisa ser conferida.

## Diagnóstico de duração das regressões — 2026-12-02

A execução [46915020530](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46915020530) confirmou os hashes, compilação e ligação de water_co2; seis de oito testes aprovados, Born reprovado e water_co2 interrompido pelo limite de 600 s, sem resultado de regressão. O relatório bruto corrente do PC (SHA-256 9989cdb6c90cc2f44e41bb07d310e9c058279388bd1674132bc841a85be1e53a), consultado novamente, registra 1347 s acumulados para os 37 pontos, de 16:02:13 a 16:24:40. Portanto o limite inicial era inferior à duração observada no PC. Isso não demonstra que a execução remota necessariamente converge. O Makefile usa -O3.

Correção operacional: limites CTest de 3600 s para água–CO₂ e 1800 s por caso salino, workflow de 150 min, monitor Python com limite interno de 3500/1700 s e progresso por cabeçalhos e rodapés do relatório. Os limites são de execução, não critérios de aceitação científica. O monitor não altera o C++ e não aceita relatório incompleto. A nova execução será conferida; Born e as tolerâncias de regressão permanecem intactos.

## Bicarbonato de sódio — auditoria da referência e importação — 2026-12-02

Os 29 pontos T/P/molalidade/pH experimental/pH modelado do fonte water_co2_NaHCO3 correspondem à Tabela 8 (pp. 14–15) do suplemento de Ascani et al. (2022), que cita Li et al. (2018) e Han et al. (2011). Os três arquivos importados mantêm bytes e hashes originais. O relatório bruto corrente local (SHA-256 b7ff91dcd367290be0d10cbb9fd860536749f81edfd514c3652562294ff7881c) reproduz as 261 métricas do resumo e seu hash normalizado a5696360733d30c70ca196aa181a8b6a3ff6d4aef46e13479963419f163202c7; duração local 318 s. O banco standardProps.yaml continua apenas declarado e não utilizado nesse fonte.

Achado científico: o PC registra convergência em 29/29 casos, porém eletroneutralidade final OK em 28/29. Caso 23 (353 K, 10 bar, 1 mol/kg) registra carga -4,354996999958e-10, com tolerância original 3,242750888497e-10. Não declarar a série aprovada cientificamente ainda que a regressão numérica reproduza o PC. O comparador verifica as nove métricas por ponto e a molalidade da tabela final; reporta diferenças numéricas e falhas de eletroneutralidade separadamente. Preservados o solver e suas configurações locais analíticas. A validação remota permanece pendente.

## Aprovação das regressões iniciais e importação minG — 2026-12-02

A execução [46915575473](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46915575473) (commit 7a7c214b9b98ddafdf6b62cf510d3435d4930fb3) terminou: 72 hashes verificados, 74 arquivos verificados quanto a caminhos absolutos, 9/10 testes aprovados. Os 42 pontos água–CO₂, NaCl e KCl passaram os critérios de regressão originais. Diferenças máximas absolutas de pH: 5,369399991295154e-08, 6,28000007552032e-09 e 2,160001066897621e-10, respectivamente. Diferenças máximas absolutas das normas: 7,22721235770384e-09, 6,958787913548488e-09 e 1,2550449972779999e-11. T e P idênticos. Born foi a única falha nessa revisão. A execução anterior de água–CO₂, interrompida por tempo, não é o resultado mais recente.

O caso water_co2_minG usa os 37 pontos da Tabela 7 do suplemento de Ascani et al. (2022), com sua própria variante do JSON de reações, fonte e referência local. Os três arquivos foram importados byte a byte. O relatório bruto corrente (SHA-256 d93baee16a72befb7ae280a1943169edc8cdc5168de2c18980ffe4d3d77e2698) reproduz 148/148 métricas do resumo e o hash normalizado a05ee3b090e2413fe5f2e97e54d0f2fc305313811f3b366754de13beba8cf12f. Duração local 356 s; 37/37 convergiram segundo o solver e 37/37 passaram a eletroneutralidade. Porém os resíduos de consistência no PC são relevantes: máximo |lnQ-lnK| = 26,79942974411 (caso 15, reação 2); máximo |ln(fL/fV)| = 1,336815712148 (caso 5, H2O). Não considerar a aprovação da regressão de pH uma aprovação termodinâmica. Não foram definidos limiares novos de consistência nem modificados algoritmos. O comparador registra essas grandezas e verifica as quatro métricas originais por ponto. A execução remota está pendente. Workflow ampliado para 210 min devido ao novo alvo.

## Reorganização do CI e resultados das últimas execuções — 2026-12-02

A execução [46918311731](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46918311731) confirmou os novos limites/monitoramento: 9/10 testes aprovados; Born foi a única falha. A execução [46918745052](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46918745052) confirmou 9/11: NaHCO3 reproduziu as 261 métricas locais dentro das tolerâncias e falhou exclusivamente na eletroneutralidade do caso 23; maior diferença absoluta de pH 5,960001381311031e-10. Born permaneceu reprovado.

A execução [46919239402](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46919239402), commit `dae7330d4b8f01d34e7f1f79e2dd6e28d508cd73`, confirmou configuração e compilação/ligação, 9/12 testes aprovados. NaHCO3 reproduziu novamente as métricas, com falha de eletroneutralidade no caso 23. water_co2_minG completou 37 pontos; 29 tiveram diferença de pH acima da tolerância; máximo absoluto 0,01875343549299968 (caso 14). T e P coincidiram. Máximo remoto |lnQ-lnK| = 41,70724949982; máximo remoto |ln(fL/fV)| = 0,0007501137529489. Born manteve a divergência documentada. Assim existem três investigações abertas.

Por solicitação de continuidade após a explicação sobre notificações, o CI foi dividido em dois workflows: CI - Engineering and consolidated regressions (dois jobs independentes por categoria, com compilação integral em cada runner e segundo job dependente do primeiro) e Scientific investigations - unresolved discrepancies (job estrito). As categorias são mutuamente exclusivas e verificadas por tests/check_ci_partitions.py. Engenharia inclui 4 smoke tests; regressão consolidada inclui 5 testes (42 pontos de equilíbrio mais kij e derivadas eletrolíticas); investigação inclui 3 testes (Born, NaHCO3 e minG). Nenhuma tolerância, referência, equação, critério de aprovação ou executável original foi modificado. Não há continue-on-error, WILL_FAIL ou exclusão da suíte completa. Falha científica permanece falha no workflow separado, que executa automaticamente em alterações relevantes e aceita despacho manual. O CI principal também executa em alterações relevantes e despacho manual; commits somente de documentação não disparam novos runs. A configuração de cada workflow permanece sujeita à verificação remota. Corrigida duplicação acidental do README.

Os novos workflows foram iniciados no commit `419c9c0a5599980cb57d99cd7057f4937db422cf`: [46923334730](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46923334730) (engenharia/regressões) e [46923334651](https://github.com/fellipe-carvalho-de-oliveira/Projeto-Shell-LTFD-LRAP/actions/runs/46923334651) (investigações). Na leitura pós-publicação detectou-se duplicação residual do README, corrigida por reconstrução integral em commit exclusivamente documental, sem modificar a validação. Conferir os dois runs na retomada.

## Retomada

1. Conferir os novos workflows de engenharia/regressões e investigação científica no GitHub Actions; registrar evidência dos três grupos separadamente. Não confundir resultado verde da engenharia com aprovação científica integral.
2. Auditar e importar water_co2_NaHCO3_minG, cujo fonte, JSON e pares resumo/relatório bruto foram localizados; verificar proveniência e necessidade de standardProps.yaml. mainCo2reservoir.cpp exige referência própria. Preservar a pendência dos dados de terceiros dos casos água–tolueno–ácido acético e variante experimental de NaHCO3. Novos testes sem evidência de aprovação remota devem permanecer na categoria investigation até promoção justificada.
3. Investigar falhas científicas abertas (Born, eletroneutralidade NaHCO3 caso 23 e consistência/regressão minG). Não alterar algoritmos ou critérios de aceitação sem autorização. A regressão das métricas disponíveis não certifica equilíbrio termodinâmico.
4. Ampliar o recorte incluindo derivadas de flash/bolha, série Pabsch, Gibbs e CCE, com referências locais e execução remota.
5. Quando o login do coordenador for fornecido, conceder acesso de escrita e verificar o convite. Licença pública pendente.

Autorização reafirmada em 02/12/2026: continuar autonomamente, consultando o pesquisador somente para decisões críticas. Conferir a ponta de main e os últimos Actions a cada retomada. Atualizar esta memória quando houver evidência nova.
