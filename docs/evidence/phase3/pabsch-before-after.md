# Promoção Pabsch: antes/depois (Fase 3, 2026-12-05)

Antes (a4d0d0c, ctest baseline): pabsch_water_co2_na_cl e pabsch_water_co2_k_cl reprovados (critério de passo quadrado, 8/47 e 11/37 pontos); demais séries aprovadas apenas por status declarado, sem verificação independente de isofugacidade (113/249 pontos fora dos limites físicos, 18/18 binários).

Depois: parada física + local-polish no código de produção. Saída dos verificadores (tests/pabsch_policy.py):

```
Physical policy: 24 points, max iterations=21, maxima={'fugacity': 6.082663539519473e-11, 'closure': 2.220446049250313e-16, 'pressure': 6.391649431947144e-10, 'charge': 0.0}
Physical policy: 47 points, max iterations=17, maxima={'fugacity': 9.476764078336641e-11, 'closure': 1.3922196728799463e-13, 'pressure': 9.21176912527244e-10, 'charge': 0.0}
Physical policy: 37 points, max iterations=16, maxima={'fugacity': 9.836709224941842e-11, 'closure': 1.31117339208231e-13, 'pressure': 9.181677640413e-10, 'charge': 0.0}
Physical policy: 20 points, max iterations=17, maxima={'fugacity': 9.964828961983585e-11, 'closure': 1.1102230246251565e-16, 'pressure': 7.551916869630304e-10, 'charge': 0.0}
Physical policy: 8 points, max iterations=12, maxima={'fugacity': 7.441862143880984e-11, 'closure': 2.220446049250313e-16, 'pressure': 4.635576367206795e-10, 'charge': 0.0}
Maximum absolute xCO2 difference against historical worksheet: 9.999999994736442e-10
Binary physical policy: 18 points, max iterations=16, maxima={'fugacity': 9.554179669635232e-11, 'pressure': 9.929559396937293e-10, 'balance': 1.1102230246251565e-16}
Physical policy: 8 points, max iterations=19, maxima={'fugacity': 7.903097620776123e-11, 'closure': 1.1102230246251565e-16, 'pressure': 9.583218663067328e-10, 'charge': 0.0}
Physical policy: 4 points, max iterations=12, maxima={'fugacity': 9.15573172832751e-11, 'closure': 1.1102230246251565e-16, 'pressure': 7.547082958581086e-10, 'charge': 0.0}
Physical policy: 3 points, max iterations=10, maxima={'fugacity': 9.349068741393296e-11, 'closure': 1.1102230246251565e-16, 'pressure': 5.424976023959971e-10, 'charge': 0.0}
Physical policy: 80 points, max iterations=10, maxima={'fugacity': 9.607304535252936e-11, 'closure': 2.220446049250313e-16, 'pressure': 9.875228412781212e-10, 'charge': 0.0}
Maximum absolute xCO2 difference against historical worksheet: 9.999999994736442e-10
Binary physical policy: 18 points, max iterations=16, maxima={'fugacity': 9.554179669635232e-11, 'pressure': 9.929559396937293e-10, 'balance': 1.1102230246251565e-16}
```

Todos os 10 testes Pabsch aprovados; 249/249 condições com parada física explícita; a varredura reproduz os 40 valores históricos (diferença máxima de tabela ≤ tolerâncias salvas). CCE, gibbs_binary_bundled e demais consumidores idênticos ao baseline (a política do flash é opt-in via FlashOpts::PhysicalStopPolicy; sem ela o CCE mudava de beta≈0 para beta=1).
