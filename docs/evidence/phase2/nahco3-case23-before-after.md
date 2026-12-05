# NaHCO3 caso 23 (eletroneutralidade): antes/depois (Fase 2.2, 2026-12-05)

Antes (a4d0d0c): solver encerrava com ‖eqs‖<1e-8; carga final -4.356630126101e-10 > tol 3.2427509e-10 (FALHOU); pH final 7.000756529555; ‖eqs‖ 5.36e-9.

Depois: convergência exige também |q| <= max(1e-10, 1e-8*sum|q_i| n_i).
```
Carga liquida no solver: -6.938893903907e-18
	pH final: 7.000756518773e+00
[Conservação] Diferença (final - inicial): C = 1.387778780781e-17, H = -2.220446049250e-16, O = 0.000000000000e+00
[ELETRONEUTRALIDADE] OK: carga líquida (salt) = -7.372574772901e-18 (tol = 3.242750844947e-10).
IterExt 2, Nº iterInt: 1: Norm(vars) = 0.000000e+00, Norm(eqs) = 2.015811e-12
```
