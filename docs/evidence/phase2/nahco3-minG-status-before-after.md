# NaHCO3_minG: status NLopt (Fase 2.3, 2026-12-05)

Antes (a4d0d0c): ftol_abs=1e-12 com G ~ -1.9e4 J (relativo 5e-17, abaixo do épsilon). SLSQP retornava roundoff-limited e o ponto era reportado com Status NLopt -4 (pontos 9 e 20).
Depois: ftol_rel=1e-12 (mesmo SLSQP, mesmos limites e restrições).

```
Antes, ponto 9: Status -4, G=-1.933067366935e+04, Max|restricao|=2.2e-16, pH 4.131114624129
Depois, ponto 9: Status 3, G=-1.933067366935e+04, Max|restricao|=2.2e-16, pH 4.131114624129 (37 avaliações; antes 151)
Depois, ponto 20: Status 3, G=-2.003918219477e+04, Max|restricao|=2.2e-16, pH 5.887243353571 (105 avaliações)
```

> **Superado em 2026-12-05:** a mudança global para `ftol_rel` descrita acima foi substituída por um reinício do SLSQP apenas após parada por arredondamento; ver [naHCO3-minG-before-after.md](naHCO3-minG-before-after.md).
