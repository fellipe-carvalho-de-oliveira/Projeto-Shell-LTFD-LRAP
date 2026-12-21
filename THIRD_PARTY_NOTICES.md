# Third-party components and data

The project-owned code is distributed under the BSD 3-Clause License ([LICENSE](LICENSE)). The components and data below come from other authors. They keep their own licenses and notices, which are preserved unchanged in the repository; the BSD license does not relicense them.

## Code

| Component | Location | License | Notices |
|---|---|---|---|
| NLopt 2.7.1 (upstream commit `09b3c2a6da71cabcb98d2c8facc6b83d2321ed71`) | `third_party/nlopt/` | LGPL-2.1-or-later (combined library) | `third_party/nlopt/COPYING`, `LGPL-2.1.txt`, `IMPORT.md` |
| DIRECT global optimizer | `Utilities/direct/` | MIT-style notice | `Utilities/direct/COPYING`, `AUTHORS`, `NLOPT-COPYRIGHT` |
| ODRPACK 2.01 (NIST): `d_odr.f`, `d_lpkbls.f`, `d_mprec.f` | `Utilities/odrpack/` | Public-domain NIST software; original author notices | Files in the directory |
| AUTOQUAD integrator and orthogonal polynomial routines by Paulo L. C. Lage: `autoquad.c`, `autoquad.h`, `quad.c`, `Gauss-Christoffel.c`, `Gauss-Christoffel.h`, `KDFs.c`, `KDFs.h` | `Utilities/ortho_poly_routines/` | BSD 3-Clause, by permission of the author (granted December 2026) | Files in the directory |
| ORTHPOL, ACM TOMS Algorithm 726 (W. Gautschi, 1994): `dcheb.f`, `dgauss.f`, `drecur.f` | `Utilities/ortho_poly_routines/` | ACM Software License Agreement (noncommercial). **Scheduled for removal before public release.** | `dcheb.f` and `dgauss.f` match the Netlib distribution exactly; `drecur.f` has a comment-only change |
| `d1mach.f` (SBDART/DISORT adaptation of the machine-constants routine) and `ErrMsg.f` (DISORT ErrPack rev. 2.1, apparently via SBDART) | `Utilities/ortho_poly_routines/` | Historical license unconfirmed. **Scheduled for removal before public release.** | Local SBDART RCS header dated 2000-07-13 |
| `imtql2.for` (EISPACK IMTQL2 with a replacement `pythag`) | `Utilities/ortho_poly_routines/` | Original EISPACK code in the public domain; authorship of local modifications unconfirmed. **Scheduled for removal before public release.** | Unused by the project |

The audit of these routines and the replacement plan are recorded in [docs/evidence/licensing/audit-fortran-ortho-poly-2026-12-21.md](docs/evidence/licensing/audit-fortran-ortho-poly-2026-12-21.md) and [docs/plano-publicacao-joss.md](docs/plano-publicacao-joss.md).

The ODRPACK wrappers in the same directory (`odrfit.f`, `odrpack.cpp`, `odrpack.hpp`, `odrpack_user_jacobian.cpp`, `odrpack_user_jacobian.hpp`) were written by Fellipe Carvalho de Oliveira and are covered by the project's BSD 3-Clause License.

NLopt is built as a separate shared library and linked dynamically, which keeps the LGPL obligations limited to the NLopt sources themselves.

## Data

### Standard-state properties (`databases/pcsaft/standardProps.yaml`)

The standard-state Gibbs energy and enthalpy of formation, the reference heat capacity and the heat-capacity coefficients `a`, `b`, `c` of the 92 records are taken from Table 3 of:

> A. M. M. Leal, T. Tambach, D. Volpatto, X. Liang, P. L. Fosbøl, K. Thomsen (2024). *Using Reaktoro for mineral and gas solubility calculations with the Extended UNIQUAC model*. ChemRxiv preprint. https://doi.org/10.26434/chemrxiv-2024-b2hhb

Those values are the Extended UNIQUAC standard-state parameters developed by K. Thomsen and co-workers (CERE, DTU). In the YAML file, `G_r` and `H_r` are converted from kJ/mol to J/mol, the pressure-correction parameters α and β of the table are omitted, and species are renamed to the project's conventions (`H2O` → `Water2B(l)`, `Ice` → `Water2B(s)`, `H2O(g)` → `Water2B(g)`, `CO2` → `CO2_induced(l)` and `CO2_induced(aq)`, `CO2(g)` → `CO2_induced(g)`, phase suffixes `(aq)`, `(s)`, `(g)`).

The preprint is licensed CC BY-NC-ND 4.0. The adapted YAML file is excluded from distribution. Obtain Table 3 from the original source and prepare a local file using the [placeholder schema](databases/pcsaft/standardProps.example.yaml) and [usage instructions](docs/USAGE.md#external-standard-state-data). Place it at `databases/pcsaft/standardProps.yaml` or set `LTFD_STANDARD_PROPS` to its absolute path. Users should cite Leal et al. (2024) and the original Extended UNIQUAC references therein.

### Experimental and reference data

Data used in the examples and tests (Pabsch et al. 2020; Ascani et al. 2022; Peng et al. 2013; Ziegenfuss and Maurer 1994; Gross and Sadowski 2001/2002; Duan and Li 2008) are cited at the point of use in the README and in the example sources.
