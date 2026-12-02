#include "../Utilities/odrpack/odrpack.hpp"

#include <cmath>
#include <iostream>

namespace {
// Count bridge requests to ensure that the analytic callback is exercised.
int value_calls = 0;
int beta_calls = 0;
int delta_calls = 0;

// Evaluate y = beta[0] + beta[1] * x and its exact Jacobians in Fortran layout.
void linear_model(double *f, double *jacb, double *jacd, double *beta,
                  double *x, int *idx, int *ideval, int *istop, int *n,
                  int *m, int *np, int *nq, int *ldn, int *ldm, int *ldnp)
{
    (void)ldm;
    *istop = 0;
    if (*m != 1 || *np != 2 || *nq != 1 || *ldn < *n || *ldnp < 2) {
        *istop = -1;
        return;
    }

    // Check that the per-observation model indices cross the ABI correctly.
    for (int i = 0; i < *n; ++i) {
        if (idx[i] != i) {
            *istop = -1;
            return;
        }
    }

    // ODRPACK requests values and Jacobians independently via IDEVAL digits.
    if (*ideval % 10 != 0) {
        ++value_calls;
        for (int i = 0; i < *n; ++i)
            f[i] = beta[0] + beta[1] * x[i];
    }
    if ((*ideval / 10) % 10 != 0) {
        ++beta_calls;
        for (int i = 0; i < *n; ++i) {
            jacb[i] = 1.0;
            jacb[i + *ldn] = x[i];
        }
    }
    if ((*ideval / 100) % 10 != 0) {
        ++delta_calls;
        for (int i = 0; i < *n; ++i)
            jacd[i] = beta[1];
    }
}
}

int main()
{
    // Fit six exact observations of y = 2 + 3*x from a distinct initial guess.
    ODRPACK_PARAMETERS p{};
    p.N = p.MAXN = 6;
    p.M = p.MAXM = 1;
    p.NP = p.MAXNP = 2;
    p.NQ = p.MAXNQ = 1;
    p.LDWE = p.LDWD = p.N;
    p.LD2WE = p.LD2WD = 1;
    p.BETA = {1.0, 1.0};
    p.X = {{1, 2, 3, 4, 5, 6}};
    p.Y = {{5, 8, 11, 14, 17, 20}};
    p.idx = {0, 1, 2, 3, 4, 5};

    // Check recovered parameters and use of the original analytic bridge.
    const bool ok = odrpackFitWithJacobian(odr_, p, linear_model);
    std::cout << "ODRPACK beta = " << p.BETA[0] << ", " << p.BETA[1]
              << "; callbacks = " << value_calls << ", " << beta_calls
              << ", " << delta_calls << '\n';
    constexpr double tolerance = 1e-6;
    return !(ok && value_calls > 0 && beta_calls > 0 && delta_calls > 0 &&
             std::isfinite(p.BETA[0]) && std::isfinite(p.BETA[1]) &&
             std::abs(p.BETA[0] - 2.0) <= tolerance &&
             std::abs(p.BETA[1] - 3.0) <= tolerance);
}
