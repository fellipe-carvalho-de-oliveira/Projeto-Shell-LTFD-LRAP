#include "direct.h"
#include <math.h>
#include <stdio.h>

/* Use a bounded convex objective with a known, non-central minimum. */
static double objective(int n, const double *x, int *undefined_flag, void *data)
{
    (void)n;
    (void)data;
    *undefined_flag = 0;
    const double dx = x[0] - 0.23;
    const double dy = x[1] + 0.37;
    return dx * dx + dy * dy;
}

int main(void)
{
    /* Verify the standalone DIRECT implementation, not a thermodynamic regression. */
    const double lower[2] = {-1.0, -1.0};
    const double upper[2] = {1.0, 1.0};
    double x[2] = {0.0, 0.0};
    double value = HUGE_VAL;
    int force_stop = 0;
    const direct_return_code rc = direct_optimize(objective, NULL, 2, lower, upper,
        x, &value, 3000, 500, 0.0, 0.0, 1e-4, 0.0, 0.0, 0.0,
        &force_stop, DIRECT_UNKNOWN_FGLOBAL, DIRECT_UNKNOWN_FGLOBAL_RELTOL,
        NULL, DIRECT_GABLONSKY);
    printf("DIRECT status=%d, x=(%.12g, %.12g), objective=%.12g\n", rc, x[0], x[1], value);
    return rc > 0 && isfinite(value) && value <= 1e-6 &&
        fabs(x[0] - 0.23) <= 1e-3 && fabs(x[1] + 0.37) <= 1e-3 ? 0 : 1;
}
