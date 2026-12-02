#include "autoquad.h"
#include <math.h>
#include <stdio.h>

static int integrand(double x, double *f)
{
    f[0] = x*x;
    return 0;
}

int main(void)
{
    double precision = 1e-10, result = 0, scratch[66] = {0};
    const int rc = quad(1, 0, 1, integrand, &precision, NQUAD, &result, scratch);
    const double error = fabs(result - 1.0/3.0);
    printf("quad status=%d integral=%.15g error=%.15g\n", rc, result, error);
    return rc == 0 && isfinite(result) && error <= 1e-10 ? 0 : 1;
}
