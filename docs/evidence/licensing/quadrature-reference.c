/* Generate comparable rules with either the historical or current implementation. */
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "Gauss-Christoffel.h"

#ifndef HISTORICAL
#include "golub_welsch.h"
#endif

/* Print full-precision nodes and weights in matching sorted order. */
static void print_rule(const char *family, int n, const double *nodes, const double *weights)
{
    for (int i = 0; i < n; ++i)
        printf("%s %d %d %.17e %.17e\n", family, n, i, nodes[i], weights[i]);
}

/* Sample the standard monic recurrences over low and higher orders. */
static int classical_rule(int hermite, int n)
{
    double alpha[64] = {0}, beta[64], nodes[64], weights[64], scratch[64];
    beta[0] = hermite ? sqrt(acos(-1.0)) : 2.0;
    for (int k = 1; k < n; ++k)
        beta[k] = hermite ? k / 2.0 : (double)(k * k) / (4 * k * k - 1);

    /* Use the same coefficients with either solver. */
#ifdef HISTORICAL
    int status;
    double tolerance = DBL_EPSILON;
    dgauss_(&n, alpha, beta, &tolerance, nodes, weights, &status, scratch);
#else
    const int status = golub_welsch(n, alpha, beta, DBL_EPSILON, nodes, weights, scratch);
#endif
    if (status != 0)
        return status;
    print_rule(hermite ? "hermite" : "legendre", n, nodes, weights);
    return 0;
}

/* Exercise the wrapper with moments of the uniform measure on [0, 1]. */
static int shifted_rule(int n)
{
    double moments[8], zeta[8], alpha[5], beta[5], nodes[4], weights[4], scratch[64];
    moment_set set = {0, moments, zeta, alpha, beta};
    for (int k = 0; k < 2 * n; ++k)
        moments[k] = 1.0 / (k + 1);

    const int status = GaussChristoffel(2 * n, &set, weights, nodes, DBL_EPSILON, scratch);
    if (status != 0)
        return status;
    print_rule("shifted-via-moments", n, nodes, weights);
    return 0;
}

/* Keep the saved data and comparison on the same deterministic sequence. */
int main(void)
{
    const int higher_orders[] = {40, 64};
    puts("# family order index node weight");
    for (int hermite = 0; hermite <= 1; ++hermite) {
        for (int n = 1; n <= 20; ++n)
            if (classical_rule(hermite, n) != 0)
                return EXIT_FAILURE;
        for (size_t i = 0; i < sizeof higher_orders / sizeof higher_orders[0]; ++i)
            if (classical_rule(hermite, higher_orders[i]) != 0)
                return EXIT_FAILURE;
    }
    for (int n = 1; n <= 4; ++n)
        if (shifted_rule(n) != 0)
            return EXIT_FAILURE;
    return EXIT_SUCCESS;
}
