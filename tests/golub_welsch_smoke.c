#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "Gauss-Christoffel.h"
#include "golub_welsch.h"

/* Compare the order-five rules with NIST DLMF tables 3.5.1 and 3.5.10. */
static int check_table(int hermite, const double *nodes, const double *weights)
{
    static const double abscissas[2][3] = {
        {0.0, 0.538469310105683, 0.906179845938664},
        {0.0, 0.958572464613819, 2.02018287045609}
    };
    static const double masses[2][3] = {
        {0.568888888888889, 0.478628670499366, 0.236926885056189},
        {0.945308720482942, 0.393619323152241, 0.0199532420590459}
    };
    for (int i = 0; i < 5; ++i) {
        const int index = abs(i - 2);
        const double expected_node = i < 2 ? -abscissas[hermite][index] : abscissas[hermite][index];
        const double expected_weight = masses[hermite][index];
        if (fabs(nodes[i] - expected_node) > 1e-14 ||
            fabs(weights[i] - expected_weight) > 1e-14 * expected_weight)
            return 0;
    }
    return 1;
}

/* Check ordering, positivity, and integration of every monomial through 2n-1. */
static int check_rule(int hermite, int n)
{
    double alpha[64] = {0}, beta[64], nodes[64], weights[64], scratch[64];
    long double powers[64];
    const long double mass = hermite ? sqrtl(acosl(-1.0L)) : 2.0L;
    beta[0] = (double)mass;
    for (int k = 1; k < n; ++k)
        beta[k] = hermite ? k / 2.0 : (double)(k * k) / (4 * k * k - 1);

    if (golub_welsch(n, alpha, beta, DBL_EPSILON, nodes, weights, scratch) != 0)
        return 0;
    for (int i = 0; i < n; ++i) {
        if (!isfinite(nodes[i]) || !(weights[i] > 0.0) || !isfinite(weights[i]) ||
            (i > 0 && !(nodes[i - 1] < nodes[i])))
            return 0;
        powers[i] = weights[i];
    }
    if (n == 5 && !check_table(hermite, nodes, weights))
        return 0;

    /* Scale odd (zero) moments by the absolute sum before cancellation. */
    long double even_moment = mass;
    for (int k = 0; k < 2 * n; ++k) {
        long double sum = 0.0L, magnitude = 0.0L;
        for (int i = 0; i < n; ++i) {
            sum += powers[i];
            magnitude += fabsl(powers[i]);
            powers[i] *= nodes[i];
        }
        const int odd = k % 2;
        if (!odd && k > 0)
            even_moment = hermite ? even_moment * (k - 1) / 2.0L : mass / (k + 1);
        const long double expected = odd ? 0.0L : even_moment;
        const long double scale = odd ? magnitude : even_moment;
        if (fabsl(sum - expected) > 1e-13L * scale) {
            fprintf(stderr, "family=%d n=%d degree=%d relative moment error=%.3Le\n",
                    hermite, n, k, fabsl(sum - expected) / scale);
            return 0;
        }
    }
    return 1;
}

/* Verify invalid recurrences and exercise a Jacobi block whose squares overflow. */
static int check_edge_cases(void)
{
    double nodes[2], weights[2], scratch[2];
    const double alpha[] = {0.0, 0.0}, beta[] = {1.0, DBL_MAX};
    const double zero[] = {1.0, 0.0}, negative[] = {1.0, -1.0}, bad_mass[] = {0.0, 1.0};
    const double nan_alpha[] = {0.0, NAN}, inf_beta[] = {1.0, INFINITY};
    const double mixed_scale[] = {0.0, DBL_MAX};
    const double radius = sqrt(DBL_MAX);
    return golub_welsch(0, alpha, beta, DBL_EPSILON, nodes, weights, scratch) == -1 &&
           golub_welsch(-1, alpha, beta, DBL_EPSILON, nodes, weights, scratch) == -1 &&
           golub_welsch(2, NULL, beta, DBL_EPSILON, nodes, weights, scratch) == -1 &&
           golub_welsch(2, nan_alpha, beta, DBL_EPSILON, nodes, weights, scratch) == -1 &&
           golub_welsch(2, alpha, bad_mass, DBL_EPSILON, nodes, weights, scratch) == -2 &&
           golub_welsch(2, alpha, zero, DBL_EPSILON, nodes, weights, scratch) == -2 &&
           golub_welsch(2, alpha, negative, DBL_EPSILON, nodes, weights, scratch) == -2 &&
           golub_welsch(2, alpha, inf_beta, DBL_EPSILON, nodes, weights, scratch) == -2 &&
           golub_welsch(2, alpha, beta, DBL_EPSILON, nodes, weights, scratch) == 0 &&
           fabs(nodes[0] / radius + 1.0) < 1e-14 && fabs(nodes[1] / radius - 1.0) < 1e-14 &&
           fabs(weights[0] - 0.5) < 1e-14 && fabs(weights[1] - 0.5) < 1e-14 &&
           golub_welsch(2, mixed_scale, beta, DBL_EPSILON, nodes, weights, scratch) == 0 &&
           fabs(nodes[0] + 1.0) < 1e-14 && nodes[1] == DBL_MAX &&
           fabs(weights[0] - 1.0) < 1e-14 && fabs(weights[1] * DBL_MAX - 1.0) < 1e-14;
}

/* Preserve the splitting and equal weights of two nearly coincident nodes. */
static int check_close_nodes(void)
{
    const double alpha[] = {1.0, 1.0};
    const double beta[] = {1.0, DBL_EPSILON * DBL_EPSILON};
    double nodes[2], weights[2], scratch[2];
    return golub_welsch(2, alpha, beta, DBL_EPSILON, nodes, weights, scratch) == 0 &&
           nodes[0] == 1.0 - DBL_EPSILON && nodes[1] == 1.0 + DBL_EPSILON &&
           fabs(weights[0] - 0.5) <= DBL_EPSILON &&
           fabs(weights[1] - 0.5) <= DBL_EPSILON;
}

/* Resolve an extreme Jacobi block with a subnormal node and tail weight. */
static int check_subnormal_tail(void)
{
    const double alpha[] = {0.0, DBL_MAX};
    const double beta[] = {DBL_MAX, 0.125};
    const double tail = beta[1] / DBL_MAX;
    double nodes[2], weights[2], scratch[2];
    return golub_welsch(2, alpha, beta, DBL_EPSILON, nodes, weights, scratch) == 0 &&
           nodes[0] < 0.0 && nodes[1] == DBL_MAX &&
           weights[0] == DBL_MAX && weights[1] > 0.0 &&
           fabs(nodes[0] / tail + 1.0) < 1e-14 &&
           fabs(weights[1] / tail - 1.0) < 1e-14;
}

/* Check the C wrapper's moment inversion and its error forwarding. */
static int check_wrapper(void)
{
    double moments[] = {1.0, 0.5, 1.0 / 3.0, 0.25};
    double zeta[4], alpha[3], beta[3], nodes[2], weights[2], scratch[16];
    moment_set set = {0, moments, zeta, alpha, beta};
    const double offset = sqrt(1.0 / 12.0);
    if (GaussChristoffel(1, &set, weights, nodes, DBL_EPSILON, scratch) != -1 ||
        GaussChristoffel(4, &set, weights, nodes, DBL_EPSILON, scratch) != 0 ||
        set.Nrealizable != 4 ||
        fabs(nodes[0] - (0.5 - offset)) >= 1e-14 || fabs(nodes[1] - (0.5 + offset)) >= 1e-14 ||
        fabs(weights[0] - 0.5) >= 1e-14 || fabs(weights[1] - 0.5) >= 1e-14)
        return 0;

    /* A point mass has a realizable prefix for a single-node rule. */
    moments[2] = 0.25;
    moments[3] = 0.125;
    return GaussChristoffel(4, &set, weights, nodes, DBL_EPSILON, scratch) == 0 &&
           set.Nrealizable == 2 && nodes[0] == 0.5 && weights[0] == 1.0;
}

/* Run the table, exactness, input, and C integration checks in Release too. */
int main(void)
{
    const int orders[] = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12,
                          13, 14, 15, 16, 17, 18, 19, 20, 40, 64};
    for (int hermite = 0; hermite <= 1; ++hermite) {
        for (size_t i = 0; i < sizeof orders / sizeof orders[0]; ++i) {
            const int n = orders[i];
            if (!check_rule(hermite, n)) {
                fprintf(stderr, "Gaussian rule check failed for family=%d n=%d\n", hermite, n);
                return EXIT_FAILURE;
            }
        }
    }
    /* Report each two-node regression separately. */
    const int close_nodes = check_close_nodes();
    const int subnormal_tail = check_subnormal_tail();
    if (!close_nodes)
        fputs("Gaussian nearly coincident node check failed\n", stderr);
    if (!subnormal_tail)
        fputs("Gaussian subnormal tail check failed\n", stderr);
    if (!close_nodes || !subnormal_tail)
        return EXIT_FAILURE;

    if (!check_edge_cases() || !check_wrapper()) {
        fputs("Gaussian input, scaling, or wrapper check failed\n", stderr);
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
