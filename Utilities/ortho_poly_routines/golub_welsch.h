#ifndef GOLUB_WELSCH_H
#define GOLUB_WELSCH_H

#ifdef __cplusplus
extern "C" {
#endif

/* Compute a Gaussian rule from the monic recurrence. beta[0] is the mass.
 * tolerance is a finite, nonnegative relative deflation threshold.
 * Each array has n elements and must be disjoint. scratch stores the
 * tridiagonal off-diagonal. Outputs are usable on success only.
 * Returns 0 on success, -1 for invalid size/pointers/alpha/tolerance, -2
 * for invalid beta (all must be positive and finite), or the one-based
 * index of the eigenvalue that failed to converge or is nonfinite,
 * in solver order before sorting.
 */
int golub_welsch(int n, const double *alpha, const double *beta,
                 double tolerance, double *out_nodes, double *out_weights, double *scratch)
#ifdef __cplusplus
    noexcept
#endif
    ;

#ifdef __cplusplus
}
#endif

#endif
