#include "golub_welsch.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace {

constexpr double scale_down = 0.125;
constexpr double scale_threshold = std::numeric_limits<double>::max() * scale_down;

// Compare the coupling with a tolerance relative to both adjacent diagonals.
bool negligible_edge(int i, const double *diagonal, const double *edge,
                     double tolerance) noexcept
{
    const double left = std::abs(diagonal[i]);
    const double right = std::abs(diagonal[i + 1]);
    const double coupling = std::abs(edge[i]);

    // Skip square roots when even the larger diagonal rules out a split.
    return coupling <= tolerance * std::max(left, right) &&
           coupling <= tolerance * (std::sqrt(left) * std::sqrt(right));
}

// Diagonalize an isolated 2x2 block with a single closed-form rotation.
void solve_pair(double *diagonal, double coupling, double *first_row, double scale) noexcept
{
    // Equal diagonals need a 45-degree rotation even for tiny couplings.
    const double left = diagonal[0];
    const double right = diagonal[1];
    double tangent = std::copysign(1.0, coupling);
    // Unequal diagonals determine the angle through their gap.
    if (left != right) {
        // Leave headroom for the gap and norm when the diagonal is large.
        const double block_scale =
            std::max(std::abs(left), std::abs(right)) > scale_threshold ? scale_down : 1.0;
        double gap = right * block_scale - left * block_scale;
        double cross = coupling * block_scale;

        // Bring a subnormal gap and coupling into the normal range.
        if (std::max(std::abs(gap), std::abs(cross)) < std::numeric_limits<double>::min()) {
            constexpr double scale_up = 1.0 / std::numeric_limits<double>::epsilon();
            gap *= scale_up;
            cross *= scale_up;
        }

        // Use the bounded root of the rotation equation to avoid cancellation.
        const double denominator = 0.5 * (std::abs(gap) + std::hypot(gap, 2.0 * cross));
        tangent = (cross / denominator) * std::copysign(1.0, gap);
    }

    // Apply the eigenvalue corrections in the output scale to retain subnormals.
    const double unscaled_coupling = coupling / scale;
    diagonal[0] = std::fma(-tangent, unscaled_coupling, left / scale);
    diagonal[1] = std::fma(tangent, unscaled_coupling, right / scale);

    // Rotate the accumulated first eigenvector row using the same angle.
    const double c = 1.0 / std::sqrt(1.0 + tangent * tangent);
    const double s = c * tangent;
    const double left_component = first_row[0];
    const double right_component = first_row[1];
    first_row[0] = c * left_component - s * right_component;
    first_row[1] = s * left_component + c * right_component;
}

// Chase one bulge from right to left via Givens similarities G^T J G.
void ql_sweep(int first, int last, double *diagonal, double *edge,
              double *first_row) noexcept
{
    // Use the leading 2x2 eigenvalue nearest diagonal[first] as the shift.
    const double half_gap = (diagonal[first + 1] - diagonal[first]) * 0.5;
    const double coupling = edge[first];
    const double denominator = std::abs(half_gap) + std::hypot(half_gap, coupling);
    const double correction = std::copysign(coupling * (coupling / denominator), half_gap);
    double x = (diagonal[last] - diagonal[first]) + correction;
    double y = edge[last - 1];

    // Chase the bulge through adjacent Jacobi entries.
    for (int i = last - 1; i >= first; --i) {
        // Rotate (y, x) to (0, radius) in the column to the right.
        const double radius = std::hypot(x, y);
        if (radius == 0.0)
            break;
        double c = x / radius;
        double s = -y / radius;
        // Normalize before dividing by a radius in the subnormal range.
        if (radius < std::numeric_limits<double>::min()) {
            const double scale = std::max(std::abs(x), std::abs(y));
            const double scaled_x = x / scale;
            const double scaled_y = y / scale;
            const double norm = std::hypot(scaled_x, scaled_y);
            c = scaled_x / norm;
            s = -scaled_y / norm;
        }
        // Write back the settled coupling to the right.
        if (i < last - 1)
            edge[i + 1] = radius;

        // Apply the similarity to the 2x2 principal block.
        const double cross = edge[i];
        const double gap = diagonal[i + 1] - diagonal[i];
        const double cs = c * s;
        const double change = s * (s * gap) + 2.0 * cs * cross;
        diagonal[i] += change;
        diagonal[i + 1] -= change;
        edge[i] = (c * c - s * s) * cross + cs * gap;

        // Accumulate only the first eigenvector row.
        const double left = first_row[i];
        const double right = first_row[i + 1];
        first_row[i] = c * left + s * right;
        first_row[i + 1] = c * right - s * left;
        // Pass the bulge left for the next rotation.
        if (i > first) {
            y = -s * edge[i - 1];
            edge[i - 1] *= c;
            x = edge[i];
        }
    }
}

} // namespace

// Apply Golub–Welsch using the outputs as the diagonal and eigenvector row.
extern "C" int golub_welsch(int n, const double *alpha, const double *beta,
                            double tolerance, double *out_nodes, double *out_weights,
                            double *scratch) noexcept
{
    // Validate the recurrence mass, tolerance, and buffers.
    if (n <= 0 || !alpha || !beta || !out_nodes || !out_weights || !scratch)
        return -1;
    if (!(tolerance >= 0.0) || !std::isfinite(tolerance))
        return -1;
    if (!(beta[0] > 0.0) || !std::isfinite(beta[0]))
        return -2;

    // Leave headroom for QL sweeps. Smaller rules scale the rotation locally.
    double scale = 1.0;
    for (int i = 0; i < n; ++i) {
        if (!std::isfinite(alpha[i]))
            return -1;
        if (n > 2 && std::abs(alpha[i]) > scale_threshold)
            scale = scale_down;
        if (i > 0 && (!(beta[i] > 0.0) || !std::isfinite(beta[i])))
            return -2;
    }

    // Build Jacobi's tridiagonal and initialize the first row of the identity.
    for (int i = 0; i < n; ++i) {
        out_nodes[i] = alpha[i] * scale;
        out_weights[i] = 0.0;
    }
    for (int i = 0; i < n - 1; ++i)
        scratch[i] = std::sqrt(beta[i + 1]) * scale;
    out_weights[0] = 1.0;

    // Converge the leading entries of each active block.
    constexpr int sweep_limit = 64;
    for (int first = 0; first < n; ++first) {
        // Bound the number of sweeps spent on the current leading eigenvalue.
        for (int sweep = 0; ; ++sweep) {
            int last = first;
            // Find the right boundary, keeping an isolated leading pair coupled.
            for (; last < n - 1 && scratch[last] != 0.0; ++last) {
                // Keep both entries when only a terminal pair remains.
                if (last == first && last == n - 2) {
                    ++last;
                    break;
                }
                // Stop at the first relative cut, subject to the pair check.
                if (negligible_edge(last, out_nodes, scratch, tolerance)) {
                    // Defer the interior cut of a pair with a negligible right edge.
                    if (last == first && negligible_edge(last + 1, out_nodes, scratch, tolerance))
                        ++last;
                    break;
                }
            }
            // Zero the coupling at the active-block boundary so the block deflates exactly.
            // Cuts are backward stable: the result is exact for a matrix within `tolerance`.
            if (last < n - 1)
                scratch[last] = 0.0;

            // Restore the original scale as soon as a node leaves the active block.
            if (last == first) {
                out_nodes[first] /= scale;
                break;
            }
            // Resolve the pair without a residual from a QL update.
            if (last == first + 1) {
                solve_pair(out_nodes + first, scratch[first], out_weights + first, scale);
                ++first;
                break;
            }

            // Larger blocks still need a QL sweep before retrying deflation.
            if (sweep == sweep_limit)
                return first + 1;
            ql_sweep(first, last, out_nodes, scratch, out_weights);
        }
    }

    // Square the first components against the mass, retaining tiny tail weights.
    for (int i = 0; i < n; ++i) {
        if (!std::isfinite(out_nodes[i]))
            return i + 1;
        const double component = std::min(std::abs(out_weights[i]), 1.0);
        out_weights[i] = (beta[0] * component) * component;
    }

    // Sort in place while keeping each node paired with its weight.
    for (int i = 1; i < n; ++i) {
        const double node = out_nodes[i];
        const double weight = out_weights[i];
        int pos = i;
        // Shift larger nodes and weights together to make room for this pair.
        for (; pos > 0 && node < out_nodes[pos - 1]; --pos) {
            out_nodes[pos] = out_nodes[pos - 1];
            out_weights[pos] = out_weights[pos - 1];
        }
        out_nodes[pos] = node;
        out_weights[pos] = weight;
    }
    return 0;
}
