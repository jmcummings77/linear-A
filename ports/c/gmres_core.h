#ifndef LINEAR_A_GMRES_CORE_H
#define LINEAR_A_GMRES_CORE_H

#include "sparse_core.h"
#include "ilu_core.h"
#include <float.h>

typedef struct {
    double *x, *residuals, *estimated_residuals, *iterates;
    size_t *restarts;
    size_t size, iterations, restart_count;
    int reason;
} la_gmres_result;

static inline void la_gmres_free(la_gmres_result *r) {
    if (!r) return;
    free(r->x);
    free(r->residuals);
    free(r->estimated_residuals);
    free(r->iterates);
    free(r->restarts);
    memset(r, 0, sizeof(*r));
}

static inline int la_gmres_finite(size_t n, const double *v) {
    for (size_t i = 0; i < n; i++) {
        if (!isfinite(v[i])) return 0;
    }
    return 1;
}

/* Basis vectors are contiguous blocks of n entries. The Hessenberg matrix H
   has m columns in row-major order. Both Gram-Schmidt passes contribute to H. */
static inline void la_gmres_reorthogonalize(size_t n, size_t m, size_t column,
                                           const double *basis, double *work, double *h) {
    for (int pass = 0; pass < 2; pass++) {
        for (size_t k = 0; k <= column; k++) {
            const double *direction = basis + k * n;
            double projection = la_sparse_dot(n, direction, work);
            h[k * m + column] += projection;
            for (size_t i = 0; i < n; i++) {
                work[i] -= projection * direction[i];
            }
        }
    }
}

/* Apply the Givens rotations from the previous columns to the newest one. */
static inline void la_gmres_apply_previous_rotations(size_t m, size_t column, double *h,
                                                     const double *cosines, const double *sines) {
    for (size_t row = 0; row < column; row++) {
        size_t top = row * m + column;
        size_t bottom = top + m;
        double rotated = cosines[row] * h[top] + sines[row] * h[bottom];
        h[bottom] = -sines[row] * h[top] + cosines[row] * h[bottom];
        h[top] = rotated;
    }
}

/* Solve the leading triangular system without changing the rotated RHS.
   A zero pivot signals breakdown. */
static inline int la_gmres_back_substitute(size_t m, size_t column, const double *h,
                                           const double *rhs, double *coefficients) {
    memcpy(coefficients, rhs, (column + 1) * sizeof(double));
    for (size_t remaining = column + 1; remaining > 0; remaining--) {
        size_t row = remaining - 1;
        double diagonal = h[row * m + row];
        if (diagonal == 0) return 1;
        double sum = 0;
        for (size_t k = row + 1; k <= column; k++) {
            sum += h[row * m + k] * coefficients[k];
        }
        coefficients[row] = (coefficients[row] - sum) / diagonal;
    }
    return 0;
}

/* Form x_start + M^-1 V y. ILU needs the entire combination V y before its
   triangular solves, whereas Jacobi can divide each component immediately. */
static inline int la_gmres_candidate(size_t n, size_t column, const double *basis,
                                     const double *coefficients, const double *cycle_start,
                                     const double *diagonal, const la_ilu0 *preconditioner,
                                     double *candidate) {
    for (size_t i = 0; i < n; i++) {
        double sum = 0;
        for (size_t k = 0; k <= column; k++) {
            sum += basis[k * n + i] * coefficients[k];
        }
        candidate[i] = preconditioner ? sum : cycle_start[i] + sum / diagonal[i];
    }
    if (preconditioner) {
        if (la_ilu0_apply(preconditioner, candidate, n, candidate)) return 1;
        for (size_t i = 0; i < n; i++) candidate[i] += cycle_start[i];
    }
    return 0;
}

static inline int la_csr_gmres_preconditioned(
    const la_csr *a, const double *b, size_t count, size_t restart, double rtol, double atol,
    size_t limit, int jacobi, int capture, const la_ilu0 *preconditioner, la_gmres_result *out) {
    /* Input and allocation errors use the function's return code. Solver stops
       return a result with the last accepted state and one of these reasons. */
    enum { converged = 0, iteration_limit = 1, breakdown = 2, nonfinite = 3, stagnation = 4 };

    if (!out || out->x || out->residuals || out->estimated_residuals || out->iterates ||
        out->restarts || out->size || out->iterations || out->restart_count || out->reason) {
        return 1;
    }
    int code = la_csr_validate(a);
    if (code) return code;
    size_t n = a->rows;
    size_t m = restart;
    if (m > n) m = n;
    if (m > limit) m = limit;

    if (n != a->cols || count != n || (!b && n) || restart < 1 || restart > 1024 ||
        limit > 100000 || !isfinite(rtol) || rtol < 0 || rtol >= 1 || !isfinite(atol) ||
        atol < 0 || (jacobi != 0 && jacobi != 1) || (capture != 0 && capture != 1) ||
        !la_gmres_finite(n, b)) {
        return 1;
    }
    if (preconditioner && (jacobi || la_ilu0_validate(preconditioner) ||
                           preconditioner->factors.rows != n)) {
        return 1;
    }
    if (!la_sparse_count(n, 8 * sizeof(double)) || n > SIZE_MAX / (m + 1) / sizeof(double) ||
        (capture && n > SIZE_MAX / (limit + 1) / sizeof(double))) {
        return 2;
    }

    /* Allocate once and reuse the workspace for all restart cycles. */
    double *work = (double *)calloc(n ? n * 8 : 1, sizeof(double));
    double *basis = (double *)calloc(n ? (m + 1) * n : 1, sizeof(double));
    double *h = (double *)calloc((m + 1) * (m ? m : 1), sizeof(double));
    double *cosines = (double *)calloc(m + 1, sizeof(double));
    double *sines = (double *)calloc(m + 1, sizeof(double));
    double *rhs = (double *)calloc(m + 1, sizeof(double));
    double *coefficients = (double *)calloc(m + 1, sizeof(double));
    if (!work || !basis || !h || !cosines || !sines || !rhs || !coefficients) {
        code = 2;
        goto cleanup;
    }
    {
        double *residual = work;
        double *cycle_start = residual + n;
        double *arnoldi = cycle_start + n;
        double *direction = arnoldi + n;
        double *candidate = direction + n;
        double *product = candidate + n;
        double *candidate_residual = product + n;
        double *diagonal = candidate_residual + n;
        for (size_t i = 0; i < n; i++) {
            diagonal[i] = 1;
            if (jacobi) {
                size_t p = la_csr_find(a, i, i);
                if (p == a->offsets[i + 1] || a->indices[p] != i || a->values[p] == 0) {
                    code = 1;
                    goto cleanup;
                }
                diagonal[i] = a->values[p];
            }
        }

        /* The first solution and optional first frame are zero from calloc. */
        la_gmres_result result = {0};
        result.size = n;
        result.reason = iteration_limit;
        result.x = (double *)calloc(n ? n : 1, sizeof(double));
        result.residuals = (double *)calloc(limit + 1, sizeof(double));
        result.estimated_residuals = (double *)calloc(limit + 1, sizeof(double));
        result.restarts = (size_t *)calloc(limit + 1, sizeof(size_t));
        if (capture) result.iterates = (double *)calloc(n ? (limit + 1) * n : 1, sizeof(double));
        if (!result.x || !result.residuals || !result.estimated_residuals ||
            !result.restarts || (capture && !result.iterates)) {
            la_gmres_free(&result);
            code = 2;
            goto cleanup;
        }
        if (n) memcpy(residual, b, n * sizeof(double));
        result.residuals[0] = result.estimated_residuals[0] = la_sparse_norm(n, residual);
        double threshold = fmax(atol, rtol * result.residuals[0]);
        if (!isfinite(result.residuals[0])) {
            result.reason = nonfinite;
            goto done;
        }
        if (result.residuals[0] <= threshold) {
            result.reason = converged;
            goto done;
        }

        while (result.iterations < limit) {
            /* Record the restart even if this cycle fails before its first update. */
            if (result.iterations) result.restarts[result.restart_count++] = result.iterations;
            memcpy(cycle_start, result.x, n * sizeof(double));
            double beta = la_sparse_norm(n, residual);
            memset(h, 0, (m + 1) * m * sizeof(double));
            memset(rhs, 0, (m + 1) * sizeof(double));
            rhs[0] = beta;
            for (size_t i = 0; i < n; i++) basis[i] = residual[i] / beta;
            size_t steps = m;
            if (steps > limit - result.iterations) steps = limit - result.iterations;

            for (size_t j = 0; j < steps; j++) {
                /* Arnoldi expansion for A M^-1 keeps residuals in the original system. */
                for (size_t i = 0; i < n; i++) direction[i] = basis[j * n + i] / diagonal[i];
                if (preconditioner && la_ilu0_apply(preconditioner, basis + j * n, n, direction)) {
                    result.reason = nonfinite;
                    goto done;
                }
                if (la_csr_mv(a, direction, arnoldi)) {
                    result.reason = nonfinite;
                    goto done;
                }
                double original_norm = la_sparse_norm(n, arnoldi);
                la_gmres_reorthogonalize(n, m, j, basis, arnoldi, h);
                double remainder_norm = la_sparse_norm(n, arnoldi);
                if (!isfinite(original_norm) || !isfinite(remainder_norm)) {
                    result.reason = nonfinite;
                    goto done;
                }
                for (size_t k = 0; k <= j; k++) {
                    if (!isfinite(h[k * m + j])) {
                        result.reason = nonfinite;
                        goto done;
                    }
                }

                /* A remainder at roundoff scale cannot define a reliable direction. */
                int arnoldi_breakdown = remainder_norm <= 8 * DBL_EPSILON * original_norm;
                size_t pivot_index = j * m + j;
                h[pivot_index + m] = arnoldi_breakdown ? 0 : remainder_norm;
                if (!arnoldi_breakdown) {
                    for (size_t i = 0; i < n; i++) basis[(j + 1) * n + i] = arnoldi[i] / remainder_norm;
                }

                /* Update the least-squares QR factorization with one new rotation. */
                la_gmres_apply_previous_rotations(m, j, h, cosines, sines);
                double pivot = hypot(h[pivot_index], h[pivot_index + m]);
                if (!isfinite(pivot)) {
                    result.reason = nonfinite;
                    goto done;
                }
                if (pivot == 0) {
                    result.reason = breakdown;
                    goto done;
                }
                cosines[j] = h[pivot_index] / pivot;
                sines[j] = h[pivot_index + m] / pivot;
                h[pivot_index] = pivot;
                h[pivot_index + m] = 0;
                rhs[j + 1] = -sines[j] * rhs[j];
                rhs[j] = cosines[j] * rhs[j];

                if (la_gmres_back_substitute(m, j, h, rhs, coefficients)) {
                    result.reason = breakdown;
                    goto done;
                }
                if (la_gmres_candidate(n, j, basis, coefficients, cycle_start, diagonal,
                                       preconditioner, candidate)) {
                    result.reason = nonfinite;
                    goto done;
                }

                /* Verify the true residual before accepting the candidate. */
                if (!la_gmres_finite(j + 1, coefficients) || !isfinite(rhs[j + 1]) ||
                    la_csr_mv(a, candidate, product)) {
                    result.reason = nonfinite;
                    goto done;
                }
                for (size_t i = 0; i < n; i++) candidate_residual[i] = b[i] - product[i];
                double residual_norm = la_sparse_norm(n, candidate_residual);
                if (!isfinite(residual_norm)) {
                    result.reason = nonfinite;
                    goto done;
                }
                memcpy(result.x, candidate, n * sizeof(double));
                memcpy(residual, candidate_residual, n * sizeof(double));
                result.iterations++;
                result.residuals[result.iterations] = residual_norm;
                result.estimated_residuals[result.iterations] = fabs(rhs[j + 1]);
                if (capture) memcpy(result.iterates + result.iterations * n, result.x, n * sizeof(double));

                /* Arnoldi breakdown is successful only if the true residual passes. */
                if (residual_norm <= threshold) {
                    result.reason = converged;
                    goto done;
                }
                if (arnoldi_breakdown) {
                    result.reason = breakdown;
                    goto done;
                }
            }

            /* An unchanged completed cycle takes precedence over the iteration limit. */
            int same = 1;
            for (size_t i = 0; i < n; i++) {
                if (result.x[i] != cycle_start[i]) same = 0;
            }
            if (same) {
                result.reason = stagnation;
                goto done;
            }
        }
    done:
        *out = result;
    }

cleanup:
    free(work);
    free(basis);
    free(h);
    free(cosines);
    free(sines);
    free(rhs);
    free(coefficients);
    return code;
}

static inline int la_csr_gmres(const la_csr *a, const double *b, size_t count, size_t restart,
                               double rtol, double atol, size_t limit, int jacobi, int capture,
                               la_gmres_result *out) {
    return la_csr_gmres_preconditioned(a, b, count, restart, rtol, atol, limit,
                                       jacobi, capture, NULL, out);
}

#endif
