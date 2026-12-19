"""Restarted, right-preconditioned GMRES with two-pass modified Gram–Schmidt."""
import math
import sys
from typing import NamedTuple


class GMRESResult(NamedTuple):
    x: list
    converged: bool
    iterations: int
    reason: str
    residuals: list
    estimated_residuals: list
    iterates: list
    restarts: list


def _norm(vector):
    # Repeated hypot avoids squaring very large or very small components.
    length = 0.0
    for value in vector:
        length = math.hypot(length, value)
    return length


def _finite(vector):
    return all(math.isfinite(value) for value in vector)


def _reorthogonalize(basis, work, hessenberg, column):
    """Remove the existing directions twice, accumulating both projections in H."""
    n = len(work)
    for _ in range(2):
        for k in range(column + 1):
            direction = basis[k]
            projection = sum(direction[i] * work[i] for i in range(n))
            hessenberg[k][column] += projection
            work = [work[i] - projection * direction[i] for i in range(n)]
    return work


def _apply_previous_rotations(hessenberg, cosines, sines, column):
    for row in range(column):
        top = hessenberg[row][column]
        bottom = hessenberg[row + 1][column]
        hessenberg[row][column] = cosines[row] * top + sines[row] * bottom
        hessenberg[row + 1][column] = -sines[row] * top + cosines[row] * bottom


def _back_substitute(upper, rhs, column):
    """Solve the leading triangular system, returning None for a zero pivot."""
    coefficients = rhs[:column + 1]
    for row in range(column, -1, -1):
        if upper[row][row] == 0:
            return None
        known = sum(upper[row][k] * coefficients[k] for k in range(row + 1, column + 1))
        coefficients[row] = (coefficients[row] - known) / upper[row][row]
    return coefficients


def gmres(a, b, restart=30, rtol=1e-10, atol=0.0, max_iterations=1000,
          jacobi=False, capture=False, preconditioner=None):
    """Solve A x = b from zero, testing convergence against the true residual."""
    b = list(b)
    n = a.rows
    if a.cols != n or len(b) != n or not _finite(b):
        raise ValueError('GMRES requires square matrix and finite matching vector')
    if (type(restart) is not int or not 1 <= restart <= 1024
            or type(max_iterations) is not int or not 0 <= max_iterations <= 100000
            or not math.isfinite(rtol) or not 0 <= rtol < 1
            or not math.isfinite(atol) or atol < 0
            or type(jacobi) is not bool or type(capture) is not bool):
        raise ValueError('invalid GMRES options')
    if preconditioner is not None and (jacobi or preconditioner.size != n):
        raise ValueError('incompatible preconditioner')

    diagonal = [1.0] * n
    if jacobi:
        for row in range(n):
            for entry in range(a._rp[row], a._rp[row + 1]):
                if a._ci[entry] == row:
                    diagonal[row] = a._v[entry]
                    break
            else:
                raise ValueError('Jacobi requires a nonzero diagonal')
            if diagonal[row] == 0:
                raise ValueError('Jacobi requires a nonzero diagonal')

    def apply_right_preconditioner(vector):
        if preconditioner is not None:
            return preconditioner.apply(vector)
        return [vector[i] / diagonal[i] for i in range(n)]

    # The initial residual belongs to x = 0. Only accepted updates extend the histories.
    x = [0.0] * n
    residual = b.copy()
    history = [_norm(residual)]
    estimates = history.copy()
    frames = [x.copy()] if capture else []
    restarts = []

    def result(reason):
        return GMRESResult(x.copy(), reason == 'converged', len(history) - 1, reason,
                           history.copy(), estimates.copy(), frames.copy(), restarts.copy())

    threshold = max(atol, rtol * history[0])
    cycle_size = min(restart, n, max_iterations)
    if not math.isfinite(history[0]):
        return result('nonfinite')
    if history[0] <= threshold:
        return result('converged')

    while len(history) - 1 < max_iterations:
        # A restart is recorded even if the new cycle fails before its first update.
        accepted = len(history) - 1
        if accepted:
            restarts.append(accepted)
        cycle_start = x.copy()
        beta = _norm(residual)
        basis = [[value / beta for value in residual]]
        hessenberg = [[0.0] * cycle_size for _ in range(cycle_size + 1)]
        cosines = [0.0] * cycle_size
        sines = [0.0] * cycle_size
        least_squares_rhs = [beta] + [0.0] * cycle_size
        steps = min(cycle_size, max_iterations - accepted)

        for column in range(steps):
            # Arnoldi expansion for A M^-1 keeps the residual in the original coordinates.
            try:
                work = a.matvec(apply_right_preconditioner(basis[column]))
            except (ValueError, ArithmeticError):
                return result('nonfinite')
            original_norm = _norm(work)
            work = _reorthogonalize(basis, work, hessenberg, column)
            remainder_norm = _norm(work)
            if (not math.isfinite(original_norm) or not math.isfinite(remainder_norm)
                    or any(not math.isfinite(hessenberg[k][column]) for k in range(column + 1))):
                return result('nonfinite')

            # A remainder at roundoff scale cannot define a reliable new direction.
            arnoldi_breakdown = remainder_norm <= 8 * sys.float_info.epsilon * original_norm
            hessenberg[column + 1][column] = 0.0 if arnoldi_breakdown else remainder_norm
            if not arnoldi_breakdown:
                basis.append([value / remainder_norm for value in work])

            # Update the least-squares QR factorization with one new Givens rotation.
            _apply_previous_rotations(hessenberg, cosines, sines, column)
            pivot = math.hypot(hessenberg[column][column], hessenberg[column + 1][column])
            if not math.isfinite(pivot):
                return result('nonfinite')
            if pivot == 0:
                return result('breakdown')

            cosines[column] = hessenberg[column][column] / pivot
            sines[column] = hessenberg[column + 1][column] / pivot
            hessenberg[column][column] = pivot
            hessenberg[column + 1][column] = 0.0
            least_squares_rhs[column + 1] = -sines[column] * least_squares_rhs[column]
            least_squares_rhs[column] = cosines[column] * least_squares_rhs[column]

            # Solve for y and form x_start + M^-1 V y from this cycle's basis.
            coefficients = _back_substitute(hessenberg, least_squares_rhs, column)
            if coefficients is None:
                return result('breakdown')
            try:
                combined = [sum(basis[k][i] * coefficients[k] for k in range(column + 1))
                            for i in range(n)]
                correction = apply_right_preconditioner(combined)
            except (ValueError, ArithmeticError):
                return result('nonfinite')
            candidate = [cycle_start[i] + correction[i] for i in range(n)]
            if (not _finite(coefficients) or not _finite(candidate)
                    or not math.isfinite(least_squares_rhs[column + 1])):
                return result('nonfinite')

            # The projected residual can be optimistic. Verify b - A x before accepting.
            try:
                product = a.matvec(candidate)
            except (ValueError, ArithmeticError):
                return result('nonfinite')
            candidate_residual = [b[i] - product[i] for i in range(n)]
            residual_norm = _norm(candidate_residual)
            if not math.isfinite(residual_norm):
                return result('nonfinite')

            x, residual = candidate, candidate_residual
            history.append(residual_norm)
            estimates.append(abs(least_squares_rhs[column + 1]))
            if capture:
                frames.append(x.copy())
            if residual_norm <= threshold:
                return result('converged')
            if arnoldi_breakdown:
                return result('breakdown')

        # An unchanged completed cycle takes precedence over the iteration limit.
        if x == cycle_start:
            return result('stagnation')
    return result('iteration_limit')
