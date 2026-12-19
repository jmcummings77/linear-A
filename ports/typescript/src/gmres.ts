import type { ILU0 } from "./ilu.js";
import type { CSRMatrix } from "./sparse.js";

export interface GMRESOptions {
  restart?: number;
  rtol?: number;
  atol?: number;
  maxIterations?: number;
  jacobi?: boolean;
  capture?: boolean;
  preconditioner?: ILU0;
}

export interface GMRESResult {
  x: number[];
  converged: boolean;
  iterations: number;
  reason: string;
  residuals: number[];
  estimatedResiduals: number[];
  iterates: number[][];
  restarts: number[];
}

function jacobiDiagonal(a: CSRMatrix): number[] {
  const offsets = a.rowOffsets, indices = a.columnIndices, values = a.values;
  const diagonal = new Array<number>(a.rows).fill(0);
  for (let row = 0; row < a.rows; row++) {
    for (let entry = offsets[row]; entry < offsets[row + 1]; entry++) {
      if (indices[entry] === row) {
        diagonal[row] = values[entry];
        break;
      }
    }
    if (diagonal[row] === 0) throw new RangeError("Jacobi requires a nonzero diagonal");
  }
  return diagonal;
}

function norm(vector: number[]): number {
  let length = 0;
  for (const value of vector) length = Math.hypot(length, value);
  return length;
}

// Both modified Gram-Schmidt passes contribute to the same Hessenberg column.
// The work vector is the fresh result of matvec, so we can update it in place.
function reorthogonalize(basis: number[][], work: number[], hessenberg: number[][], column: number): void {
  for (let pass = 0; pass < 2; pass++) {
    for (let k = 0; k <= column; k++) {
      const direction = basis[k];
      let projection = 0;
      for (let i = 0; i < work.length; i++) projection += direction[i] * work[i];
      hessenberg[k][column] += projection;
      for (let i = 0; i < work.length; i++) work[i] -= projection * direction[i];
    }
  }
}

function applyPreviousRotations(
  hessenberg: number[][], cosines: number[], sines: number[], column: number,
): void {
  for (let row = 0; row < column; row++) {
    const top = hessenberg[row][column], bottom = hessenberg[row + 1][column];
    hessenberg[row][column] = cosines[row] * top + sines[row] * bottom;
    hessenberg[row + 1][column] = -sines[row] * top + cosines[row] * bottom;
  }
}

// Solve the leading triangular system in place on a copy of the rotated RHS.
function backSubstitute(upper: number[][], coefficients: number[]): boolean {
  for (let row = coefficients.length - 1; row >= 0; row--) {
    if (upper[row][row] === 0) return false;
    let sum = 0;
    for (let j = row + 1; j < coefficients.length; j++) sum += upper[row][j] * coefficients[j];
    coefficients[row] = (coefficients[row] - sum) / upper[row][row];
  }
  return true;
}

function combineBasis(basis: number[][], coefficients: number[]): number[] {
  const correction = new Array<number>(basis[0].length);
  for (let i = 0; i < correction.length; i++) {
    let sum = 0;
    for (let k = 0; k < coefficients.length; k++) sum += basis[k][i] * coefficients[k];
    correction[i] = sum;
  }
  return correction;
}

/** Restarted GMRES from a zero initial guess, with optional right preconditioning. */
export function gmres(
  a: CSRMatrix,
  input: ArrayLike<number>,
  { restart = 30, rtol = 1e-10, atol = 0, maxIterations = 1000,
    jacobi = false, capture = false, preconditioner }: GMRESOptions = {},
): GMRESResult {
  const b = Array.from(input), n = a.rows;
  if (a.cols !== n || b.length !== n || !b.every(Number.isFinite)) {
    throw new RangeError("GMRES requires square matrix and finite matching vector");
  }
  if (!Number.isInteger(restart) || restart < 1 || restart > 1024 ||
      !Number.isInteger(maxIterations) || maxIterations < 0 || maxIterations > 100000 ||
      !Number.isFinite(rtol) || rtol < 0 || rtol >= 1 || !Number.isFinite(atol) || atol < 0 ||
      typeof jacobi !== "boolean" || typeof capture !== "boolean") {
    throw new RangeError("invalid GMRES options");
  }
  if (preconditioner && (jacobi || preconditioner.size !== n)) {
    throw new RangeError("incompatible preconditioner");
  }

  const diagonal = jacobi ? jacobiDiagonal(a) : new Array<number>(n).fill(1);
  function applyRightPreconditioner(vector: number[]): number[] {
    return preconditioner ? preconditioner.apply(vector) : vector.map((value, i) => value / diagonal[i]);
  }

  // Only accepted updates advance the histories, which start at x = 0.
  let x = new Array<number>(n).fill(0), residual = b.slice();
  const residuals = [norm(residual)], estimatedResiduals = residuals.slice();
  const iterates = capture ? [x.slice()] : [];
  const restarts: number[] = [];
  function result(reason: string): GMRESResult {
    return {
      x: x.slice(), converged: reason === "converged", iterations: residuals.length - 1,
      reason, residuals, estimatedResiduals, iterates, restarts,
    };
  }

  const threshold = Math.max(atol, rtol * residuals[0]);
  const cycleSize = Math.min(restart, n, maxIterations);
  if (!Number.isFinite(residuals[0])) return result("nonfinite");
  if (residuals[0] <= threshold) return result("converged");

  while (residuals.length - 1 < maxIterations) {
    // Restart from the last accepted solution and its true residual.
    const accepted = residuals.length - 1;
    if (accepted > 0) restarts.push(accepted);
    const cycleStart = x.slice(), beta = norm(residual);
    const basis = [residual.map(value => value / beta)];
    const hessenberg = Array.from({ length: cycleSize + 1 }, () => new Array<number>(cycleSize).fill(0));
    const cosines = new Array<number>(cycleSize).fill(0);
    const sines = new Array<number>(cycleSize).fill(0);
    const leastSquaresRhs = new Array<number>(cycleSize + 1).fill(0);
    leastSquaresRhs[0] = beta;
    const steps = Math.min(cycleSize, maxIterations - accepted);

    for (let column = 0; column < steps; column++) {
      // Arnoldi expansion for A M^-1, with two orthogonalization passes.
      let work: number[];
      try {
        work = a.matvec(applyRightPreconditioner(basis[column]));
      } catch {
        return result("nonfinite");
      }
      const originalNorm = norm(work);
      reorthogonalize(basis, work, hessenberg, column);
      const remainderNorm = norm(work);
      if (!Number.isFinite(originalNorm) || !Number.isFinite(remainderNorm)) return result("nonfinite");
      for (let row = 0; row <= column; row++) {
        if (!Number.isFinite(hessenberg[row][column])) return result("nonfinite");
      }

      // A negligible remainder ends the expansion. The true residual below
      // determines whether this is a happy breakdown.
      const arnoldiBreakdown = remainderNorm <= 8 * Number.EPSILON * originalNorm;
      hessenberg[column + 1][column] = arnoldiBreakdown ? 0 : remainderNorm;
      if (!arnoldiBreakdown) basis.push(work.map(value => value / remainderNorm));

      // Apply the previous Givens rotations, then eliminate the new subdiagonal.
      applyPreviousRotations(hessenberg, cosines, sines, column);
      const pivot = Math.hypot(hessenberg[column][column], hessenberg[column + 1][column]);
      if (!Number.isFinite(pivot)) return result("nonfinite");
      if (pivot === 0) return result("breakdown");

      cosines[column] = hessenberg[column][column] / pivot;
      sines[column] = hessenberg[column + 1][column] / pivot;
      hessenberg[column][column] = pivot;
      hessenberg[column + 1][column] = 0;
      leastSquaresRhs[column + 1] = -sines[column] * leastSquaresRhs[column];
      leastSquaresRhs[column] = cosines[column] * leastSquaresRhs[column];

      // Solve for y and form the candidate x_base + M^-1 V y.
      const coefficients = leastSquaresRhs.slice(0, column + 1);
      if (!backSubstitute(hessenberg, coefficients)) return result("breakdown");
      let correction: number[];
      try {
        correction = applyRightPreconditioner(combineBasis(basis, coefficients));
      } catch {
        return result("nonfinite");
      }
      const candidate = cycleStart.map((value, i) => value + correction[i]);
      if (!coefficients.every(Number.isFinite) || !candidate.every(Number.isFinite) ||
          !Number.isFinite(leastSquaresRhs[column + 1])) return result("nonfinite");

      // Only the recomputed residual establishes convergence. Record the
      // projected estimate separately, after accepting the candidate.
      let product: number[];
      try {
        product = a.matvec(candidate);
      } catch {
        return result("nonfinite");
      }
      const candidateResidual = b.map((value, i) => value - product[i]);
      const residualNorm = norm(candidateResidual);
      if (!Number.isFinite(residualNorm)) return result("nonfinite");

      x = candidate;
      residual = candidateResidual;
      residuals.push(residualNorm);
      estimatedResiduals.push(Math.abs(leastSquaresRhs[column + 1]));
      if (capture) iterates.push(x.slice());
      if (residualNorm <= threshold) return result("converged");
      if (arnoldiBreakdown) return result("breakdown");
    }

    // An unchanged cycle takes precedence over the iteration limit.
    if (x.every((value, i) => value === cycleStart[i])) return result("stagnation");
  }
  return result("iteration_limit");
}
