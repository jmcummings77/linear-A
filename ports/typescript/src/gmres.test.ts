import assert from "node:assert/strict";
import test from "node:test";
import { CSRMatrix, ILU0 } from "./matrix.js";

test("Jacobi GMRES keeps a history across restarts and a partial final cycle", () => {
  const a = new CSRMatrix(3, 3, [0, 2, 4, 5], [0, 1, 1, 2, 2], [3, 1, 2, 1, 1]);
  const b = [5, 7, 3];
  const result = a.gmres(b, { restart: 2, maxIterations: 5, rtol: 0, jacobi: true, capture: true });

  assert.equal(result.reason, "iteration_limit");
  assert.equal(result.iterations, 5);
  assert.deepEqual(result.restarts, [2, 4]);
  assert.equal(result.iterates.length, 6);
  assert.equal(result.residuals.length, 6);
  assert.equal(result.estimatedResiduals.length, 6);
  assert.deepEqual(result.iterates[0], [0, 0, 0]);
  assert.deepEqual(result.x, result.iterates.at(-1));
  assert.notEqual(result.x, result.iterates.at(-1));

  // Check in the coordinates of the original system after right preconditioning.
  for (const [step, [x, y, z]] of result.iterates.entries()) {
    const norm = Math.hypot(5 - (3 * x + y), 7 - (2 * y + z), 3 - z);
    assert.ok(Math.abs(result.residuals[step] - norm) < 1e-12);
    assert.ok(Math.abs(result.estimatedResiduals[step] - norm) < 1e-12);
  }
  assert.ok(result.residuals[5] < 1e-3);
});

test("GMRES rejects an overflowing basis combination without recording a second step", () => {
  const a = new CSRMatrix(2, 2, [0, 1, 2], [0, 1], [0.3, 2]);
  const identity = new ILU0(new CSRMatrix(2, 2, [0, 1, 2], [0, 1], [1, 1]));
  const b = [6e307, 8e307];
  const options = { capture: true, preconditioner: identity };
  const first = a.gmres(b, { ...options, maxIterations: 1 });
  assert.equal(first.reason, "iteration_limit");
  assert.equal(first.iterations, 1);

  // The exact solution would require x[0] = 2e308. Keep the last finite iterate.
  const result = a.gmres(b, options);
  assert.deepEqual(result, { ...first, reason: "nonfinite" });
});
