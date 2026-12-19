import assert from 'node:assert/strict';
import {spawnSync} from 'node:child_process';
import {test} from 'node:test';
import {fileURLToPath} from 'node:url';
import {createMatrixAPI} from './matrix.mjs';

test('WASM solvers report overflowing residuals but the CLI rejects them before writing JSON', async () => {
  const {CSRMatrix} = await createMatrixAPI();
  const a = new CSRMatrix(2, 2, [0, 1, 2], [0, 1], [1, 1]);
  const b = [1.7e308, 1.7e308];
  const runner = fileURLToPath(new URL('runner.mjs', import.meta.url));
  try {
    for (const op of ['cg', 'gmres']) {
      const result = op === 'cg' ? a.conjugateGradient(b) : a.gmres(b, {restart: 2});
      assert.equal(result.reason, 'nonfinite');
      assert.equal(result.residuals[0], Infinity);
      const args = [runner, 'sparse', op, '2', '2', '2', '0', '1e-8', '0', '4', '0', '1'];
      if (op === 'gmres') args.push('2');
      const response = spawnSync(process.execPath, args, {input: '0 1 2 0 1 1 1 1.7e308 1.7e308', encoding: 'utf8'});
      assert.equal(response.status, 1);
      assert.equal(response.stdout, '');
      assert.match(response.stderr, /nonfinite sparse result/i);
    }
  } finally {
    a.dispose();
  }
});
