import assert from 'node:assert/strict';
import {test} from 'node:test';
import {CSRMatrix} from './matrix.js';

test('RCM reverses a path larger than the JavaScript argument limit', () => {
  const n = 150_000;
  // A single superdiagonal gives the undirected path 0, 1, ..., n-1.
  const offsets = Array.from({length: n + 1}, (_, i) => Math.min(i, n - 1));
  const columns = Array.from({length: n - 1}, (_, i) => i + 1);
  const path = new CSRMatrix(n, n, offsets, columns, Array(n - 1).fill(1));
  const order = path.reverseCuthillMcKee();
  assert.equal(order.length, n);
  for (let i = 0; i < n; ++i) assert.equal(order[i], n - 1 - i);
});
