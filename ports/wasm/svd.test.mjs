import assert from 'node:assert/strict';
import {test} from 'node:test';
import {execFileSync} from 'node:child_process';
import {runChecks} from '../../benchmarks/live-worker.mjs';
import {createMatrixAPI} from './matrix.mjs';
const {Matrix}=await createMatrixAPI();
const fixtures = JSON.parse(execFileSync(process.env.PYTHON || 'python3', ['-c',
  'import json; from svd_reference import svd_fixtures; print(json.dumps(svd_fixtures(), allow_nan=False))'],
{cwd: new URL('../../benchmarks/', import.meta.url), encoding: 'utf8'}));

test('live worker checks every shared SVD fixture and releases both factors', async () => {
  const owned = [];
  let oneSweepCalls = 0;
  class TrackedMatrix extends Matrix {
    svd(...args) {
      owned.push(this);
      if (args[1] === 1) oneSweepCalls++;
      const result = super.svd(...args);
      owned.push(result.u, result.vt);
      return result;
    }
  }
  const {passed, checks} = await runChecks(TrackedMatrix, fixtures);
  assert.equal(passed, fixtures.length, JSON.stringify(checks.filter(c => !c.passed)));
  assert.equal(oneSweepCalls, 1);
  assert.ok(owned.every(matrix => matrix.disposed));
});

test('live SVD rejects damaged mixed-scale factors and releases handles after failure', async () => {
  const fixture = fixtures.find(c => c.name === 'SVD mixed-scale tall');
  for (const [damage, error] of [
    [r => { r.values[1] = 0; }, /singular value/],
    [r => r.u.set(1, 1, 1), /orthonormal/],
    [r => r.vt.set(1, 1, 0), /orthonormal/],
    [r => r.vt.set(0, 0, -r.vt.get(0, 0)), /reconstruction/]
  ]) {
    const owned = [];
    class DamagedMatrix extends Matrix {
      svd(...args) {
        const result = super.svd(...args);
        owned.push(this, result.u, result.vt);
        damage(result);
        return result;
      }
    }
    const {checks} = await runChecks(DamagedMatrix, [fixture]);
    assert.match(checks[0].error, error);
    assert.ok(owned.every(matrix => matrix.disposed));
  }
});

test('SVD options and failed decompositions do not invalidate inputs or leak output handles',()=>{
  const a=new Matrix(3,3,[1,2,3,4,5,7,6,8,9]);
  try{
    for(const args of [[0,100],[NaN,100],[1e-12,0],[1e-12,1.5],[1e-12,10001]])assert.throws(()=>a.svd(...args));
    for(let run=0;run<100;run++){
      assert.throws(()=>a.svd(1e-12,1));
      const r=a.svd();assert.equal(r.values.length,3);r.u.dispose();r.vt.dispose();
    }
    assert.equal(a.get(0,0),1);
  }finally{a.dispose();}
  assert.throws(()=>a.svd());
});
test('wide economy factors are independent and own their allocations',()=>{
  const a=new Matrix(2,3,[3,0,0,0,4,0]),r=a.svd();
  a.dispose();
  assert.deepEqual([...r.values],[4,3]);
  assert.deepEqual([r.u.rows,r.u.cols,r.vt.rows,r.vt.cols],[2,2,2,3]);
  r.u.dispose();assert.equal(r.vt.toArray().length,6);r.vt.dispose();
});
