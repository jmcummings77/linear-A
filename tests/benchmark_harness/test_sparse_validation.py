"""Regression cases for solver histories and the sparse subprocess protocol."""
import copy
import json
from pathlib import Path
import os
import subprocess
import sys
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'benchmarks'))
import gmres_reference
import sparse
import sparse_reference


def packed(values):
    return dict(rows=1, cols=len(values), values=values)


def no_capture_cases():
    for module, name in [(sparse_reference, 'no frames'), (gmres_reference, 'GMRES no capture')]:
        yield next(c for c in module.fixtures() if c['name'] == name)


class SparseValidationTests(unittest.TestCase):
    def test_zero_updates_cannot_return_the_solution_without_frames(self):
        for case in no_capture_cases():
            values = [0, 0, 1, 1, 2, 1234]
            if case['op'] == 'gmres':
                values += [1234, 0]
            with self.subTest(case=case['name']), self.assertRaises(AssertionError):
                sparse.check_result(packed(values), case)

    def test_zero_guess_is_checked_independently_of_residual_norm(self):
        for case in no_capture_cases():
            # A*(2*x_exact) = 2*b, so this wrong guess has the correct residual norm.
            case.update(expected=None, reason='iteration_limit')
            case['options']['limit'] = 0
            initial = sparse_reference.norm(case['b'])
            tail = [initial, 0] if case['op'] == 'gmres' else []
            sparse.check_result(packed([1, 0, 1, 0, 0, initial] + tail), case)
            with self.subTest(case=case['name']), self.assertRaisesRegex(AssertionError, 'zero'):
                sparse.check_result(packed([1, 0, 1, 2, 4, initial] + tail), case)

    def test_no_capture_checks_both_endpoints_and_nonnegative_intermediate_norms(self):
        for case in no_capture_cases():
            initial = sparse_reference.norm(case['b'])
            gmres = case['op'] == 'gmres'
            tail = [initial, 1, 0, 0] if gmres else []
            good = packed([0, 2, 3, 1, 2, initial, 1, 0] + tail)
            sparse.check_result(good, case)
            for index, wrong in [(5, 1234), (6, -1), (7, 1)]:
                bad = copy.deepcopy(good)
                bad['values'][index] = wrong
                if gmres and index == 5:
                    bad['values'][8] = wrong
                with self.subTest(case=case['name'], index=index), self.assertRaises(AssertionError):
                    sparse.check_result(bad, case)

    def test_captured_initial_frame_must_be_zero(self):
        for case in no_capture_cases():
            case['options']['capture'] = 1
            initial = sparse_reference.norm(case['b'])
            tail = [initial, 1, 0, 0] if case['op'] == 'gmres' else []
            values = [0, 2, 3, 1, 2, initial, initial, 0] + tail + [2, 4, 0, 0, 1, 2]
            with self.subTest(case=case['name']), self.assertRaisesRegex(AssertionError, 'zero'):
                sparse.check_result(packed(values), case)

    def test_malformed_history_rejected_before_unpacking_frames(self):
        for case in no_capture_cases():
            for values in ([], [0, 0], [0, -1, 0, 1, 2], [0, 0, 1, True, 2, 0],
                           [0, 0, 1, 1, 2, None], [0, 0, 1, 1, 2, float('inf')]):
                with self.subTest(case=case['name'], values=values), self.assertRaises(AssertionError):
                    sparse.check_result(packed(values), case)
        gmres = next(c for c in no_capture_cases() if c['op'] == 'gmres')
        # Declares one restart but no index. Slicing the missing tail used to look valid.
        with self.assertRaises(AssertionError):
            sparse.check_result(packed([0, 2, 3, 1, 2, 41**.5, 1, 0, 41**.5, 1, 0, 1]), gmres)

    def test_optimized_python_rejects_corrupt_results_and_failed_protocol(self):
        program = """
import sparse, sparse_reference
from unittest.mock import patch
from subprocess import CompletedProcess
case = next(c for c in sparse_reference.fixtures() if c['name'] == 'explicit zero')
with patch('run.execute', return_value=CompletedProcess([], 0, '{"rows":1,"cols":1,"values":[6]}', '')):
    if not sparse.verify(dict(runner=[], env={}), [case]):
        raise SystemExit('optimized verification rejected a correct result')
for response in [CompletedProcess([], 0, '{"rows":1,"cols":1,"values":[999]}', ''),
                 CompletedProcess([], 1, '{"rows":1,"cols":1,"values":[6]}', 'failed')]:
    with patch('run.execute', return_value=response):
        if sparse.verify(dict(runner=[], env={}), [case]):
            raise SystemExit('optimized verification accepted a corrupt result')
"""
        result = subprocess.run([sys.executable, '-c', program], cwd=ROOT / 'benchmarks',
                                env={**os.environ, 'PYTHONOPTIMIZE': '1'}, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_unrepresentable_histories_require_diagnostics_and_empty_stdout(self):
        cases = sparse_reference.protocol_fixtures()
        self.assertEqual({c['op'] for c in cases}, {'cg', 'gmres'})
        self.assertEqual(sparse.fixtures(), sparse.fixtures(browser=True) + cases)
        runner = dict(runner=[sys.executable, str(ROOT / 'ports/python/runner.py')], env=os.environ.copy())
        self.assertTrue(sparse.verify(runner, cases), runner['checks'])
        for code, stdout, stderr in [(0, '', 'bad'), (1, '', '  '), (1, 'null', 'bad'), (1, ' ', 'bad')]:
            with self.subTest(code=code, stdout=stdout, stderr=stderr), \
                    patch('run.execute', return_value=subprocess.CompletedProcess([], code, stdout, stderr)):
                self.assertFalse(sparse.verify(runner, cases))

    def test_sparse_timings_require_finite_numbers_and_integer_iterations(self):
        case = dict(op='spmv', a=sparse_reference.dense_csr([[1]]), b=[1], expected=[1])
        sample = dict(iterations=1, elapsed_ns=10, checksum=1)
        for change in [dict(iterations=True), dict(elapsed_ns=True), dict(checksum=True),
                       dict(checksum=None), dict(elapsed_ns=float('inf')), dict(extra=0)]:
            response = subprocess.CompletedProcess([], 0, json.dumps({**sample, **change}), '')
            with self.subTest(change=change), patch('run.execute', return_value=response), \
                    self.assertRaises(ValueError):
                sparse.measure(dict(runner=[], env={}), case, 1)


if __name__ == '__main__':
    unittest.main()
