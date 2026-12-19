"""Benchmark and playground builds must leave deployable artifacts intact."""
import argparse
from contextlib import redirect_stderr, redirect_stdout
import importlib
import importlib.util
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'benchmarks'))
import report_output
import run


def load_script(path):
    spec = importlib.util.spec_from_file_location('test_script', ROOT / path)
    script = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(script)
    return script


class LocalOutputTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name).resolve()
        self.reports = self.root / 'benchmarks/reports'
        self.saved = self.reports / 'latest/results.json'
        self.saved.parent.mkdir(parents=True)
        self.saved.write_text('original')
        self.output = io.StringIO()

    def test_verification_and_failure_write_separate_diagnostics(self):
        def verify(item):
            item.update(status='passed', checks=[])
            return True

        # Exercise the real JSON writer, even when the requested toolchain is missing.
        with patch.object(run, 'ROOT', self.root), patch('report_output.ROOT', self.root), \
                patch.object(run, 'build_one', side_effect=[
                    {'id': 'python', 'name': 'Python'}, run.ToolchainUnavailable('missing')
                ]), patch.object(run, 'verify', side_effect=verify), \
                patch.object(run, 'require', return_value=''), \
                patch.object(sys, 'argv', ['run.py', '--implementations', 'python',
                                           '--verify-only', '--require-all']), \
                redirect_stdout(self.output):
            self.assertEqual(run.main(), 0)
            self.assertEqual(run.main(), 1)
        self.assertEqual(self.saved.read_text(), 'original')
        outputs = list((self.root / '.build/reports').glob('*/results.json'))
        self.assertEqual(len(outputs), 2)
        self.assertCountEqual(
            [json.loads(p.read_text())['implementations'][0]['status'] for p in outputs],
            ['passed', 'unavailable'])
        for path in outputs:
            self.assertTrue(path.with_name('index.html').exists())

    def test_runners_reject_publication_paths_before_building(self):
        scripts = ['run', 'determinants', 'sparse', 'gmres_bench', 'ilu_bench',
                   'ordering_bench', 'cholesky_bench', 'amd_bench', 'ic0_bench', 'multigrid_bench']
        for name in scripts:
            with self.subTest(runner=name):
                module = importlib.import_module(name)
                self.check_reserved(module, self.reports / 'new')
        self.check_reserved(run, self.root / 'experiments/nonnormal-gmres/results/new')
        for name in ['matmul-locality', 'machine-code-dot']:
            with self.subTest(experiment=name):
                module = load_script(f'experiments/{name}/run.py')
                self.check_reserved(module, self.root / 'experiments' / name / 'results')
        self.assertEqual(list(self.reports.iterdir()), [self.saved.parent])

    def check_reserved(self, module, destination):
        diagnostics = io.StringIO()
        with patch('report_output.ROOT', self.root), \
                patch.object(sys, 'argv', ['runner', '--output', str(destination)]), \
                redirect_stderr(diagnostics), self.assertRaises(SystemExit) as stopped:
            module.main()
        self.assertEqual(stopped.exception.code, 2)
        self.assertIn('published', diagnostics.getvalue())
        self.assertFalse(destination.exists())

    def test_existing_output_and_aliases_cannot_overwrite_a_report(self):
        parser = argparse.ArgumentParser()
        local = self.root / 'local'
        local.mkdir()
        with patch.object(report_output, 'ROOT', self.root), \
                redirect_stderr(self.output), redirect_stdout(self.output):
            self.assertEqual(report_output.prepare_output(parser, local, 'test'), local)
            (local / 'results.json').write_text('first')
            with self.assertRaises(SystemExit):
                report_output.prepare_output(parser, local, 'test')
            self.assertEqual((local / 'results.json').read_text(), 'first')
            alias = self.root / 'alias'
            alias.symlink_to(self.reports, target_is_directory=True)
            with self.assertRaises(SystemExit):
                report_output.prepare_output(parser, alias / 'test', 'test')
            self.assertFalse((self.reports / 'test').exists())

    def test_sparse_render_only_still_refreshes_html_beside_saved_data(self):
        import sparse
        source = self.reports / 'sparse/results.json'
        source.parent.mkdir()
        original = '{"implementations": [], "results": []}\n'
        source.write_text(original)
        with patch.object(report_output, 'ROOT', self.root), \
                patch.object(sys, 'argv', ['sparse.py', '--render-only', str(source)]), \
                patch.object(run, 'build_one', side_effect=AssertionError('unexpected rebuild')):
            self.assertEqual(sparse.main(), 0)
        self.assertEqual(source.read_text(), original)
        self.assertTrue(source.with_name('index.html').is_file())
        self.assertFalse((self.root / '.build').exists())

    def test_playground_build_can_write_an_isolated_preview(self):
        app = load_script('applications/build.py')
        published = self.root / 'applications/index.html'
        published.parent.mkdir()
        published.write_text('committed')
        for file in ('math.mjs', 'worker.mjs', 'app.mjs', 'template.html'):
            (published.parent / file).write_text((ROOT / 'applications' / file).read_text())
        preview = self.root / '.build/applications/index.html'
        bundle = dict(available=True, module_source='module', wrapper_source='wrapper', wasm_base64='AA==')
        with patch.object(app, 'ROOT', self.root), \
                patch.object(app, 'build_one', return_value={'checks': []}), \
                patch.object(app, 'verify', return_value=True) as verify, \
                patch.object(app, 'live_bundle', return_value=bundle), \
                patch.object(sys, 'argv', ['build.py', '--output', str(preview)]), \
                redirect_stdout(self.output):
            app.main()
        verify.assert_called_once()
        self.assertEqual(published.read_text(), 'committed')
        self.assertIn('"wasm_base64": "AA=="', preview.read_text())


if __name__ == '__main__':
    unittest.main()
