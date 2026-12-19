"""Separate development run artifacts from the snapshots published by Pages."""
from pathlib import Path
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def add_output_argument(parser):
    parser.add_argument(
        '--output', type=Path, help='new or empty directory (default: a fresh directory under .build/reports/)')


def prepare_output(parser, requested, suite):
    """Reserve a fresh report directory before any profiles or checkpoints are written."""
    destination = (requested if requested is not None else ROOT / '.build/reports').resolve()
    published = (ROOT / 'benchmarks/reports', ROOT / 'experiments/machine-code-dot/results',
                 ROOT / 'experiments/matmul-locality/results', ROOT / 'experiments/nonnormal-gmres/results')
    if any(destination.is_relative_to(path.resolve()) for path in published):
        parser.error('Choose an output outside published reports. Use benchmarks/reproduce.py for publication.')

    try:
        destination.mkdir(parents=True, exist_ok=True)
        if requested is None:
            # Atomically reserve a distinct directory even for simultaneous runs.
            destination = Path(tempfile.mkdtemp(prefix=suite + '-', dir=destination))
        elif any(destination.iterdir()):
            parser.error('Choose a new or empty output directory to preserve earlier results.')
    except OSError as error:
        parser.error(f'Cannot prepare report directory {destination}: {error}')
    print(f'Report directory: {destination}', flush=True)
    return destination
