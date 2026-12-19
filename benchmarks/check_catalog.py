"""Check that the published comparison catalog uses recorded report data."""
from html.parser import HTMLParser
import json
from pathlib import Path

from compare import select_public


def measurement_json(data):
    """Ignore object key order but preserve JSON types, including true vs 1."""
    return json.dumps(data, sort_keys=True, allow_nan=False, separators=(",", ":"))


class _CatalogData(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=False)
        self.values = []
        self.active = False

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == "script" and attrs.get("id") == "snapshots":
            if attrs.get("type") != "application/json":
                raise ValueError("catalog snapshots must have type application/json")
            self.values.append("")
            self.active = True

    def handle_endtag(self, tag):
        if tag == "script":
            self.active = False

    def handle_data(self, data):
        if self.active:
            self.values[-1] += data


def validate_catalog(repo_root):
    """Check the public catalog after its source reports pass the provenance gate.

    Local comparison exports may use arbitrary input files. The catalog deployed
    by Pages must instead be a projection of the repository's verified reports.
    """
    repo_root = Path(repo_root)
    path = repo_root / "benchmarks/comparison/index.html"
    if path.is_symlink():
        raise ValueError("comparison catalog must not be a symlink")
    if not path.exists():
        return

    parser = _CatalogData()
    parser.feed(path.read_text(encoding="utf-8"))
    if parser.active or len(parser.values) != 1:
        raise ValueError("comparison catalog must embed exactly one completed snapshots script")
    snapshots = json.loads(parser.values[0])
    if not isinstance(snapshots, list) or not 2 <= len(snapshots) <= 30:
        raise ValueError("comparison catalog must contain 2–30 snapshots")

    # Match each timed report once. Labels and display order are presentation
    # choices, and two distinct source files may have identical public data.
    unmatched = {}
    for source in sorted((repo_root / "benchmarks/reports").glob("*/results.json")):
        report = select_public(json.loads(source.read_text(encoding="utf-8")), published=True)
        if report["results"]:  # compare.py --catalog skips verification-only runs
            unmatched[source.parent.name] = measurement_json(report)

    for index, snapshot in enumerate(snapshots):
        data = measurement_json(snapshot.get("data")) if isinstance(snapshot, dict) else None
        match = next((name for name, report in unmatched.items() if data == report), None)
        if match is None:
            raise ValueError(
                "comparison snapshot %d does not match a recorded report or repeats a snapshot; "
                "regenerate the public catalog with benchmarks/compare.py --catalog" % (index + 1))
        del unmatched[match]

    if unmatched:
        raise ValueError(
            "comparison catalog is missing %s; regenerate the public catalog with "
            "benchmarks/compare.py --catalog" % ", ".join(unmatched))
