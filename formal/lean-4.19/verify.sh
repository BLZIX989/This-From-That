#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
LOG_DIR="${TFT_LOG_DIR:-$(mktemp -d)}"
mkdir -p "$LOG_DIR"
LOG_DIR="$(cd "$LOG_DIR" && pwd)"
python3 ../../reproducibility/MILL/replay.py | cmp - ../../reproducibility/MILL/results.json
lake env lean --version
python3 - "$LOG_DIR" <<'PY'
import csv
import pathlib
import re
import subprocess
import sys

root = pathlib.Path.cwd().parents[1]
sys.path.insert(0, str(root / "scripts"))
from check_repository import reports, expected_reports, ALLOWED

logdir = pathlib.Path(sys.argv[1])
with (root / "formal/source-manifest.csv").open(newline="") as handle:
    targets = [r for r in csv.DictReader(handle) if r["status"] in {"archived-check", "pending-check"}]
if not targets:
    raise SystemExit("No archived-check or pending-check targets")
failures = []
for row in targets:
    path = root / row["path"]
    relative = path.relative_to(pathlib.Path.cwd())
    dest = logdir / (str(relative).replace("/", "--") + ".log")
    print(f"Checking {relative}", flush=True)
    result = subprocess.run(["lake", "env", "lean", str(relative)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    dest.write_text(result.stdout)
    print(result.stdout, end="", flush=True)
    try:
        if result.returncode or re.search(r"\bsorryAx\b|declaration uses ['\u2018]?sorry|\badmitted\b", result.stdout):
            raise ValueError(f"compilation or incomplete-proof failure (exit {result.returncode})")
        checked = reports(result.stdout)
        expected = expected_reports(path.read_text())
        if len(checked) != len(expected):
            raise ValueError(f"expected {len(expected)} dependency reports; got {len(checked)}")
        # Reports use fully qualified names; source directives may be relative.
        if any(not (actual == wanted or actual.endswith("." + wanted)) for actual, wanted in zip(checked, expected)):
            raise ValueError("dependency report names differ from source directives")
    except ValueError as err:
        failures.append(f"{relative}: {err}")
print(f"Fresh logs: {logdir}")
if failures:
    print("\n".join(failures), file=sys.stderr)
    raise SystemExit(1)
print(f"Verified {len(targets)} independent source versions and their explicit axiom reports.")
PY
