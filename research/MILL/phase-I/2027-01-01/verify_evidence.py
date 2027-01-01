#!/usr/bin/env python3
"""Check frozen Phase-I evidence against the current certificate source bytes.

This is an evidence integrity check, not a substitute for Lean replay. The
historical input snapshot includes ledgers which may evolve in later commits.
"""
import csv
import hashlib
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
REPORT = re.compile(r"^'(TFT\.Millennium\.[^']+)' (?:depends on axioms: \[(.*?)\]|does not depend on any axioms)$")
MUTABLE_LEDGERS = {
    "formal/source-manifest.csv", "formal/source-provenance.csv",
    "docs/reverse-reconstruction/SHA256SUMS",
}

def require(ok, message):
    if not ok:
        raise ValueError(message)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    inp = json.loads((HERE / "input-manifest.json").read_text())
    result = json.loads((HERE / "verification-result.json").read_text())
    require(result["job_conclusion"] == "success", "No successful CI job recorded")
    require(result["input_manifest_sha256"] == sha(HERE / "input-manifest.json"), "Frozen input manifest changed")
    for name, digest in inp["inputs_sha256"].items():
        if name not in MUTABLE_LEDGERS:
            require(sha(ROOT / name) == digest, f"Source or toolchain changed: {name}")
    for name, digest in result["exact_replay_sha256"].items():
        require(sha(ROOT / name) == digest, f"Replay input changed: {name}")
    for name, digest in result["archived_log_sha256"].items():
        require(sha(HERE / name) == digest, f"Archived log changed: {name}")
    with (HERE / "declaration-audit.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    expected = [row["declaration"] for row in rows]
    require(len(rows) == inp["expected_declarations"] == 19, "Wrong declaration count")
    require(len(set(expected)) == 19, "Duplicate declaration names")
    require(len({row["file"] for row in rows}) == inp["expected_files"] == 8, "Wrong file count")
    allowed = set(inp["allowed_axioms"])
    actual = []
    for line in (HERE / "lean-millennium-axioms.log").read_text().splitlines():
        m = REPORT.fullmatch(line)
        require(m is not None, f"Malformed report: {line}")
        axioms = [x.strip() for x in (m[2] or "").split(",") if x.strip()]
        require(set(axioms) <= allowed, f"Unexpected axioms: {m[1]} {axioms}")
        actual.append((m[1], axioms))
    require([name for name, _ in actual] == expected, "Axiom report names differ from audit")
    require([(r["name"], r["axioms"]) for r in result["verified_declarations"]] == actual, "Axioms differ from recorded verification result")
    for row, verified in zip(rows, result["verified_declarations"]):
        require(row["sha256"] == verified["source_sha256"] == sha(ROOT / row["file"]), f"Source hash mismatch: {row['declaration']}")
        name = row["declaration"].split(".")[-1]
        source = (ROOT / row["file"]).read_text()
        match = re.search(r"^theorem " + re.escape(name) + r"\s+(.*?)\s*:= by", source, re.M | re.S)
        require(match is not None and " ".join(match[1].split()) == row["signature"], f"Signature mismatch: {row['declaration']}")
    # The raw log excerpt must independently contain the same ordered report lines.
    stripped = [re.sub(r"^\d{4}-\d\d-\d\dT\S+Z ", "", line) for line in (HERE / "fresh-ci-excerpt.log").read_text().splitlines()]
    require([line for line in stripped if REPORT.fullmatch(line)] == (HERE / "lean-millennium-axioms.log").read_text().splitlines(), "Raw and normalized reports differ")
    print(f"OK: {len(actual)} declarations, eight source files, pinned toolchain, archived report hashes and names. Fresh Lean replay is separate.")

if __name__ == "__main__":
    main()
