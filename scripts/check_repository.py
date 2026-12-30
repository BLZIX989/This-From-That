#!/usr/bin/env python3
"""Validate preserved artifact hashes, public archive provenance, and old Lean reports."""
import csv
import hashlib
import re
import zipfile
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
REPORT = re.compile(r"^'([^']+)' (?:depends on axioms: \[(.*?)\]|does not depend on any axioms)$", re.M)

def sha(data):
    return hashlib.sha256(data).hexdigest()

def rows(name):
    with (ROOT / name).open(newline="") as f:
        return list(csv.DictReader(f))

def require(condition, message):
    if not condition:
        raise ValueError(message)

def reports(text):
    found = []
    for name, axioms in REPORT.findall(text):
        deps = {a.strip() for a in axioms.split(",") if a.strip()}
        require(deps <= ALLOWED, f"{name}: unexpected dependencies {deps - ALLOWED}")
        found.append(name)
    return found

def expected_reports(source):
    return re.findall(r"^#print axioms\s+(\S+)\s*$", source, re.M)

def check_provenance(table):
    records = rows(table)
    paths = set()
    for row in records:
        p = ROOT / row["path"]
        data = p.read_bytes()
        require(sha(data) == row["sha256"], f"Hash mismatch: {p}")
        archive = row["source_archive"]
        member = row["archive_member"]
        if archive == "repository-root":
            original = (ROOT / member).read_bytes()
        else:
            with zipfile.ZipFile(ROOT / archive) as z:
                original = z.read(member)
        require(original == data, f"Archive mismatch: {p} vs {archive}:{member}")
        paths.add(row["path"])
    return records, paths

def main():
    source_records, paths = check_provenance("formal/source-provenance.csv")
    comp_records, comp_paths = check_provenance("computational/source-provenance.csv")
    manifest = rows("formal/source-manifest.csv")
    require(len(paths) == len(manifest), "Manifest/provenance length mismatch")
    require({r["path"] for r in manifest} == paths, "Manifest/provenance path mismatch")
    require(len({r["sha256"] for r in manifest}) == len(manifest), "Duplicate source bytes")
    actual = {str(p.relative_to(ROOT)) for p in (ROOT / "formal").rglob("*.lean") if ".lake" not in p.parts}
    require(actual == paths, "Unregistered Lean source")
    expected = Counter()
    for row in manifest:
        p = ROOT / row["path"]
        require(sha(p.read_bytes()) == row["sha256"], f"Manifest hash mismatch: {p}")
        if row["status"] == "archived-check":
            log = row["archived_log"]
            require(bool(log), f"No log for {p}")
            count = len(expected_reports(p.read_text()))
            require(count > 0, f"No explicit axiom reports: {p}")
            expected[log] += count
        else:
            require(row["status"] in {"unverified-draft", "unverified-companion", "pending-check"}, f"Unknown status: {row}")
            require(not row["archived_log"], f"Unchecked or pending file marked with archived log: {p}")
    for log, count in sorted(expected.items()):
        found = reports((ROOT / log).read_text())
        require(len(found) == count, f"{log}: expected {count}, got {len(found)}")
        print(f"{log}: {count} archived dependency reports")
    imported = rows("docs/archive-import-manifest.csv")
    checked = 0
    for row in imported:
        path = row["repository_path"]
        if not path:
            continue
        data = (ROOT / path).read_bytes()
        git_sha = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()
        require(git_sha == row["git_blob_sha"], f"Import ledger hash mismatch: {path}")
        checked += 1
    print(f"OK: {checked} active archive-migration occurrences")
    with tempfile.TemporaryDirectory() as tmp:
        checker = ROOT / "computational/gr-sm/build_crosswalk.py"
        subprocess.run([sys.executable, str(checker), "--root", str(ROOT), "--out", tmp], check=True)
        for name in ("equation-bridge-crosswalk.csv", "registry-coverage.json"):
            require((Path(tmp) / name).read_bytes() == (ROOT / "docs/gr-sm" / name).read_bytes(),
                    f"Registry routing output changed: {name}")
    print(f"OK: {len(paths)} distinct Lean sources, {len(source_records)} direct origins, "
          f"{len(comp_paths)} computational files ({len(comp_records)} origins).")

if __name__ == "__main__":
    main()
