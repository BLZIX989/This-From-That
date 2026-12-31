#!/usr/bin/env python3
"""Lossless navigation views of GRSM records, not a mathematical equivalence test."""
import argparse
import csv
import io
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "registers/grsm-progress"
RECORDS = BASE / "records"


def read(name):
    with (RECORDS / name).open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        return reader.fieldnames, list(reader)


def csv_text(fields, rows):
    out = io.StringIO(newline="")
    writer = csv.DictWriter(out, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue()


def unique(rows, key):
    values = {row[key]: row for row in rows}
    if len(values) != len(rows):
        raise ValueError(f"Duplicate {key}; reconcile provenance before regenerating")
    return values


def build():
    _, identifiers = read("Equation_Identifier_Registry.csv")
    _, occurrences = read("This_From_That_Equation_Register.csv")
    _, proofs = read("TFT_GRSM_Proof_Register.csv")
    unique(identifiers, "identifier")
    by_id = unique(occurrences, "id")
    unique(proofs, "proof_id")

    # Preserve source-assigned canonical IDs, and check that grouping by the
    # supplied normalized hash and grouping by canonical ID agree exactly.
    groups = defaultdict(list)
    hash_ids = defaultdict(set)
    for row in occurrences:
        canonical = row["canonical"]
        representative = by_id[canonical]
        if representative["normalized_sha256"] != row["normalized_sha256"]:
            raise ValueError(f"Inconsistent normalized hash: {row['id']}")
        if representative["canonical"] != canonical:
            raise ValueError(f"Non-idempotent canonical ID: {canonical}")
        groups[canonical].append(row)
        hash_ids[row["normalized_sha256"]].add(canonical)
    if any(len(v) != 1 for v in hash_ids.values()):
        raise ValueError("A normalized hash has multiple canonical IDs")

    family_rows = defaultdict(list)
    for row in identifiers:
        family_rows[row["family"]].append(row)
    family_summary = [
        {"family": family, "identifier_count": len(rows),
         "source_occurrence_count": sum(int(r["occurrence_records"]) for r in rows),
         "historical_only_count": sum(r["disposition"].startswith("Historical archive only") for r in rows)}
        for family, rows in sorted(family_rows.items())
    ]
    outputs = {"identifier-families.csv": csv_text(
        ["family", "identifier_count", "source_occurrence_count", "historical_only_count"],
        family_summary)}

    by_family = defaultdict(list)
    for canonical, rows in sorted(groups.items()):
        rep = by_id[canonical]
        family = rep["family"]
        if not family.isalnum():
            raise ValueError(f"Unexpected family for index path: {family}")
        by_family[family].append({
            "canonical_id": canonical, "normalized_sha256": rep["normalized_sha256"],
            "occurrence_count": len(rows),
            "occurrence_ids": ";".join(r["id"] for r in rows),
            "source_families": ";".join(sorted({r["family"] for r in rows})),
        })
    summary = []
    for family, rows in sorted(by_family.items()):
        path = f"normalized/{family}.csv"
        outputs[path] = csv_text(
            ["canonical_id", "normalized_sha256", "occurrence_count", "occurrence_ids", "source_families"], rows)
        summary.append({
            "representative_family": family, "canonical_groups": len(rows),
            "source_occurrences": sum(r["occurrence_count"] for r in rows),
            "index_path": path,
        })
    outputs["normalized-families.csv"] = csv_text(
        ["representative_family", "canonical_groups", "source_occurrences", "index_path"], summary)
    assert sum(r["identifier_count"] for r in family_summary) == len(identifiers)
    assert sum(r["source_occurrences"] for r in summary) == len(occurrences)
    assert sum(r["canonical_groups"] for r in summary) == len(groups)
    print(f"{len(identifiers)} distinct identifiers, {len(occurrences)} source occurrences, "
          f"{len(groups)} normalized-expression groups, {len(proofs)} proof records")
    return outputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--check", action="store_true")
    modes.add_argument("--export-family", metavar="FAMILY", help="Export full identifier records for one family")
    parser.add_argument("--output", type=Path, help="CSV output path for --export-family")
    args = parser.parse_args()
    if args.export_family:
        if args.output is None:
            parser.error("--export-family requires --output")
        fields, rows = read("Equation_Identifier_Registry.csv")
        selected = [r for r in rows if r["family"] == args.export_family]
        if not selected:
            parser.error("Unknown identifier family")
        with args.output.open("w", encoding="utf-8", newline="") as stream:
            stream.write(csv_text(fields, selected))
        print(f"Exported {len(selected)} identifiers")
        return
    if args.output:
        parser.error("--output is only for --export-family")
    outputs = build()
    actual = {str(p.relative_to(BASE)) for p in (BASE / "normalized").glob("*.csv")}
    expected = {name for name in outputs if name.startswith("normalized/")}
    if args.check and actual != expected:
        raise ValueError("Normalized family index set changed")
    for name, content in outputs.items():
        path = BASE / name
        data = content.encode("utf-8")
        if args.check:
            if path.read_bytes() != data:
                raise ValueError(f"Stale registry index: {path}")
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
    print(f"OK: {len(outputs)} navigation indexes")


if __name__ == "__main__":
    main()
