#!/usr/bin/env python3
"""Verify REC/MID navigation without conflating independently scoped proofs."""
import csv
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
paths = sorted((ROOT/'registers/rec').glob('*-equation-register.csv')) + sorted((ROOT/'registers/mid').glob('*-equation-register.csv'))
rows = []
for path in paths:
    with path.open(encoding='utf-8', newline='') as stream:
        reader = csv.DictReader(stream)
        for row in reader:
            identifier = row.get('identifier') or row.get('id') or row.get('equation_id')
            assert identifier, (path, reader.line_num)
            rows.append((identifier, path.relative_to(ROOT).as_posix(), str(reader.line_num)))
assert len({row[0] for row in rows}) == len(rows), 'Duplicate REC/MID identifiers'
with (ROOT/'docs/consolidation/rec-mid-equation-index.csv').open(encoding='utf-8', newline='') as stream:
    reader = csv.reader(stream)
    assert next(reader) == ['identifier','source_register','csv_line']
    assert [tuple(row) for row in reader] == rows, 'Stale REC/MID navigation index'
print(f'OK: {len(rows)} distinct REC/MID identifiers and exact source locations')
