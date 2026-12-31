# GR/SM research registers

These are TFT's **historical and working research records**, not the independent
Standard Model/general-relativity equation database. For that, use
[IPR](../../independent-physics/README.md).

## Browse the registers

| View | What it contains |
| --- | --- |
| [Identifier families](identifier-families.csv) | Compact navigation across 41 identifier families |
| [Normalized-equation families](normalized-families.csv) | Index of the 19 smaller normalized-expression CSVs under [normalized/](normalized/) |
| [Full identifier records](records/Equation_Identifier_Registry.csv) | 4,482 distinct identifiers, source locations, dispositions and dependencies |
| [Full equation occurrences](records/This_From_That_Equation_Register.csv) | 2,783 source occurrences, with raw TeX, original numbers and source hashes |
| [Proof records](records/TFT_GRSM_Proof_Register.csv) | 51 proof records, with status, dependencies and source anchors |
| [Bridge routing](../../docs/gr-sm/equation-bridge-crosswalk.csv) | Generated many-to-many research routing, not mathematical equivalence |

## Why there are two levels

At the cleanup baseline, the identifier table had **zero repeated identifiers
and zero exact duplicate rows**. Its length reflects historical coverage; it
must not be shortened by deleting unique identifiers. The occurrence table
also had unique IDs and no exact duplicate rows, but 912 occurrences reused
existing normalized-expression groups. The new normalized indexes contain one
entry per supplied canonical ID/hash pair (1,871 groups), with every source
occurrence ID recorded. They do not declare expressions mathematically equivalent,
globally interchangeable or physically identified. A raw TeX match alone does
not justify merging assumptions, results or statuses.

The three original CSVs have been relocated byte-for-byte into [records/](records/).
The generated indexes are navigation views, not new authoritative equation
records. No original IDs or evidence claims are changed.

## Maintain and query

From the repository root:

```bash
python scripts/build_registry_indexes.py
python scripts/build_registry_indexes.py --check
python scripts/build_registry_indexes.py --export-family B07 --output /tmp/B07.csv
```

The first command regenerates the compact indexes. The second is used in CI to
detect stale outputs or inconsistent source IDs and normalized hashes. The
third produces a full-detail CSV for a single identifier family without copying
the entire registry into another permanent file. Edit the source records rather
than hand-editing generated indexes. Keep historical snapshots in
[reproducibility/](../../reproducibility/) unchanged.
