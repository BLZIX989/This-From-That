"""Check distinct equation supplement records without altering canonical IPR."""
import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FILES = [ROOT / "equations.csv", ROOT / "equations-additional.csv"]
CORE = ROOT.parent.parent / "registry" / "equations.csv"
COLUMNS = [
    "id", "theory", "sector", "label", "latex", "si_unit",
    "assumptions", "classification", "source_url", "source_section",
    "verification", "existing_cross_reference",
]

def canonical_tex(expression: str) -> str:
    """Conservative typographic normalization, not a claim of algebraic equivalence."""
    expression = re.sub(r"\\(?:left|right|bigl|bigr|displaystyle)", "", expression)
    return re.sub(r"\s+", "", expression).replace("{", "").replace("}", "")

def load(path: Path):
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != COLUMNS:
            raise ValueError(f"{path}: schema mismatch")
        return list(reader)

def main() -> None:
    combined = [row for path in FILES for row in load(path)]
    ids = [r["id"] for r in combined]
    if len(combined) != 181 or len(ids) != len(set(ids)):
        raise ValueError("Expected exactly 181 distinct HP identifiers")
    expected = [f"HP.{n:03}" for n in range(1, 182)]
    if ids != expected:
        raise ValueError("IDs must be continuous and ordered across original and additional supplements")
    core_rows = []
    with CORE.open(newline="", encoding="utf-8") as stream:
        core_rows = list(csv.DictReader(stream))
    seen = {}
    labels = {}
    for row in core_rows:
        if not row.get("latex"):
            continue
        seen[canonical_tex(row["latex"])] = f"core {row['id']}"
    for row in combined:
        name = row["label"].strip().casefold()
        key = canonical_tex(row["latex"])
        if not all(row[field].strip() for field in ("label", "latex", "si_unit", "assumptions", "source_url", "source_section")):
            raise ValueError(f"Missing substantive field in {row['id']}")
        if not row["source_url"].startswith("https://physics.info/"):
            raise ValueError(f"Unverified source host in {row['id']}")
        if key in seen:
            raise ValueError(f"Same normalized TeX in {row['id']} and {seen[key]}")
        if name in labels:
            raise ValueError(f"Repeated canonical label in {row['id']} and {labels[name]}")
        seen[key] = row["id"]
        labels[name] = row["id"]
    print(f"PASS: {len(combined)} distinct HP records; {len(core_rows)} core rows checked for identical normalized TeX.")
    print("Scope: exact/transcription duplicate screening, not general mathematical equivalence or independent proof.")

if __name__ == "__main__":
    main()
