# IPR-002 — Physics.info reference supplement

Source: [The Physics Hypertextbook equation sheet](https://physics.info/equations/), Glenn Elert. Accessed 2026-12-31.

This is a selected, independently normalized introductory-physics reference inventory, not a complete site extraction, a new TFT derivation, or a replacement for the canonical SM/GR registry. SI units are explicit; do not combine directly with natural-unit IPR rows without conversion. Source locators are broad topic categories, not individual equation anchors. The verification label denotes reference transcription, not a symbolic, numerical, empirical or Lean certificate. Some entries are normalized textbook variants; exact source-by-source reconciliation remains pending.

139 records: mechanics 46, thermal 21, waves 15, electromagnetism 38, modern 19. IDs HP.001–HP.139 are stable supplement IDs. F.005 is a cross-reference for the SI mass shell, not a dependency proof. No claim of exhaustive semantic deduplication against the historical registry is made.

Next: establish typed dependency edges, reconcile equivalent expressions and assumptions, attach precise chapter locators, and execute dimensional and symbolic certificates. Keep these records outside the core SM/GR registry until those checks pass.

## Structural replay

From this directory:

```sh
python -c "import csv; from pathlib import Path; r=list(csv.DictReader(Path('equations.csv').open(encoding='utf-8'))); assert len(r)==139; assert len({x['id'] for x in r})==len(r); assert all(x['latex'] and x['si_unit'] and x['assumptions'] for x in r); print('139 records structurally checked')"
```

No TFT microscopic assumptions are introduced.
