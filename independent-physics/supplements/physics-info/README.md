# IPR-002 — Physics.info reference supplement

**Source:** Glenn Elert, [The Physics Hypertextbook](https://physics.info/), especially the [Frequently Used Equations](https://physics.info/equations/) reference. Reviewed 2026-12-31.

**Inventory: 181 distinct reference rows.** This is a separately scoped undergraduate-physics supplement, not a complete source extraction, a new TFT derivation, an exhaustive mathematical equivalence classification, or a replacement for the independent Standard Model / general relativity reference registry.

| Source CSV | IDs | Count | Scope |
| --- | --- | ---: | --- |
| [equations.csv](equations.csv) | HP.001–HP.139 | 139 | Original introductory-physics reference inventory |
| [equations-additional.csv](equations-additional.csv) | HP.140–HP.181 | 42 | Additional distinct relations after screening existing 139 and core 96 |

The **42 additional rows** include 22 mechanics, 5 thermal, 3 waves/optics, 9 electromagnetism and 3 modern-physics relations. New sources include chapter-specific [projectiles](https://physics.info/projectiles/), [rotating coordinates/Coriolis](https://physics.info/coriolis/), and [polarization](https://physics.info/polarization/) pages. Each new record names its topic, equation, SI units, assumptions and specific URL.

## Duplicate control

The new records were compared against **all 139 preexisting supplement rows and all 96 independent SM/GR registry rows**. The duplicate check rejects repeated IDs, normalized TeX strings and repeated labels. Identical normalized expressions are **not** silently re-added with another ID; algebraically equivalent but differently represented expressions require a separate mathematical equivalence review. This strict equality test is *not* a general symbolic equivalence theorem; the historical TFT GR/SM occurrence registries are intentionally retained separately, not collapsed into these reference rows.

Original HP.001–139 IDs and data remain unchanged. New IDs continue from HP.140 without gaps. The source records are independent of TFT microscopic assumptions, and no existing proof, physical matching or field normalization changes.

## Verify

From the repository root, using the standard Python 3 library only:

```sh
python independent-physics/supplements/physics-info/check_duplicates.py
```

The checker validates CSV schema, required fields, host, stable ordered identifiers, label and normalized-expression uniqueness, and exact normalized-TeX collisions with the **independent** reference registry.

**Remaining obligations:** equation-by-equation source anchors and transcription audit; semantic (not merely typographical) equivalence deduplication against the whole historical repository; typed dependencies and dimension checks; symbolic/experimental/Lean verification where applicable. Until those are complete, entries remain `transcribed_reference_no_formal_proof`. No full source coverage or new Lean proof is asserted. These supplement rows should remain outside the canonical SM/GR equation registry until promoted by a documented review.
