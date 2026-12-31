# Repository organization and archival policy

**Cleanup baseline:** [`dee31505e3bf0adce358cbb521f28b90dcb3bccc`](https://github.com/BLZIX989/This-From-That/commit/dee31505e3bf0adce358cbb521f28b90dcb3bccc).

The repository root is reserved for the project README, citation and contribution
metadata, configuration, and top-level directories. Keep new manuscripts, source
archives and research datasets in their appropriate domain folders.

| Location | Contents |
| --- | --- |
| [docs/](./) | Research navigation, status history, derivations and contextual documentation |
| [manuscripts/](../manuscripts/) | Compiled physics manuscripts by research domain |
| [sources/latex/](../sources/latex/) | Editable manuscript sources by research domain |
| [sources/supplied/](../sources/supplied/) | Original supplied inputs and external references |
| [computational/](../computational/) | Executable certificates, local inputs, results and logs |
| [formal/](../formal/) | Lean source, manifests and compiler logs |
| [registers/grsm-progress/](../registers/grsm-progress/) | GR/SM working records and compact identifier/equation indexes |
| [docs/registers/](registers/) | Historical proof-series and publication records retained in place |
| [independent-physics/](../independent-physics/) | Independent SM/GR equation registry, not TFT microscopic assumptions |
| [reproducibility/](../reproducibility/) | Original reproducibility archives and immutable checkpoint snapshots |

## Maintenance rules

1. Put new items into an existing domain directory before creating new directories.
2. Keep source occurrence records, stable identifiers, original filenames and
   evidence status distinct from generated lookup views. Never treat different
   identifiers as duplicates merely because their formulas look alike.
3. Preserve historical snapshots, even if they duplicate active files. Their
   byte-level identity is part of the evidence record. Do not rewrite old
   inventory captures, archived LaTeX manuscripts or compiler logs to reflect
   present-day paths.
4. For newly moved files, record old and new paths, SHA-256 and Git blob ID.
   Update live links, scripts, CI and active provenance ledgers together.
   Historical references to the root archive or old path resolve using the
   relocation ledger or the pinned baseline commit.
5. Keep near-term and long-term reference physics separate from TFT claims.
   Organization changes do not establish new physics or change verification scope.

## Cleanup records

- [Relocation ledger](repository-relocations.csv): 12 source paths, including
  the redundant copy of the SM3RHN report. Every destination is byte-identical
  to its baseline source. These hashes document the migration at this checkpoint.
- [CSV audit](repository-csv-audit.csv): all 100 CSV files in the baseline Git tree,
  including archived copies. Distinct first-column counts are descriptive
  and do not imply uniqueness for many-to-many tables.
- [Duplicate blob audit](repository-duplicate-blobs.csv): exact Git blob matches
  across paths. Most are expected archival or separate execution copies,
  which are intentionally preserved.
- [Path-only revisions](repository-path-updates.csv): old and new SHA-256 hashes
  for existing files revised as part of the migration.
- [GR/SM register guide](../registers/grsm-progress/README.md): the canonical
  normalized-expression navigation views and full source records.

The two supplied gauge/gravity PDFs adjacent to the reverse-reconstruction
derivations remain there because existing proof manuscripts and contextual
documentation refer to those inputs. Paired LaTeX/PDF sources and build scripts
under reverse reconstruction also remain co-located. Duplicate-looking
research directories (including gauge checkpoints) are not automatically
interchangeable: preserve their distinct provenance and CI targets.

Run the following after changing the registers or archive routing:

```bash
python scripts/build_registry_indexes.py --check
python scripts/check_repository.py
sha256sum -c docs/reverse-reconstruction/SHA256SUMS
```
