# TFT–REC–002B — Frozen tetrahedral lift obstruction

Base: merged REC–002A, commit 4e713592b0376a84532ba5535b8a0e67d6bc254b.

**Analytical and exact replay result:** for a closed simplicial tetrahedral complex, replacing only the two endpoint cells while fixing all other cells and preserving endpoint adjacency forces the original unordered cell pair. A switch is realizable in this class iff it is the endpoint label transposition. No 16-cell (288) or 600-cell (10,800) admissible switch passes this criterion; no switch exists for the 5-cell.

A reversible covariant group path-product rule is an abstract comparison, not a geometric lift. Both new path products disagree projectively with the frozen-center chord extrapolation in every tested channel (22,176 comparisons). The new chords are nonedges, not physically permitted original transporters.

## Evidence and dependencies

- [Derivation (TeX)](../../../manuscripts/refinement/TFT_REC_002B_Transport_Obstruction.tex), [PDF](../../../manuscripts/refinement/TFT_REC_002B_Transport_Obstruction.pdf)
- [Dependency register](dependency-register.csv), [source map](source-map.csv), [equation register](../../../registers/rec/002b-equation-register.csv)
- [Exact replay](../../../reproducibility/rec-002b/replay.py), [results](../../../reproducibility/rec-002b/results.json)
- [Lean 4.19 source](../../../formal/lean-4.19/rec-002b/Transport.lean); scoped CI passed (Lean 4.19.0, eight declarations); [axiom reports](lean-axioms.log), [declaration audit](declaration-audit.csv), [verification result](verification-result.json).
- [SHA-256 manifest](SHA256SUMS)

The earlier REC–002A equation register is immutable; the new subregister is additive. No original microscopic action or transporter was altered.

**Next dependency:** determine whether a collective replacement or a distinct scale-changing move admits a law-derived geometry and physical gauge projection. Full Fock-space transport, Hamiltonian intertwining and uniform continuum estimates remain open.
