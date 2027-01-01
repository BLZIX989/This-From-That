# TFT–REC–002C — Collective octahedral lift
Depends on REC–002B, base commit ebc36bea732db8bcf2f89cd365243b35cdbcbfc2 (PR #66). Scope: degree-four edge stars with square link, absent replacement diagonal, fixed exterior and distinct exterior attachments for the edge-cost theorem.

A four-to-four octahedral PL replacement preserves the boundary. At least four old dual edges must be removed. All 48 candidate replacements on the canonical 16-cell admit a minimum-cost labeling realized by two admissible original switches, as verified exactly over all 1,152 labelings. All 48 fixed-coordinate flips have antipodal degeneracy. All 192 minimum-length factorizations fail the boundary-fixed REC–002B path-product flag comparison, both in S4 and induced residual V4 automorphisms. These are scoped obstructions, not a general no-go for collective reconstruction or arbitrary state maps.

- [Derivation (TeX)](../../../manuscripts/refinement/TFT_REC_002C_Collective_Lift.tex) · [PDF](../../../manuscripts/refinement/TFT_REC_002C_Collective_Lift.pdf)
- [Dependencies](dependency-register.csv) · [Source map](source-map.csv) · [Equation subregister](../../../registers/rec/002c-equation-register.csv)
- [Replay](../../../reproducibility/rec-002c/replay.py) · [Exact results](../../../reproducibility/rec-002c/results.json)
- [Lean 4.19 source](../../../formal/lean-4.19/rec-002c/Collective.lean) — scoped CI passed (Lean 4.19.0; nine declarations); [axiom reports](lean-axioms.log), [declaration audit](declaration-audit.csv), [verification result](verification-result.json).
- [Immutable checksums](SHA256SUMS)

Next: nondegenerate law-derived deformation or scale-changing refinement and intrinsic transport; physical gauge projection, state map, Hamiltonian and uniform spectral bounds remain open. No original source or prior REC equation register modified.
