# TFT-RTR-EW-001 — Collective Spectral Instability and Electroweak Scalar Reconstruction

Working checkpoint stacked on draft PR 38; no merge. See the [full LaTeX proof](../../manuscripts/reverse-reconstruction/TFT_RTR_EW_001.tex), [Lean kernels](../../formal/lean-4.19/rtr-ew-001/CollectiveScalar.lean), [exact results](../../computational/rtr-ew-001/results.json) and [SHA-256 ledger](SHA256SUMS).

The antecedents were checked directly in repository sources: RTR-001 (Relational Quantum Backreaction), COSMO-028 (collective phase), BRIDGE-004 (alignment) and REV.21–30 (electroweak reference), as well as P1-CH on the stacked branch. The supplied three notes are reconciliation inputs, not evidence of physical emergence. No previous results or numbering are changed.

EW.01 establishes the exact convex two-state response and Catalan hierarchy. EW.02 gives the restricted variational Hessian test and an explicit extraction formula for a projected microscopic interaction. EW.03 derives the broken radial benchmark and a conditional obstruction: with constant canonical normalization and only an added quadratic collective contribution, the ratios of cubic and quartic radial vertices to the classical one-doublet reference are r² and r²(5r²−4) for r>1, strictly above one. EW.04 derives linear dynamical normalization and specifies the distinct electroweak representation/source-map gates. EW.05 derives a local rotation reduction of an assumed split chart and the scalar normal-deformation density, and states the coupled reference target. EW.06 records the open acceptance gates.

The kernel K is not added to or fitted in TFT. It is an abstract benchmark until computed from the unchanged Hamiltonian. An exact equilibrium Legendre transform is convex; the restricted collective energy is not that transform. The amplitude bound is not a UV cutoff. No microscopic condensate, complex doublet, physical Higgs mass, Yukawa coupling, continuum limit or completed gravitational graded bracket is asserted. The torsion-free reference choice is recorded. Independent-connection and boost reduction remain open.

Replay from the repository root (SymPy 1.14.0):
```sh
python computational/rtr-ew-001/certificate.py --check computational/rtr-ew-001/results.json
(cd formal/lean-4.19 && lake env lean rtr-ew-001/CollectiveScalar.lean)
sha256sum -c docs/reverse-reconstruction/SHA256SUMS
```

Forty exact symbolic checks passed twice locally. The Lean source contains 12 declarations with explicit axiom reports; all 12 passed actual Lean 4 kernel replay in [run 52977583629, job 164028672709](https://github.com/BLZIX989/This-From-That/actions/runs/52977583629/job/164028672709) on source commit `2609a814f59b7cf9208bb231f5633fbf113669ea`. The [compiler log](../../formal/logs/rtr-ew-001-collective-scalar.log) retains five nonfatal linter warnings; each declaration reports only propext, Classical.choice and Quot.sound. The source bytes are unchanged. The exact and integrity jobs also passed. Local Lean was not available. The corrected LaTeX source was rebuilt twice and the four-page PDF was checked. Final commit CI is independent. No GCI advancement or Phase I closure.
