# TFT-REV-001 — Established Physical Foundations and Reverse Reconstruction

December 2026. Research checkpoint, not a completed theory of fundamental physics.

## Starting authority

This branch originally forked verified main commit `8dbdbb66046c90815790306ed01ce35f1fe4b237`. Main advanced concurrently and incorporated PR 32; verified main commit `0249fd3f030fe640eb4426d738547a8dcdec9f6a` is now incorporated into this research branch, preserving both histories. The [invariant-governance baseline](../invariant-governance/README.md) is the authoritative predecessor; no changes are merged back into main. The new REV identifier namespace does not change canonical FM.01–FM.36, B.1–B.43, GRSM.B01–B26, G3CM, BRIDGE, COSMO, REL, or GCI numbering. Earlier provisional FM.37–39 mentions are not silently restored as canonical. The repository's [canonical equations](../canonical-equations.md), [bridge map](../gr-sm/README.md), [frontier](../current-frontier.md), [formal documentation](../../formal/README.md), source manifests and archive-import ledger govern the inherited baseline; historical evidence and negative results are preserved.

The supplied research directive initiates a forward/reverse program. This checkpoint independently derives a reference target at the earliest locally testable physical interface: quadratic propagation and gauge reduction. It does not fit reference physics to TFT, and it does not assert uniqueness, a microscopic common cone, or a new physical effect. The earlier uploaded research diagrams are conceptual definitions of representational invariance, dynamical universality, structural necessity and necessary differentiation. A positive separation in level IV requires an independently established obstruction; the first three levels do not imply it. The sector-consensus flow is illustrative, not a calculated TFT renormalization flow.

## Evidence and execution

The [research derivation](reference-kernels.md), [dependency graph](dependency-graph.md), [physical input register](physical-inputs.csv), [crosswalk](proof-register.csv) and [historical reconciliation](reconciliation.md) delimit the reference assumptions and outstanding proof obligations. The [exact certificate](../../computational/rev-001/certificate.py) computes Ward identities, action variation, gauge slices, null-space ranks, kinetic normalization and the positive spectral inverse slope. Its [results](../../computational/rev-001/results.json) and [local replay log](../../computational/rev-001/verification.log) record actual SymPy 1.14.0 checks. The [Lean source](../../formal/lean-4.19/rev-001/ReferenceKernels.lean) contains ten scalar-algebra theorem declarations; local Lean was unavailable, so it is registered as pending-check, with the existing GitHub Actions reproducibility workflow requested to execute Lean 4.19 and audit axiom reports. No fabricated Lean log or archived-check status is used.

Replay from repository root with Python 3.11 and SymPy 1.14.0:
```sh
python -m pip install sympy==1.14.0
python computational/rev-001/certificate.py --check computational/rev-001/results.json
python scripts/check_repository.py
(cd formal/lean-4.19 && bash verify.sh)
```

The existing main-line reproducibility workflow is extended by one replay step. It does not disable existing checks. GitHub Actions uploads fresh Lean reports under its established artifact convention. A successful run must be read against the exact commit; previous main or PR 32 success does not certify the new file.

## Scope and acceptance

The verified mathematical target is the flat-background quadratic theory with fixed physical source normalization. Gauge, scalar and tensor reference principal symbols share a metric cone and possess distinct field representations and physical degrees of freedom. A first-order fermion symbol requires a separate matching condition. Reference kinetic coefficients and residues do not fix the underlying Hamiltonian or its couplings. The actual next gate is the extraction of the physical pole, inertia/gradient and residue matrices from a specified microscopic Hamiltonian, vacuum, source map, gauge quotient, refinement and scaling. No GCI advancement is awarded. It is permissible for this gate to fail. No experimental effect, continuum survival, gravity emergence or joint sector identification is established.
