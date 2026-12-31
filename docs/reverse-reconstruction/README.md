# TFT-REV — Established Physical Foundations and Reverse Reconstruction

December 2026. Research checkpoints, not a completed theory of fundamental physics.

## Current checkpoint — Local torsion-free spin/triad symplectic reduction

[P1-SR.01–05](spin-symplectic-reduction.md) reconciles draft PRs 42–43 without changing either proof source. The local gravitational metric momentum shifts by a spin-density Sylvester solution; the mechanical momentum bracket is the spin lift of the nonflat metric-space rotation connection. The [LaTeX proof](../../manuscripts/reverse-reconstruction/TFT_P1_Spin_Symplectic_Reduction.pdf), [exact certificate](../../computational/rev-p1-symplectic/results.json) (25 checks) and [Lean](../../formal/lean-4.19/rev-p1-symplectic/SpinReduction.lean) (14 kernel reports) distinguish local analytical reduction and finite verified kernels from the still-open full functional bracket. The [P1-CM charged matter](charged-matter-sources.md) predecessor contributes 32 exact checks and 11 Lean declarations; [EW.07–10](rtr-ew-002.md) contributes 50 and nine. Deduplicated cumulative union: **823 exact/computational checks, 192 Lean declarations**, from 748/169 on PR 43 plus 50/9 and 25/14. Neither Phase I closure nor GCI advancement is asserted.

## Current microscopic supplement — TFT-RTR-EW-002

[EW.07–10](rtr-ew-002.md) extracts interaction curvatures on the unchanged archived projected electronic comparator using the COSMO-028 imbalance source, and proves the atomic reference has zero susceptibility for that source. 50 exact checks and nine Lean declarations passed locally. A positive hopping curvature contribution is opposed by Hubbard and electric terms; the full Legendre curvature remains positive. The [EW.01–06 predecessor](rtr-ew-001.md) remains conditional and is now indexed in the proof register. The [LaTeX manuscript](../../manuscripts/reverse-reconstruction/TFT_RTR_EW_002.pdf) and [certificate](../../computational/rtr-ew-002/results.json) distinguish conditional identities from binary64 diagnostics. Phase I and microscopic electroweak identification remain open.

## Previous checkpoint — Reconciled geometric and action foundations (REV.50–58)

The previously interrupted geometric research has been independently rebuilt against main commit `51b32a8a64c42eb621f1e7e7dea3d46cc7a28211`, preserving merged PRs 36–37 and the later causal-geometry manuscripts. [REV.50–58](geometric-action-rebuild.md) reconstruct nondegenerate duality and chart transitions, local curvature and Bianchi, contraction, actual density and measurable action derivatives, a nontrivial FLRW EH/GHY boundary and lapse witness, and fresh PyR@TE generation. [Verification](verification-geometry-rebuild.md) distinguishes recovered byte-identical SM output from new proofs and computations; no unrecovered results are counted. 23 new kernel reports and 62 exact/computational checks locally passed, bringing cumulative totals to **58 canonical results + 11 P1 supplemental results, 397 checks, 131 Lean declarations**. The [48-page running LaTeX manuscript](../../manuscripts/reverse-reconstruction/TFT_REV_001_058_P1_ADM_YM_Working_Proofs.pdf), [source](../../manuscripts/reverse-reconstruction/TFT_REV_001_058_P1_ADM_YM_Working_Proofs.tex), [formal module](../../formal/lean-4.19/rev-geometry-rebuild/GeometryRebuild.lean), [fresh reference numerical exports](../../computational/rev-geometry-rebuild/) and [SHA-256 ledger](SHA256SUMS) preserve the earlier results. Phase I remains open; global bundle, chiral/spin fields, complete EH/GHY and ADM functional kernel theorems remain explicit obligations. Neither a new microscopic mechanism nor a GCI milestone is asserted.

## Previous checkpoint — Einstein–Yang–Mills Gauss and deformation algebra

[P1-YM.01–06](yang-mills-adm.md) derive the classical coupled Gauss and deformation algebra, stress backreaction and regional flux differentiability. 103 exact checks and 12 kernel-verified declarations are added, with nonzero off-shell Gauss corrections. The [41-page cumulative manuscript](../../manuscripts/reverse-reconstruction/TFT_REV_001_049_P1_ADM_YM_Working_Proofs.pdf) and [verification](verification-p1-ym.md) preserve the earlier results. The reference action is not derived microscopically; Phase I remains open.

## Previous checkpoint — Independent Phase I Einstein–scalar ADM supplement

[P1-ADM.01–05](adm-matter-boundary.md) derive canonical scalar matter, weighted functional derivatives, the total classical Einstein–scalar deformation brackets and spatial boundary differentiability conditions. Five provisional results, 55 exact checks and nine kernel-verified Lean declarations extend the verified REV.01–49 baseline without assigning the other session's unavailable sequential IDs. The [running manuscript](../../manuscripts/reverse-reconstruction/TFT_REV_001_049_P1_ADM_Working_Proofs.pdf) preserves REV.01–49 and appends the new derivations. See the [verification record](verification-p1-adm.md). Phase I remains open.

## Previous checkpoint — Phase I functional and geometric extension (REV.41–49)

[New functional and geometric derivations](phase1-functional-geometry.md) extend the reference framework using actual Fréchet derivatives, integrated action variation, local gauge curvature and Koszul/first Bianchi identities, and the smooth-manifold shift bracket. The [closure register](phase1-closure-register.md) keeps unfinished continuum obligations explicit. The new numerical certificates replay the supplied PyR@TE archive's gauge functions against exact rationals and verify a conditional tree-level scale enclosure; full fresh RGE generation is blocked by a missing dependency. The additional user-provided h5py archive is preserved; its local offline build failed at the missing Cython dependency, as recorded in the generation log. The 23 new Lean theorem reports and 38 checks passed locally; CI replay is configured, not yet asserted green. The cumulative [31-page LaTeX PDF](../../manuscripts/reverse-reconstruction/TFT_REV_001_049_Working_Proofs.pdf) and [editable source](../../manuscripts/reverse-reconstruction/TFT_REV_001_049_Working_Proofs.tex) preserve REV.01–49. Cumulative totals: 49 numbered results, 177 computational checks and 87 kernel-verified declarations. Phase I remains open.

## Prior checkpoints — TFT-REV-003 and TFT-REV-004

PR 33 was merged at `2acf7892af420d17e4333789d0169faaee8ba897`. The continuation branch preserves that baseline, adding [electroweak breaking, mass matrices and flavor](electroweak-flavor.md) (REV.21–30) and [nonlinear Einstein variation, boundaries and constraints](nonlinear-gravity.md) (REV.31–40). The tree-level SM reference fixes conditional mass and vertex relations but not the independent physical couplings, Higgs potential or flavor parameters. The classical vacuum ADM bracket has metric-dependent structure functions; its analytical derivation is not represented as a machine formalization of continuum functional calculus.

38 + 32 exact reference checks have been executed locally with SymPy 1.14.0. The two new Lean sources contain 18 + 18 algebraic declarations; all 36 passed actual Lean 4.19 kernel verification and permitted-axiom checks in scoped [GitHub Actions replay 52940534522](https://github.com/BLZIX989/This-From-That/actions/runs/52940534522). Both full and fast CI replay remain enabled. The actual source-bound reports are archived and the evidence details are recorded in [verification and reproducibility](verification-003-004.md). The corresponding earlier REV-001/002 source versions and evidence are unchanged. The cumulative [running LaTeX source](../../manuscripts/reverse-reconstruction/TFT_REV_001_004_Working_Proofs.tex) and [compiled PDF](../../manuscripts/reverse-reconstruction/TFT_REV_001_004_Working_Proofs.pdf) include all REV.01–40 derivations. Verify the [SHA-256 evidence ledger](SHA256SUMS) from repository root with `sha256sum -c docs/reverse-reconstruction/SHA256SUMS`. No new microscopic or GCI result is asserted.

## TFT-REV-002

[Full chiral and stress vertices](chiral-stress-vertices.md) (REV.10–20) continues REV-001 on the same dedicated research branch. The [foundation roadmap](foundation-roadmap.md) records the dependency and acceptance gates of the complete reverse program. The minimal one-family hypercharge line follows from the specified Yukawa types and mixed anomalies; adding a sterile conjugate neutrino changes the solution space. Exact finite central phases yield the Z₆ kernel; local data do not select a global quotient. Independent classical/tree-level current and metric-source vertices give Ward contractions for scalar, Dirac and gauge fields. A conserved improvement yields different stress insertions with the same flat propagation and Ward identity, so a microscopic metric source must be reconstructed independently.

**Verification:** 45 exact SymPy 1.14.0 checks, replayed against the saved [certificate](../../computational/rev-002/results.json), and 18 Lean 4.19.0 declarations locally kernel-checked with Mathlib revision `c44e0c8ee63ca166450922a373c7409c5d26b00b`. The [source](../../formal/lean-4.19/rev-002/ChiralStress.lean) and [actual compiler dependency reports](../../formal/logs/rev-002-chiral-stress.log) are registered; only allowed foundational axioms occur. The source manifest adds one archived-check version; GitHub Actions is extended for fresh replay, which is not presumed successful before observation. The unchanged REV-001 source and script were separately replayed locally (10 reports and 24 checks). [Proof register](proof-register.csv), [inputs](physical-inputs.csv), and [reconciliation](reconciliation.md) record scope and provenance. No new GCI milestone, physical coupling, continuum derivation or measured effect is asserted.

Replay:
```sh
python computational/rev-002/certificate.py --check computational/rev-002/results.json
cd formal/lean-4.19
lake env lean rev-002/ChiralStress.lean
```

The next dependencies are electroweak scalar/flavor dynamics and independent nonlinear metric variation, with quantum consistency and continuum limits still open.

---

## TFT-REV-001 baseline

## Starting authority

This branch originally forked verified main commit `8dbdbb66046c90815790306ed01ce35f1fe4b237`. Main advanced concurrently and incorporated PR 32; verified main commit `0249fd3f030fe640eb4426d738547a8dcdec9f6a` is now incorporated into this research branch, preserving both histories. The [invariant-governance baseline](../invariant-governance/README.md) is the authoritative predecessor; no changes are merged back into main. The new REV identifier namespace does not change canonical FM.01–FM.36, B.1–B.43, GRSM.B01–B26, G3CM, BRIDGE, COSMO, REL, or GCI numbering. Earlier provisional FM.37–39 mentions are not silently restored as canonical. The repository's [canonical equations](../canonical-equations.md), [bridge map](../gr-sm/README.md), [frontier](../current-frontier.md), [formal documentation](../../formal/README.md), source manifests and archive-import ledger govern the inherited baseline; historical evidence and negative results are preserved.

The supplied research directive initiates a forward/reverse program. This checkpoint independently derives a reference target at the earliest locally testable physical interface: quadratic propagation and gauge reduction. It does not fit reference physics to TFT, and it does not assert uniqueness, a microscopic common cone, or a new physical effect. The earlier uploaded research diagrams are conceptual definitions of representational invariance, dynamical universality, structural necessity and necessary differentiation. A positive separation in level IV requires an independently established obstruction; the first three levels do not imply it. The sector-consensus flow is illustrative, not a calculated TFT renormalization flow.

## Evidence and execution

The [research derivation](reference-kernels.md), [dependency graph](dependency-graph.md), [physical input register](physical-inputs.csv), [crosswalk](proof-register.csv) and [historical reconciliation](reconciliation.md) delimit the reference assumptions and outstanding proof obligations. The [exact certificate](../../computational/rev-001/certificate.py) computes Ward identities, action variation, gauge slices, null-space ranks, kinetic normalization and the positive spectral inverse slope. Its [results](../../computational/rev-001/results.json) and [local replay log](../../computational/rev-001/verification.log) record actual SymPy 1.14.0 checks. The [Lean source](../../formal/lean-4.19/rev-001/ReferenceKernels.lean) contains ten scalar-algebra theorem declarations, all successfully kernel-checked in [GitHub Actions run 52933796772](https://github.com/BLZIX989/This-From-That/actions/runs/52933796772) on commit `2ed0d657de4f54bd71cbfbf65d57bb1d1d9e408b`. The code bytes are unchanged on the reconciled branch. The [archived compiler output](../../formal/logs/rev-001-reference-kernels.log) contains the actual ten dependency reports extracted from job 163882939905 with the GitHub timestamps removed; each report has only propext, Classical.choice and Quot.sound. The main-line toolchain is used, local Lean was unavailable, and nonfatal tactic-style linter warnings are retained. The source is registered as archived-check.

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


## Chiral tetrad supplement (draft PR 38)

[P1-CH.01–06](chiral-tetrad-adm.md) extends the verified Yang–Mills predecessor by local tetrad and spin-lift identities, chiral projectors, Grassmann primary constraints and Dirac reduction, charged Gauss and spatial frame moment maps in a split chart, and fermionic stress and spin-current variations. The 279 exact controls and 15 kernel-checked local declarations extend the cumulative counts to 614 and 123, respectively; 49 canonical result IDs and 17 provisional supplement IDs. The global spin structure, full coupled graded functional algebra, independent-connection reduction, boundary charges and quantum anomalies remain open. The choice of torsion-free versus independent connection is a physical reference-action input. No new GCI milestone or Phase I closure is asserted. See [verification](verification-p1-chiral.md).
