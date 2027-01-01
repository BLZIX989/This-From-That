# Formal verification

## TFT-SLR-613

[Paired.lean](lean-4.19/slr/Paired.lean) adds [seven checked components](logs/slr613.log) for weighted and unweighted residual bounds and conditional paired separation. The [operator proof](../reproducibility/slr-613/proofs.pdf) explains the remaining ground-state estimates.

## TFT-SLR-612

[Microscopic.lean](lean-4.19/slr/Microscopic.lean) adds [11 dependency reports](logs/slr612.log) covering commutator identities, moment inequalities and a uniform finite-energy conclusion under explicit premises. The [operator proof and integer certificate](../reproducibility/slr-612/) supply the microscopic estimates outside Lean. The paired fixed-cutoff comparison is open.

## TFT-SLR through 611

[SLR.lean](lean-4.19/slr/SLR.lean) adds 48 checked declarations with [dependency reports](logs/slr.log). The module is registered for the standard Lean replay. The [equation crosswalk](../registers/slr/) separates checked components from mathematical assumptions and historical status. The new finite comparison uses inverse moments without requiring a positive sector gap. Establishing its uniform hypotheses for the Hamiltonian remains open.

## Reverse reconstruction branch extension — TFT-REV-002

The branch adds [REV-001](lean-4.19/rev-001/ReferenceKernels.lean) (10 reports, [archived compiler output](logs/rev-001-reference-kernels.log)) and [REV-002](lean-4.19/rev-002/ChiralStress.lean) (18 reports, [archived compiler output](logs/rev-002-chiral-stress.log)) to the inherited baseline. The latter was locally checked with the pinned Lean 4.19.0/Mathlib revision, and the finite Z₆ center theorem is axiom-free. The other reports use only permitted foundational axioms. No source bytes of older modules are changed. Both are registered as archived-check; the repository verification script automatically selects them on fresh CI. These are scoped algebraic reference theorems, including actual four-component scalar stress and improvement contractions, not full SM/GR quantum or continuum proofs. Counts below describe the previous UG baseline rather than these additional versions.

## Current checkpoint — TFT-UG-001 (December 31, 2026)

The current manifest has **40 distinct source-file versions**, of which **35** are selected for the pinned Lean 4.19 fresh verification target. Four separate companion files and the unchanged old constructive-exchange draft are excluded; its corrected version is included. Counts concern source versions and explicit axiom reports, not unique physical laws.

Seven [new independent modules](lean-4.19/invariant-governance/) contain 68 theorem declarations with fresh kernel checks: admissibility (9), finite spectral matching and contraction (19), reverse GR/SM algebra (17), matrix matching (5), dispersion polynomial (5), reference principal symbols (8), corrected constructive exchange (5). The old finite-canonical draft passed all 9 existing reports **without modifying its source bytes**. The old constructive-exchange draft failed due to a noncomputable real division definition; the new version fixes this and adds five explicit reports. BRIDGE-009–013 and SYNC-006 ComparativePhysics were freshly checked and moved from pending-check to archived-check with new logs. No original archived report or source is overwritten. The local verification run passed 33 manifest targets; the two subsequently added modules (Dispersion and ReferencePrincipal) separately passed. Together all 35 active source versions and 513 explicit reports were freshly checked. Counts include overlapping historical versions and helper lemmas.

| Module | Fresh check log | Scope |
|---|---|---|
| [Admissibility](lean-4.19/invariant-governance/Admissibility.lean) | [9](logs/ug-Admissibility.log) | logical classification, representational equivalence |
| [Spectral matching](lean-4.19/invariant-governance/SpectralMatching.lean) | [19](logs/ug-SpectralMatching.log) | finite variance, strict distinction, no uniform floor, scalar contraction limit |
| [Reverse GRSM](lean-4.19/invariant-governance/ReverseGRSM.lean) | [17](logs/ug-ReverseGRSM.log) | algebraic Ward, coupling, anomaly and mass matrices; Gram positivity, block square |
| [Matrix matching](lean-4.19/invariant-governance/MatrixMatching.lean) | [5](logs/ug-MatrixMatching.log) | actual matrix normalizer algebra, congruence and scalar relative bound |
| [Dispersion](lean-4.19/invariant-governance/Dispersion.lean) | [5](logs/ug-Dispersion.log) | LSR.061–063 / RTR (50)–(53) polynomial matching |
| [Reference principal](lean-4.19/invariant-governance/ReferencePrincipal.lean) | [8](logs/ug-ReferencePrincipal.log) | flat Maxwell characteristic kernel, wave and Clifford identity |
| [Constructive exchange](lean-4.19/invariant-governance/ConstructiveExchange.lean) | [5](logs/ug-ConstructiveExchange.log) | corrected finite algebra version |
| [Finite canonical archive](lean-4.19/drafts/TFT_Finite_Canonical_Draft.lean) | [9](logs/ug-finite-canonical.log) | existing source verified unchanged |
| [Spectral decoupling](lean-4.19/bridge-009-013/SpectralDecoupling.lean) | [18](logs/ug-recheck-SpectralDecoupling.log) | existing pending candidate verified |
| [Comparative physics](lean-4.19/comparative-physics/ComparativePhysics.lean) | [7](logs/ug-recheck-ComparativePhysics.log) | existing pending candidate verified |

See [proof coverage and remaining gaps](../docs/invariant-governance/proof-coverage.csv), [declaration inventory](../docs/invariant-governance/lean-declarations.csv) and [new baseline](../docs/invariant-governance/README.md). The integrated cases are scoped statements, not complete GR, SM, interacting Fock-space or continuum theorems. The older collection summary below is retained as a historical record and does not supersede the current manifest.

## Historical collection summary

This collection exposes **21 historical Lean source versions** recovered from the existing repository (35 historical archive source occurrences), plus one new BRIDGE-009–013 formalization candidate and nine freshly checked COSMO/BRIDGE sources and one merged Polyakov module (32 total distinct versions, 46 direct source occurrences). Source bytes are preserved exactly; duplicate bytes have one organized location. Both versions of `TFT_Core_Proofs.lean` are kept separately.

| Source group | Files | Status | Evidence |
| --- | ---: | --- | --- |
| [Proof series](lean-4.19/proof-series/) | 3 | Archived check | [Log](logs/proof-series.log) |
| [Kernel foundation](lean-4.19/kernel-verified/) | 5 | Archived check | [Log](logs/kernel-foundation.log) |
| [C36](lean-4.19/c36/) | 3 | Archived check | [Log](logs/c36.log) |
| [Bridge 001](lean-4.19/bridge-001/) | 1 | Archived check | [Log](logs/bridge-001.log) |
| [Bridge 002](lean-4.19/bridge-002/) | 1 | Archived check | [Log](logs/bridge-002.log) |
| [Bridge 003](lean-4.19/bridge-003/) | 1 | Archived check | [Log](logs/bridge-003.log) |
| [Bridge 004](lean-4.19/bridge-004/) | 1 | Archived check | [Log](logs/bridge-004.log) |
| [BRIDGE-009–013](lean-4.19/bridge-009-013/) | 1 | Pending fresh kernel check | [Lean source](lean-4.19/bridge-009-013/SpectralDecoupling.lean); no archived log |
| [COSMO-019–022](lean-4.19/cosmo-019-022/) | 2 | Fresh check (2026-12-30) | [22 exact statements](logs/cosmo-019-021.log); [12 conditional implications](logs/cosmo-022.log) |
| [COSMO-023](lean-4.19/cosmo-023/) | 1 | Fresh check (2026-12-30) | [13 finite-sum/scalar statements](logs/cosmo-023.log) |
| [COSMO-024](lean-4.19/cosmo-024/) | 1 | Fresh check (2026-12-30) | [24 source and backreaction algebra declarations](logs/cosmo-024.log) |
| [BRIDGE-014 core](lean-4.19/bridge-014/) | 1 | Fresh check (2026-12-30) | [8 tensor and constraint declarations](logs/bridge-014-core.log) |
| [COSMO-025](lean-4.19/cosmo-025/) | 1 | Fresh check (2026-12-30) | [24 exact induced-response declarations](logs/cosmo-025.log) |
| [COSMO-026](lean-4.19/cosmo-026/) | 1 | Fresh check (2026-12-30; Std only) | [26 constraint and discrete algebra statements](logs/cosmo-026.log) |
| [Polyakov](lean-4.19/polyakov/) | 1 | Merged check | [11 reports](logs/polyakov-worldsheet.log) |
| [COSMO-027](lean-4.19/cosmo-027/) | 1 | Fresh check (Lean 4.19.0, Std) | [17 statements](logs/cosmo-027.log) |
| [COSMO-028](lean-4.19/cosmo-028/) | 1 | Fresh check (Lean 4.19.0 Std) | [10 reports](logs/cosmo-028.log) |
| [Finite canonical and exchange drafts](lean-4.19/drafts/) | 2 | Not verified in their supplied archives | Not included in default verification |
| [Separate Lean companion](companion/) | 4 | Archived, unverified here | Original toolchain/configuration preserved |

The archived proof series and kernel foundation overlap. Counts of axiom-dependency reports must not be added and described as unique theorems or physical laws. A check applies to the version and exact formal statement in the source, not to every claim in the corresponding manuscript.

- [Source manifest](source-manifest.csv) — SHA-256 hashes, version-specific status and corresponding reports.
- [Source provenance](source-provenance.csv) — original archive/member names; retired root aliases are in the migration ledger.
- [Calibration log](logs/calibration.log) and [renormalized selection log](logs/renormalized-selection.log) — individual archived checks.

## Fresh verification (Lean 4.19.0)

Toolchain: `leanprover/lean4:v4.19.0`. Mathlib revision: `c44e0c8ee63ca166450922a373c7409c5d26b00b`, matching the archived verification logs. With Elan installed:

```bash
cd formal/lean-4.19
lake update
lake exe cache get
bash verify.sh
```

The script checks each manifest-selected archived-check or pending-check source version independently (so overlapping declaration names do not collide). It rejects failed compilation, admitted-proof diagnostics, unexpected axiom dependencies or missing dependency reports for explicit `#print axioms` commands. Standard reported dependencies allowed are `propext`, `Classical.choice` and `Quot.sound`. The script writes fresh logs under a temporary directory by default (or a path supplied in `TFT_LOG_DIR`); archived logs remain untouched.

The default target includes the now-verified BRIDGE-009–013 and comparative-physics modules, the unchanged verified canonical draft, and the corrected constructive exchange version. It excludes the original noncompiling constructive exchange draft and separate companion. Do not interpret a successful compilation of a sublemma as a full proof of the corresponding physical claim.

The companion has its own archived Lean 4.37.1 configuration. Its import-compatible directory layout comes from the organized collection. Do not mix it into the Lean 4.19 project or assume its dependencies are available or verified.

## Scope

Archived outputs record prior verification. Fresh CI is a separate check, and its outcome must be observed rather than presumed. A finite, conditional Lean theorem is not a proof of a physical continuum limit.

COSMO-019–022 verifies rational consequences of archived weights and stencil entries, geometric probe linear algebra and scalar implications of a spectral enclosure. The external analytic stability theorem, Gauss-invariant spin-network argument, projector-rank transport, and continuum limit are not kernel-formalized. See [COSMO checkpoint](../docs/cosmo/README.md).

COSMO-024 and BRIDGE-014 formalize the paired metric-source/inverse identities, conditional bilinear-form backreaction, algebraic tensor factors, physical projector range and simultaneous constraint preservation. The SU(2) operator construction is analytic; geometric dynamics, nonzero-coupling spectral response, and a fully formalized interacting Hilbert-space theory remain open.

COSMO-023 freshly verifies the finite-sum moment split, conditional many-source frame criterion and local-to-uniform residue arithmetic. The local rotor reset, Casimir commutator and physical operator arguments remain analytic.

COSMO-025 checks the leading channel-weight and inverse spectral moment arithmetic, static and inertial coefficient identities, scalar Euclidean kernel increment/remainder, trace cancellation and spatial Fourier factors. The operator analytic perturbation, representation theory, and quantum metric dynamics are not kernel-formalized.

COSMO-026 checks discrete dimension tables, conditional finite spectral support, constraint and axial-displacement algebra, and a cleared Regge Hessian identity. The analytic spectral theorem, Dirac/ADM brackets and tetrahedral differentiation remain outside the kernel scope. It was freshly checked with Lean 4.19.0 and Std only.

COSMO-027 formalizes cleared axial residual and Ward arithmetic, scalar pure-frame cancellation, two-dimensional trace obstruction, refinement scaling arithmetic and finite N=4 spin energy enumeration. The analytic phase-space arguments and numerical solver remain outside its scope.

The historical selection was 26 source versions; the current manifest selects 35. This is a target count, while actual pass counts are recorded by verify.sh. SEL-001 is not Lean-checked.

## SLR-611 finite spectral-survival extension

[SLR-611](lean-4.19/slr-611/SpectralSurvival.lean) adds 24 theorem declarations with a fresh [Lean 4.19.0 axiom audit](logs/slr-611-spectral-survival.log). Only propext, Classical.choice and Quot.sound occur. The module is registered as archived-check and included in the independent source verification script. [Row-level coverage](../registers/spectral-legendre/proof-coverage.csv) explicitly distinguishes the finite versions and related sublemmas from unformalized identities, hypotheses and open targets. No microscopic continuum result is inferred from these checks.

## TFT-SLR-613E–H exact companion

[PairedResponse.lean](lean-4.19/slr-613/PairedResponse.lean) adds twelve freshly checked declarations; [axiom audit](logs/slr613-exact.log). These scalar and finite spectral components complement the seven merged SLR-613 declarations. The graph, rational witnesses and uniform microscopic proof are outside Lean.

## TFT-SLR-614

[LocalWitness.lean](lean-4.19/slr-614/LocalWitness.lean) adds ten [checked scalar and finite-spectral declarations](logs/slr614.log), with no custom axioms or admissions. Local operator counting and compactness/minimax are analytical in the [proof manuscript](../reproducibility/slr-614/proofs.pdf); no microscopic all-size contrast is asserted.

## TFT-SLR-615

[ScalarFloor.lean](lean-4.19/slr-615/ScalarFloor.lean) adds ten [checked scalar and finite-sum components](logs/slr615.log). The gauge/Marshall construction and compactness argument are analytical; the exact patch and interval results have integer rational replay. No uniform positive scalar lower bound has been formalized or proved.

## TFT-SLR-DIM-002

[Dimensional.lean](lean-4.19/slr-dim-002/Dimensional.lean) adds seven [checked scalar arithmetic declarations](logs/slr-dim-002.log). Graph spectral convergence and microscopic local counting are analytical, not kernel-formalized.
