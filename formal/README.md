# Formal verification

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

The script checks each of the 25 previously or freshly checked source versions and the new BRIDGE-009–013 pending-check candidate independently (so overlapping declaration names do not collide). It rejects failed compilation, admitted-proof diagnostics, unexpected axiom dependencies or missing dependency reports for explicit `#print axioms` commands. Standard reported dependencies allowed are `propext`, `Classical.choice` and `Quot.sound`. The script writes fresh logs under a temporary directory by default (or a path supplied in `TFT_LOG_DIR`); archived logs remain untouched.

The default target attempts the new BRIDGE-009–013 source and validates its explicit axiom reports, but does not attempt the two historical drafts. Its pending-check status is not a claim of successful fresh verification. To examine them independently, run `lake env lean drafts/TFT_Finite_Canonical_Draft.lean` or `lake env lean drafts/TFT_Constructive_Exchange_Draft.lean`. Do not interpret a successful compilation of a sublemma as a full proof of the corresponding physical claim.

The companion has its own archived Lean 4.37.1 configuration. Its import-compatible directory layout comes from the organized collection. Do not mix it into the Lean 4.19 project or assume its dependencies are available or verified.

## Scope

Archived outputs record prior verification. Fresh CI is a separate check, and its outcome must be observed rather than presumed. A finite, conditional Lean theorem is not a proof of a physical continuum limit.

COSMO-019–022 verifies rational consequences of archived weights and stencil entries, geometric probe linear algebra and scalar implications of a spectral enclosure. The external analytic stability theorem, Gauss-invariant spin-network argument, projector-rank transport, and continuum limit are not kernel-formalized. See [COSMO checkpoint](../docs/cosmo/README.md).

COSMO-024 and BRIDGE-014 formalize the paired metric-source/inverse identities, conditional bilinear-form backreaction, algebraic tensor factors, physical projector range and simultaneous constraint preservation. The SU(2) operator construction is analytic; geometric dynamics, nonzero-coupling spectral response, and a fully formalized interacting Hilbert-space theory remain open.

COSMO-023 freshly verifies the finite-sum moment split, conditional many-source frame criterion and local-to-uniform residue arithmetic. The local rotor reset, Casimir commutator and physical operator arguments remain analytic.

COSMO-025 checks the leading channel-weight and inverse spectral moment arithmetic, static and inertial coefficient identities, scalar Euclidean kernel increment/remainder, trace cancellation and spatial Fourier factors. The operator analytic perturbation, representation theory, and quantum metric dynamics are not kernel-formalized.

COSMO-026 checks discrete dimension tables, conditional finite spectral support, constraint and axial-displacement algebra, and a cleared Regge Hessian identity. The analytic spectral theorem, Dirac/ADM brackets and tetrahedral differentiation remain outside the kernel scope. It was freshly checked with Lean 4.19.0 and Std only.

COSMO-027 formalizes cleared axial residual and Ward arithmetic, scalar pure-frame cancellation, two-dimensional trace obstruction, refinement scaling arithmetic and finite N=4 spin energy enumeration. The analytic phase-space arguments and numerical solver remain outside its scope.

The default selection is 26 source versions: 25 archived-check and one pending-check, as selected by verify.sh from source-manifest.csv. This is a target count, not a fresh pass count. SEL-001 is not Lean-checked.
