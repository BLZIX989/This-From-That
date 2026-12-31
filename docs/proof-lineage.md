# Proof lineage and open obligations

This is a proof-centered checkpoint. The repository retains the exact source statements, analytical derivations, recorded computational evidence and limitations of the research campaign. A checked Lean lemma does not certify every claim of its surrounding manuscript.

| Proof layer | Authoritative evidence | Boundary of the result |
| --- | --- | --- |
| Formal spectral and algebraic foundation | [Kernel foundation](../manuscripts/formal-foundations/TFT_Kernel_Verified_Foundation.pdf), [proof volumes](../manuscripts/formal-foundations/), [Lean source manifest](../formal/source-manifest.csv) | Finite and conditional mathematical statements, not physical reconstruction |
| Corrected proof campaign (C00–C22) | [Integrated collection](../manuscripts/formal-foundations/TFT_Integrated_Proof_Collection.pdf), [claim cards](registers/01_Proof_Series/TFT_claim_cards.csv), [proof archive](../reproducibility/formal-foundations/TFT_Proof_Series_Reproducibility.zip) | Superseded individual working sheets replaced by corrected statements and dispositions |
| Finite canonical specification | [FM.01–FM.36](../manuscripts/finite-microscopic/TFT_Finite_Canonical_Equations.pdf), [finite archive](../reproducibility/finite-microscopic/TFT_Finite_Canonical_Reproducibility.zip) | Specified projectivity-twisted finite gauge model; not universal physical dynamics |
| Gauge benchmarks and exchange | [C36](../manuscripts/finite-microscopic/This_From_That_C36.pdf), [constructive exchange](../manuscripts/finite-microscopic/TFT_Constructive_Exchange.pdf) | Distinct finite models; analytical and computational claims must not be conflated with kernel-checked sublemmas |
| Geometry and selection | [CAL reconciliation](../manuscripts/calibration-geometry/TFT_Reconciled_Geometry_and_Fields.pdf), [CAL packages](../reproducibility/calibration-geometry/) | Atomic, hopping, and geometry comparison certificates include adverse signs and counterexamples; no unrestricted geometry selection theorem |
| Scalar alignment | [Shared transport selection](../manuscripts/calibration-geometry/TFT_CAL_Shared_Transport_Selection.pdf), [master response reconstruction](../manuscripts/calibration-geometry/TFT_CAL_Master_Response_Reconstruction.pdf) | Conditional auxiliary alignment and fixed-geometry Hessian; physical embedding, normalization and matching remain open |
| Bridge 001–004 | [Manuscripts](../manuscripts/bridges/), [reproducibility packages](../reproducibility/bridges/) | Controlled finite exchange and spectral-current response, including order exclusions. The current is a dimensionless external phase derivative, not yet the measured electromagnetic current. |
| Independent physical identification | [Canonical reference](canonical-equations.md#physical-validation-and-open-problems) | Continuum limit, physical normalization, observable matching and empirical tests remain open |

## Historical Bridge 004 result and next proof target: TFT-BRIDGE-005

[Bridge 004](../manuscripts/bridges/TFT_BRIDGE_004_Scalar_Alignment.pdf) reconstructs a weighted auxiliary shared-transport source with strictly positive scalar-discrepancy slope and nonpositive second derivative. It proves the mixed relative-SU(2) response identity and rigorously encloses a negative mixed sign at a specified symmetric orthogonal endpoint. The unequal-weight aligned sign is a numerical diagnostic only. Its 14 archived Lean declarations verify algebraic substatements, not the continuous integral or physical matching.

[GR + SM constructive bridge map](gr-sm/README.md) now links the original equation registries to 26 acceptance tests, with conditional derivations and exact finite certificates. The next finite target is an actual electronic scalar-source map on the FM.18 physical sector. The new third mixed electronic Gibbs derivative (GRSM.T05) supplies all necessary contact/cumulant terms, but deriving the electronic insertion family, identifying the physical electromagnetic phase and c_R, and controlling the matching remain open.

## Historical Bridge 005 result and proposed Bridge 006

[Electronic scalar alignment and geometric mixed response](gr-sm/bridge-005-electronic-source.md) supplies GRSM.T06–T12. Strict alignment for a shared microscopic spin source, zero alignment for split orbit probes at a=0, the polarized atomic character trace and the exact full finite Gibbs loop coefficient have analytical proofs with integer/rational certificates. The selected phase-edge coefficient has opposite leading high-temperature signs on the 600-cell and seam graphs. The source is a candidate external spin dictionary, not a physical Higgs assignment; exact auxiliary functional equality is excluded for it. Continue Bridge 006 on independent orbit-resolved channels and low-energy electronic pair vertices. The physical GR/SM acceptance map is unchanged. No new Lean run is claimed.

## Exclusion policy

- Retain analytical results, exact certificates, documented numerical checks, corrections, negative results, and required source dependencies.
- Keep distinct Lean source versions and original self-contained proof ZIPs, with drafts and companion material explicitly marked unverified. Embedded duplicate files in these ZIPs and experiment-local imports are intentionally retained for reproducibility.
- Omit standalone superseded notes, broad conceptual syntheses, raw search captures, third-party references, and unrelated media. The [archive migration ledger](archive-import-manifest.csv) records the selection; previously committed originals remain in Git history. The uploaded archive itself is not modified.
- No new theorem or physical identification is implied by publication in this checkpoint.

TFT-BRIDGE-006 extends GRSM.T01–T12 with GRSM.T13–T19 and OR.01–10. The finite identities, conditional contact theorem, distance exclusion, exact leading coefficient, adjacent sign, phase interference and sign interval are proved analytically in the Bridge 006 manuscript. The 38 exact assertions are a separate computational certificate, not a kernel check. No historical IDs are superseded.

TFT-BRIDGE-007 (the new continuation of Bridge 006, distinct from the earlier map's historical same-name label) extends GRSM.T01–T19 by GRSM.T20–T27 and MS.01–11. The finite spin susceptibility proof depends on FM.34–35 and the established EX.03–14 maximal-spin singlet theorem in the identity-spin benchmark. The rotated exchange and exact SO(3) holonomy obstruction use CAL.524 and original projectivity. All new claims are finite analytic proofs/conditional responses or explicit mathematical obstructions, independently supported by exact computational checks; no new Lean kernel check. The past derivation reconciliation retains the prior conditional GR and Standard Model results.

Bridge 008: GRSM.T28–T33 / GF.01–09 extend MS.09–10 and MS.06–08. Exact orthogonal based holonomies imply a positive finite connection Laplacian and coherent-product frustration; loop quantum response is numerical evidence only. No historical equation is superseded.

## Historical BRIDGE-009–013 continuation and next frontier

The [continuation](gr-sm/bridge-009-013-spectral-decoupling.md) reconciles the earlier transported spin-two chain, corrects the float16 square-root defect, reproduces published finite M=0 gaps and proves a conditional collinear-source spectral-decoupling bound. The GF.05 / GRSM.T30 numerical estimates are superseded or flagged for recalculation by the [correction ledger](gr-sm/bridge-009-013-numerical-corrections.csv); historical source bytes and identifiers remain unchanged. Exact symbolic and numerical results are distinguished from the separately added [pending Lean check](../formal/lean-4.19/bridge-009-013/SpectralDecoupling.lean). BRIDGE-014 is certified finite-size scaling, source-threshold and normalization analysis; no continuum mass gap or physical field identification is certified.

## Current target

See [current frontier](current-frontier.md), [SEL-001](../computational/sel-001/README.md) and [evidence ledger](evidence-ledger.csv). Earlier next-target headings record historical checkpoints, not competing current priorities.
