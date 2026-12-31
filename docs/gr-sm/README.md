# GR + SM constructive bridge map

**TFT-GRSM checkpoint — December 30, 2026.** This is a dependency and obstruction program, not a claim that general relativity and the Standard Model have already been derived from FM.18. The desired outcome is the common low-energy GR + SM effective dynamics, with its field content, global structure, parameters and errors computed from one specified microscopic model. A nonperturbative ultraviolet completion is a stronger, separate goal.

**New strategy:** [TFT-UG-001](../invariant-governance/README.md) starts from the independent empirical reference and meets this constructive bridge map at the physical source-response interface. The 26 nodes retain their historical proof statuses.

## How to read it

- [Conditional reconstruction and new mathematical bridges](conditional-reconstruction.md): explicit variations, gauge/fermion algebra, electroweak symmetry breaking, running, stress exchange and finite joint source identities.
- [Obstruction campaign](obstruction-campaign.md): concrete pass/fail calculations, required data and proposed proof order.
- [Bridge register](bridge-register.csv): 26 named nodes, dependencies, original anchors, exact acceptance tests.
- [Equation crosswalk](equation-bridge-crosswalk.csv): all 2,290 canonical raw groups, all 324 published equation blocks, all 2,720 historical concordance rows, all 18 original dependency phases and 18 correction rows, FM.01–36 plus three separately identified working crosswalk entries, B.1–43, C36.01–36, C00–22, and SA.01–29 (5,540 routed records total). Routing is an index, not a proof or inferred equation equivalence.
- [Registry sources and reproducibility](../../computational/gr-sm/README.md): original register references and hashes, exact algebra and noncommuting response test, independent dependency validation.

The new identifiers GRSM.B01–B26 and GRSM.T01–T05 do **not** renumber the original B-, FM-, R-, SA-, CAL-, C36- or UFT-series. The source equation inventory explicitly labels all raw canonical groups as pending individual equation audit; this map preserves that status. A source string, a proof under hypotheses, a kernel-checked lemma, a computational certificate and a physical identification are different objects.

## Two coupled reconstruction paths

```mermaid
flowchart TD
  A["B01: One archived microscopic specification"] --> B["B02: Physical joint sources"]
  A --> C["B03: Refinement & locality"]
  B --> D["B04: Controlled joint effective limit"]
  C --> D
  D --> E["B05: Relativistic positive continuum"]
  E --> G["B06–07: Dimension, metric & common cone"]
  G --> H["B08: Nonlinear gravitational constraints"]
  H --> I["B09–10: Einstein dynamics & normalization"]
  E --> J["B11–14: Gauge algebra, chiral matter & anomaly tests"]
  B --> K["B15 / B22: Electronic scalar and mixed response"]
  J --> L["B16–20: Gauge kinetics, Higgs, flavor, RG & quantum consistency"]
  K --> L
  I --> M["B21: Joint Ward identities & stress coupling"]
  L --> M
  M --> N["B23: EFT corrections"]
  N --> O["B24: Independent parameter matching"]
  O --> P["B25–26: GR/SM observables & neutrino extension"]
  classDef open fill:#fff3df,stroke:#bd8025,color:#3b2a10
  class B,C,D,E,H,K,O open
```

The diagram compresses the full acyclic register. Arrows indicate required inputs, never a proof that the antecedent already holds.

## Evidence hierarchy and the shortest bottleneck chain

| Layer | What the archive establishes | Missing bridge |
| --- | --- | --- |
| Finite specification | FM.01–36, B.1–11; projected finite Hamiltonian, exact model-specific Gauss fibers, finite spectra, controlled small-hopping Feshbach | B01–04: one model-to-action equivalence and uniform joint-source limit |
| Geometry | CAL.464–486 conditional 600-cell reconstruction; finite seam cost and competing kinetic signs | B03, B06–10: derive selection, dimension, causal metric, dynamical massless tensor, normalization |
| Positive spectral response | B.12–16, C00/04, kernel foundation; dense-probe spectral edge under hypotheses | B04–05: continuum local measure/correlations and physical probe maps |
| Internal gauge | FM.05–13: residual V4; C36 is another finite Z4 gauge benchmark; exact gauge projection | B11–14: connected effective Lie algebra, chiral matter, global form; not just relabeling V4 |
| Source response | Bridges 002–003 finite exchange and current; Bridge 004 positive auxiliary scalar slope and mixed relative SU(2) response | B15–16, B22: same electronic projected source family, physical matching and contact terms |
| GR form | URS R116–137, R141–180 and ADM P0312 imply Einstein dynamics under their geometric assumptions | B06–10: derive the assumptions and coefficient from microscopic sources |
| SM form | URS P0201–02, P0313–17 and C20 conditional anomalies, Higgs and perturbative RG | B11–20: actual representation, gauge normalization, flavor, continuum quantization |
| Joint physical identification | B.38–43: observational nonselection and acceptance criteria; URS P0322–24 | B21–26: stress/gauge coupling from the same action, EFT errors, independently calibrated parameters and observations |

## What is newly established here

| ID | Result | Level |
| --- | --- | --- |
| GRSM.T01 | Exact necessary-and-sufficient common principal-symbol factorization test, when the reference kinetic block is nonsingular | Conditional linear algebra; exact symbolic examples |
| GRSM.T02 | Unique relative hypercharges of a **specified** minimal family under Yukawa invariance and mixed anomaly equations; all listed local anomalies then cancel | Conditional algebra; rank and rational certificates |
| GRSM.T03 | Exact maximal central kernel Z6 of that specified family plus Higgs in integer hypercharge normalization | Conditional group representation argument; finite center enumeration |
| GRSM.T04 | Joint metric/gauge Ward identity and paired stress exchange equations | Conditional continuum variation of a common invariant functional |
| GRSM.T05 | Third mixed electronic Gibbs derivative with all contact insertions for any smooth fixed-gauge-projection family | Exact finite analytic theorem; noncommuting two-level symbolic check |

None of T01–T05 establishes the missing microscopic operator maps by itself. They convert necessary steps into checkable equalities and prevent circular claims. They are not newly kernel-formalized. The archived Bridge 004 Lean source supplies 14 separate prior dependency reports; its continuous integral proof is an analytic/interval certificate, not one Lean theorem.

## Central target

With natural units and a specified regime, the joint effective functional must reduce to the Einstein-Hilbert plus correctly normalized chiral gauge-Higgs-matter functional, including the allowed corrections and quantum matching terms. In particular, each term must be obtained as a derivative of **one** projected microscopic source functional, not spliced from independently calibrated effective theories.

```math
\Gamma_h[J_g,J_A,J_H,J_\psi]\longrightarrow\Gamma_{\mathrm{GR+SM}}[g,A,H,\psi]+\Delta\Gamma
```

The symbol means controlled convergence of the appropriate effective action or generating functionals (and their functional derivatives after the respective Legendre transformation); sources J are not the classical fields. The field dictionary, normalization, Schur/Legendre construction, state, gauge fixing/quotient and convergence topology must be specified. GR in the infrared and the SM in its measured regime are not an exact all-energy quantum identity.

## TFT-BRIDGE-005 checkpoint

[Electronic scalar alignment and geometric mixed response](bridge-005-electronic-source.md) extends this map with GRSM.T06–T12 and ES.01–10, including an explicit electronic source, exact polarized atomic trace, all-orders finite-temperature alignment, a contact-preserving mixed response, a topology-delayed Gibbs bound and exact leading coefficients with opposite signs on the 600-cell and seam geometries. The [new proof register](bridge-005-proof-register.csv) and [computations](../../computational/bridge-005/README.md) record the scope. The homogeneous spin-source dictionary is not the electroweak scalar dictionary and cannot exactly match SA.05 over an open source interval. B02 remains partial, B15 open and B22 finite. The 26-node obligation map and 5,540-row historic routing are unchanged.

## Immediate next move (updated)

Continue **TFT-BRIDGE-006** as a proposed orbit-resolved electronic source-map investigation, beginning with B02/B15/B22. The homogeneous common spin source is gauge-admissible and gives a positive scalar slope, but the independent-orbit counterexample and linear-versus-quadratic functional obstruction prevent exact identification with the auxiliary scalar model. Derive distinct electronic channel insertions and evaluate their mixed responses, including the current contact and projected loop coefficients. Establish normalization, physical weak representation and controlled locality/temperature estimates. B03 and B06–08 remain parallel geometry and gravitational obligations. No status is upgraded purely from the finite result.

## TFT-BRIDGE-006 and archive reconciliation

The [original complete bridge campaign](../../reproducibility/grsm-complete-bridge/) was restored with all 31 original files, and the [Bridge 005 checkpoint snapshot](../../reproducibility/bridge-005-snapshot/) preserves all 44 checkpoint entries. At repository commit 8fc786899e7e49f22513db4884e8d2011c9f2b59 all 31 campaign Git blob hashes matched the original; the previous head's 17 Bridge 005 extension files also matched. The original 45-node map is historical and is not silently merged with the active 26-node map.

[TFT-BRIDGE-006](bridge-006-orbit-resolved-source.md) proves exact orbit-source locality in the high-temperature Taylor series, the full-rank canonical leading transport formula and a positive adjacent-orbit cross coefficient. It establishes a conditional pair-contact spin decomposition and a finite sign interval. GRSM.T13–T19 and OR.01–10 are new identifiers. The independent-channel sign opposes the homogeneous tendency from Bridge 005, demonstrating source nonselection even with nonzero hopping in the stated regime. Physical scalar, weak representation and continuum identification stay open. [Current consolidated registries](../../registers/grsm-progress/) retain all historical rows and add this bridge.

## TFT-BRIDGE-007: Low-energy response selection

[Bridge 007](bridge-007-source-selection.md) establishes a strict staggered susceptibility sign, unique maximal spatial response under the local spin trace norm, and strong-coupling transfer for the identity-spin Hamiltonian. It proves a source-normalization obstruction and derives the covariant second-order exchange with the original nontrivial spin transporter. An exact 600-cell loop has nonidentity SO(3) holonomy, so the original spin transporter cannot be removed by local frames. The [past derivation reconciliation](past-derivation-reconciliation.md) records the recovered SM and GR results and their scope. New GRSM.T20–T27 and MS.01–11 do not supersede historical IDs; the [current registries](../../registers/grsm-progress/) preserve all earlier records. B02/B03/B04/B15/B22/B24 remain open for actual physical matching, and the continuum GR and SM obligations are unchanged.

## TFT-BRIDGE-008: Geometric frustration and covariant response

[Bridge 008](bridge-008-geometric-frustration.md) proves two orthogonal based half-turn holonomies on the regular 600-cell lift, absence of a nonzero parallel adjoint vector, positivity of the finite connection Laplacian and strict coherent-product frustration. Its historical numerical evaluation reported axial staggered response about 72.79 times the largest transverse response. That value requires recomputation: the BRIDGE-009–013 precision correction found float16 square-root rounding, and the corrected low-wave transverse source is not the old maximum. See the [numerical correction ledger](bridge-009-013-numerical-corrections.csv). Neither historical nor corrected numerical results are interval-certified full graph vacuum bounds. GRSM.T28–T33 and GF.01–09 are appended to the [consolidated registries](../../registers/grsm-progress/). No continuum or physical identification gate is closed. The next target is the full covariant susceptibility eigenspace and its physical normalization/refinement.

## TFT-BRIDGE-009–013: Source-resolved spectral survival

The [reconciled continuation](bridge-009-013-spectral-decoupling.md) records the precision correction, exact signed-cycle geometric floor, collinear-source first-moment bound, conditional variance and susceptibility suppression, and necessary response-normalization criterion. The [local proof lineage](../../computational/bridge-009-013/proof_lineage.csv) does not alter the 26 GRSM acceptance gates or original identifiers. The [Lean formalization](../../formal/lean-4.19/bridge-009-013/SpectralDecoupling.lean) is pending fresh kernel verification. BRIDGE-014 is the next finite-size and sector certification target.

[Reconciliation of the supplied 19-page GR–SM reconstruction](reconstruction-manuscript-reconciliation.md) records the current equation routing, preserves original bytes, and separates PCV-001/002 controls from COSMO-027 microscopic phase-space work.
