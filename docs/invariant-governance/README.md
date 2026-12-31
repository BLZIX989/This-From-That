# TFT-UG-001 — Unity Without Degeneracy: reverse-first research baseline

**31 December 2026 | Base commit:** `8dbdbb66046c90815790306ed01ce35f1fe4b237`
**Research objective:** determine which relationships any admissible description of the observed GR + SM regime must satisfy, and whether the original relational transport dynamics can reproduce those relationships without fitting them in advance.

> The deepest form of unification may not be the reduction of everything to one equation, but the discovery of what no physically admissible equation can violate.

This checkpoint changes the research order, not FM.18, the original action, the canonical equation register, or the 26 GRSM acceptance gates. It neither posits a unique UV completion nor asserts multiple inequivalent UV completions exist. It preserves the forward investigations as independent constraints and counterexamples. Physical identification, mathematical proof and microscopic derivation remain separate. GUT-GCI-001 statuses are not promoted.

## 1. Four levels and three proposition classes

| Level | Mathematical question | Required evidence |
|---|---|---|
| I — Representational invariance | Do two descriptions induce the same specified predictions? | Exhibit the prediction map or invertible physical field/gauge transformation. Restricted observational equivalence is not full theoretical equivalence. |
| II — Dynamical universality | Do independent initial systems approach the same renormalized data? | Prove convergence on a specified basin, with a regulator, observable and error. |
| III — Structural necessity | Does every member of a specified nonempty admissible class obey a relation? | Deduce it from independent assumptions. |
| IV — Necessary differentiation | Is some invariant distinction strictly positive for each admissible realization? Is there also a uniform floor? | Separate pointwise strictness from uniform lower bounds; prove each independently. |

Let A be a nonempty class of theories (at a fixed regime and accuracy), R a proposition about a physical observable. Define N+ by ∀ T∈A, R(T); N− by ∀ T∈A, ¬R(T); N0 by *both* an admissible witness satisfying R and one violating it. Unknown to us is an epistemic status, not a proof of N0. Narrowing A preserves previously proved necessary/prohibited relations but can resolve N0. Nonemptiness must be checked so there is no vacuous classification. Identifying A with the solutions of the desired equation would be circular. These logical statements are formalized in [Admissibility.lean](../../formal/lean-4.19/invariant-governance/Admissibility.lean).

## 2. Reverse path: empirical effective physics, not a fitted UV model

Work in natural units, mostly-plus signature, with local Lorentz frames, spin structure where needed, and renormalized quantities at a declared scale. Adopt, as an observational reference rather than a microscopic axiom,

```math
\Gamma_{\rm ref}=\int d^4x\sqrt{-g}\left[\frac{M_{\rm Pl}^2}{2}(R-2\Lambda)
-\frac14\sum_A F^A_{\mu\nu}F_A^{\mu\nu}
-(D_\mu H)^\dagger D^\mu H-V(H)
+\mathcal L_{\rm chiral}+\mathcal L_{\rm Yukawa}\right]+\Delta\Gamma_{\rm EFT}.
```

Here M_Pl²=1/(8πG). The gauge Lie algebra is su(3)⊕su(2)⊕u(1) with couplings in covariant derivatives and field strengths; chiral matter is in the measured representations. The reference excludes an unsupported assumption of exact GR+SM at arbitrary energy. Neutrino mass operators or extensions are separate (B26); global form is an independent question. Higher-order operators, loop corrections, thresholds, background dependence and renormalization cannot be suppressed by definition. G, Λ, Yukawa matrices, v and gauge couplings are inputs until determined by a separate derivation and physical units.

| Reverse datum from established physics | Observable or theorem to extract | Forward target |
|---|---|---|
| Diffeomorphisms/local Lorentz and Einstein equations | Contracted Bianchi identity; covariant total stress conservation; on-shell tensor physical modes, positive residue; Einstein cubic vertices | B06–10, B21; COSMO-024–028. Do not confuse bare ADM Hessian with physical positivity. |
| Gauge redundancy / BRST or gauge quotient | Ward/Slavnov–Taylor identities, nilpotency in ordinary chain complex, conserved source; non-Abelian closure | B01–02, B11–14, B16, B20 |
| Chiral SM matter and charged Higgs doublet | Local/global anomaly tests, Yukawa invariant, massless photon and massive neutral direction | B12–15, B17–20; Bridge 004–007, GAUGE |
| Relativistic physical propagation | Common normalized principal symbol, mass shell and pole residue in one coordinate/clock system | B06–07, LSR.099, RTR (53) |
| Quantum unitarity/positivity on physical states | Nonnegative spectral measures, finite moment/Hankel inequalities; strict spectral distinction only when the source sees multiple energies | B04–05; SPG, BRIDGE-009–013 |
| Measured dimensionless ratios and observables | Scheme/scale-specific RG matching, uncertainties, weak angle, Newton response and flavor | B10, B18–19, B23–26; no arbitrary rescaling per sector |

The methodological precedent is consistency-based physics, not a new established theorem: see [Donoghue, gravitational EFT](https://arxiv.org/abs/gr-qc/9405057), [PDG 2024 electroweak reference](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-standard-model.pdf), [Weinberg 1964, soft spin-one and spin-two](https://doi.org/10.1103/PhysRev.135.B1049), [Poland–Rychkov–Vichi, conformal bootstrap](https://arxiv.org/abs/1805.04405), and [Adams et al., EFT positivity under S-matrix hypotheses](https://arxiv.org/abs/hep-th/0602178). Bootstrap hypotheses and soft-particle pole assumptions must be carried along; no generic UV uniqueness conclusion follows.

## 3. The actual meeting point

**Reverse:** reference physical action → physical constraints/quotient → measured fields, Ward identities and polarization data → renormalized two- and three-point response.

**Forward:** original B.1/FM.18 → physical projector and common gauge-covariant sources → H(q), connected resolvent moments and contact terms → controlled effective kernels.

Use the same source/field map, same physical projection, and one clock and spatial normalization. The natural interface is a *family of connected responses of one underlying system*, not the identity of the spatial Laplacian and an interacting Hamiltonian. On a fixed isolated-vacuum physical Hilbert space,

```math
\eta_a=P_\perp(\partial_a H)|0\rangle,\qquad
M^{(r)}_{ab}=\langle\eta_a,R_0^r\eta_b\rangle,\quad
R_0=(H-E_0)^{-1}_\perp,
```
```math
K_{ab}=\langle\partial_a\partial_bH\rangle_0-2\operatorname{Re}M^{(1)}_{ab},
\quad I_{ab}=2\hbar^2\operatorname{Re}M^{(3)}_{ab}.
```

These are the induced, even-frequency coefficients under the hypotheses in the LSR–RTR manuscripts. Berry/odd-frequency, direct, projection, contact and Schur effects may be required. Source distributions for massless continua need IR control; the inverse moments need not be finite. In a stable second-order massless physical channel with vanishing k=0 stiffness and full positive inertia, let C_s^{ij}=½ ∂_i∂_j K_s(0) after the physical reduction. The reverse principal-symbol target is

```math
I_s^{-1/2}C_s^{ij}I_s^{-1/2}\longrightarrow V^{ij}\mathbf1_s,
\qquad V^{ij}=c_*^2g^{ij}.
```

Only V is fixed by this test; separate c and g by independent clock/length calibration. The visible GR/SM principal tensor is a target at leading derivative order, not a statement about all dispersive/chiral plasma modes or effective cones on arbitrary backgrounds. Gauge constraints must be reduced before applying positivity. Massive sectors also require mass/pole/residue and representation data.

### First reverse theorem — flat reference principal symbols
For a fixed Minkowski covector k, let q(k)=η^{μν}k_μ k_ν. The reference Maxwell symbol on a vector amplitude a is P(k)a=q(k)a−k(k·a). It has P(k)k=0 identically. If q(k)≠0 then any kernel solution is a=k(k·a)/q(k), pure gauge. On transverse representatives it reduces to q(k)a; any nonzero amplitude has q(k)=0. Residual null pure-gauge amplitudes must still be quotiented; this condition is necessary, not a polarization-count or gauge-fixing theorem. A reference massless scalar or physical TT component satisfying q(k)u=0 and u≠0 has the same characteristic equation. A Dirac principal symbol squares to q(k)1 when the defining Clifford relations are imposed. This is the reverse common-cone check at the flat principal-symbol level, not a proof that microscopic physical gravitons or chiral fermions exist. [ReferencePrincipal.lean](../../formal/lean-4.19/invariant-governance/ReferencePrincipal.lean) checks the Maxwell kernel and wave support explicitly, the four-generator Clifford square identity, and the mostly-plus polynomial. It does not formalize the Einstein variation/TT projection or full Dirac quantization.

### UG.R01 — precise matching acceptance

For each independently identified sector, define

```math
\varepsilon_s(h)=\sup_{|k|=1,\,u\ne0}
 \frac{|u^\dagger(C_s^{ij}(h)-V^{ij}I_s(h))k_i k_j u|}
      {u^\dagger I_s(h) u}.
```

Finite spatial dimension and Hermitian polarization imply norm convergence iff ε_s→0 for each sector (polarization recovers off-diagonal spatial components). A sufficient test is I_s≥m_s1 and ||C_s^{ij}−V^{ij}I_s||≤m_sδ_s with δ_s→0. Mere raw mismatch tending to zero does not suffice when m_s→0: I=h and C=2hV yield C/I=2V. Invertible field congruence preserves the relative Rayleigh quotient and exact proportionality; coordinate rescaling cannot independently fix discrepancies between sectors.

A conditionally anchored contraction X_{n+1} with ||X_{n+1}||≤ρ||X_n||, 0≤ρ<1, implies ||X_n||≤ρ^n||X_0||→0. The new Lean limit theorem is scalar; the manuscript's continuous matrix flow is a separate analytic theorem. A connected consensus without anchoring can select agreement while leaving the common value free. Original FM.18 must establish such a flow or meet the direct error test; the illustration is not data from the model.

### UG.R02 — Ward consistency is a different target from spectral positivity

For a quadratic gauge field action K=DᵀMD with DB=0, KB=0 follows exactly. If M is positive definite, the converse follows by positivity of (DBλ)ᵀM(DBλ). Gauge-invariant stationary sources must annihilate the full gauge nullspace; orthogonality to all of ker K also matters. The finite matrix implication and scalar converse are checked in Lean; the general factorization converse and continuum functional Ward theorem remain separate.

Soft spin-two scattering imposes ∑η_a κ_a p_a=0 in addition to ordinary momentum conservation. If independent nonzero pairwise exchanges are tested in a connected domain (here all pairs with an anchor), algebra entails κ_s=κ_anchor. This is **conditional on** the exchange/Ward hypotheses; it is not a new proof of Weinberg's scattering theorem or gravitational emergence. Spin-one charge conservation allows distinct charges.

### UG.R03 — necessary differentiation in spectral data

For nonzero positive spectral weight and finite moments m_r=∫ E⁻ʳdμ(E), let dP=E⁻¹dμ/m₁, X=E⁻². Then

```math
m_1m_5-m_3^2=m_1^2\operatorname{Var}_P(X),\qquad
BJ-I^2=4\hbar^4(m_1m_5-m_3^2),
\qquad \frac{BJ}{I^2}-1=\frac{\operatorname{Var}_P(X)}{\mathbb E_P[X]^2}.
```

B=2m₁, I=2ℏ²m₃, J=2ℏ⁴m₅. Two distinct energies with positive weights imply strictness, not an unconditional uniform gap. At two normalized weights 1/2, x=1 and y=1+d, the inverse-square variance is d²/4 and approaches zero as d→0. Lean verifies the arbitrary finite weighted variance identity, nonnegative/strict cases, response scaling, injectivity of E→E⁻², and explicit no-uniform-floor family. General measure theorem, source-resolved actual poles and uniform continuum gap remain distinct.

### UG.R03a — sixth-order dispersion without forced degeneracy
Write x=k², y=ω² and assume the reduced, even-frequency pole equation K−Iy−Jy²−Ly³=0 with K=Cx+Dx²+Fx³, I=I₀+I₂x+I₄x², J=J₀+J₂x, L=L₀ to the required orders. Substituting y=sx+αx²+βx³ gives

```math
s=\frac{C}{I_0},\qquad
\alpha=\frac{D-I_2s-J_0s^2}{I_0},\qquad
\beta=\frac{F-I_2\alpha-I_4s-2J_0s\alpha-J_2s^2-L_0s^3}{I_0}.
```

This is RTR (50)–(53) and LSR.061–064. [Dispersion.lean](../../formal/lean-4.19/invariant-governance/Dispersion.lean) checks the exact polynomial remainder and each coefficient equivalence for I₀≠0. Different α or β are permitted even with common s; their nonzero differences require independent evidence. Analytic pole existence, physical stability and controlled higher terms remain separate.

### UG.R04 — SM reverse constraint without assuming unique microscopic matter

For one specified left-handed family with multiplicities 6,3,3,2,1 and hypercharges q,u,d,l,e, mixed anomalies give d=−2q−u, l=−3q, e=6q. Cubic anomaly reduces to −18q(u−2q)(u+4q)=0. For q≠0 it has two exchanged labels. With independent Yukawa constraints and Higgs charge h=3q, u=−4q, d=2q, l=−3q, e=6q. Taking q=1/6 yields the observed relative family charges, not the normalization or family number. The global SU(2) anomaly, central kernel and all additional field content require their own arguments. The neutral gauge mass matrix has determinant zero, trace v²(g²+g'²)/4, null direction (g',g) and massive direction (g,−g'). These conditional algebraic consequences are checked; they do not compute c_R, v, g, g' or establish a weak-doublet map.

## 4. Forward results carried across unchanged

| Investigation | Retained result | Restriction for reverse-first work |
|---|---|---|
| FM/B canonical; VAR.001–032 | ordinary topological nilpotency; conditional variational factorization and kernel/source tests | Do not identify projected covariant loop nilpotency with topological boundary nilpotency. |
| LSR–RTR | connection Laplacian D_W†D_W; H_hop=L_W−D_w in the specified one-particle convention; fixed-N shift and block square | Not the equality with full interacting H or an emergent Lorentz cone. |
| BRIDGE-008–014 | nonflat transport, gap softness not sufficient, conditional decoupling, normalization criterion | physical source map and uniform scaling essential. |
| CAL.464–486 | atomic thermal seam penalty; competing short-cycle and hopping signs | not universal 600-cell selection or positive curvature coefficient. |
| GAUGE-003B/C/M | paired ground obstruction; trace distinction at tenth moment 9911582720/3 | cannot identify trace spectra with vacuum-visible poles or physical color. |
| COSMO-022–028 | fixed-regulator uniform gaps and source residues; rank-six metric kinematics; induced response; tensor/phase-space obstructions | not graviton existence, GR constraints, physical common speed or measured G. |
| SYNC-006, VAR-001 and GRSM.T01–T05 | comparative SM/GR constraints and conditional response interlock | preserve all 26 obligations; no new closure from reverse logic alone. |

Sources reconciled: recent research conversations and Dec 30 baseline; supplied Unity Without Degeneracy notes and four-level diagrams; saved TFT_LSR_RTR_001/002 source versions, compared with the repo's [LSR–RTR consolidation](../../manuscripts/gravity-cosmology/TFT_LSR_RTR_Consolidated.tex) and [universal metric correspondence](../../manuscripts/gravity-cosmology/TFT_Universal_Metric_Correspondence.tex). Earlier GR–SM and GCI registers remain authoritative. Personal chat transcripts are not published; this is a research synthesis, not an exhaustive transcript archive.

## 5. Execute in this order

1. **TFT-REV-001 — reference quadratic and Ward kernels.** On flat vacuum in shared coordinates obtain physical transverse Maxwell, TT metric, scalar and Dirac principal symbols; specify gauge quotient, independent field normalization, pole residues and allowed corrections. For given backgrounds verify with exact algebra and formalize kernels where supported. Reference equations are established physics, not selected from FM.
2. **TFT-REV-002 — full chiral and stress vertices.** Independently verify SM charge/representation/mixing constraints, GR soft vertex and total stress exchange, using the same source convention. Resolve normalization and gauge-fixing/ghost issues. Use precise benchmark observables and renormalization scheme.
3. **TFT-REV-003 — inverse response realizability.** Determine which reference low-energy coefficients and mixed vertices admit positive spectral representations (only physical channels); test required contact terms, Hessian symmetry, moment bounds and inverse response nonuniqueness. Treat distinct sectors' source measures as data, not a common assumed measure.
4. **TFT-MID-001 — one microscopic source dictionary and comparison.** On original gauge-projected finite models compute joint source derivatives (including FM.18 electronic/current and geometric insertions). Compare normalized C and I to independent V, Ward nullspace, source mixing and covariance. Track relative error and competing modes. No new action term admitted simply for improving fit.
5. **TFT-MID-002 — controlled refinement and quantitative tests.** Uniform-in-volume source estimates, continuum/locality and constraints, couplings and dimensionless predictions. If mismatch remains, classify which independently justified constraint fails or remains undecided. Do not add arbitrary terms to make the answer fit.

First executable acceptance gate: compute physical source-reduced principal coefficients for spin-one and spin-two on a common independent reference, then compare the original finite RTR source maps against all of them. A positive response that fails tensor form, Ward closure or relative metric matching is rejected even if its eigenvalue is small.

## 6. Verification and migration

- [Proof coverage register](proof-coverage.csv) maps scoped claims and gaps to exact Lean targets or open analytic/physical tasks. [Lean declaration inventory](lean-declarations.csv) enumerates the checked statement names and historical sources, not unique scientific theorems.
- [Duplicate audit](duplicate-audit.csv) groups identical Git blobs at the base. Six nonessential aliases are retired, with canonical bytes retained and original commit recoverable. Context-specific scripts/results, snapshots, archived ZIP members, and distinct historical revisions are retained; two identical bytes in different experimental contexts do not imply the same provenance. No git history rewritten.
- [Exact rational benchmark](../../computational/invariant-governance/results.json) independently checks variance identities, a strictly positive sequence tending to zero, close/nonmatching propagation ratios and anomaly arithmetic. It is a reference test, not a microscopic simulation.
- [Formal verification](../../formal/README.md) records the pinned toolchain and replay process. No assumption, `sorry`, custom axiom or empirical correspondence is treated as proved. Each source module has a separate explicit axiom report for each named new theorem.
