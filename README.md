# This From That

**Unity without degeneracy — a finite mathematical research program for the emergence of physical law.**

> The unifying principle of everything is unified in its rules, precisely so that the universe can remain diverse in its outcomes.

**Author:** Keith Blaze · **Proof checkpoint:** December 31, 2026 · **Status:** Active research · **Current frontier:** TFT-UG-001 / TFT-REV-003–004 — reverse-first invariant governance from established GR + SM, meeting original LSR–RTR spectral responses; SEL-001 / BRIDGE-014 and GAUGE-003C remain forward dependencies. See the [current frontier](docs/current-frontier.md).

*This From That* (TFT) asks how geometry, gauge constraints, matter interactions and effective physical dynamics can arise from an explicitly specified microscopic mathematical system. The aim is to derive the relationships, establish their domain of validity, and identify what still requires physical or empirical input.

```math
\boxed{\text{Unification}\neq\text{Uniformity}}
```

## Start here

| Resource | What it contains |
| --- | --- |
| [REV.01–40 running proof manuscript](manuscripts/reverse-reconstruction/TFT_REV_001_004_Working_Proofs.pdf) | Cumulative formatted reference derivations, source and SHA-256 evidence ledger |
| [REV-003 — electroweak breaking and flavor](docs/reverse-reconstruction/electroweak-flavor.md) | Classical/tree mass, vacuum, Higgs vertices and flavor nonselection |
| [REV-004 — nonlinear GR and ADM constraints](docs/reverse-reconstruction/nonlinear-gravity.md) | Metric variation, GHY, ADM Hamiltonian and classical vacuum bracket |
| [REV-002 — full chiral and stress vertices](docs/reverse-reconstruction/chiral-stress-vertices.md) | Conditional hypercharge reconstruction, central kernel, chiral and stress insertions, 45 exact checks and 18 verified Lean declarations |
| [Established physics reconstruction](docs/reverse-reconstruction/README.md) | REV-001–002 reference derivations, physical input/proof registers, dependency roadmap, spectral and higher-response matching gates |
| [New reverse-first baseline: TFT-UG-001](docs/invariant-governance/README.md) | Four levels of invariant governance, reverse GR + SM benchmarks, explicit spectral meeting point, Lean and migration registers |
| [Universal Metric Correspondence](manuscripts/gravity-cosmology/TFT_Universal_Metric_Correspondence.pdf) | Relative common-cone matching theorem and obstruction; conditional |
| [LSR–RTR consolidated](manuscripts/gravity-cosmology/TFT_LSR_RTR_Consolidated.pdf) | Exact finite identities and conditional spectral bridge |
| [Common virtual-exchange mechanism](manuscripts/gravity-cosmology/TFT_Graviton_Consolidated.pdf) | Gravity response reconstruction with explicit limitations |
| [Canonical equations and research specification](docs/canonical-equations.md) | Complete original equation reference, FM.01–FM.36, B.1–B.43, dependencies and open problems |
| [BRIDGE-009–013 continuation](manuscripts/bridges/TFT_BRIDGE_009_013_Continuation.pdf) | Reconciled twisted spin-two numerical benchmarks and conditional source-decoupling theorem |
| [Proof manuscript index](docs/research-index.md) | Curated analytical proofs, formal statements, exact certificates, and their original archives |
| [GR + SM constructive bridge map](docs/gr-sm/README.md) | 26 proof obligations, complete register routing, conditional field equations and exact identities |
| [Proof lineage and open obligations](docs/proof-lineage.md) | Evidence hierarchy, corrections, conditional results, and the next research target |
| [Integrated proof collection](manuscripts/formal-foundations/TFT_Integrated_Proof_Collection.pdf) | Corrected C00–C22 proof campaign with stated hypotheses |
| [Kernel-verified spectral foundation](manuscripts/formal-foundations/TFT_Kernel_Verified_Foundation.pdf) | Spectral-edge reconstruction, response distinction and Euclidean inverse moments |
| [Invariant generators and spectral response](manuscripts/spectral-universality/This_From_That_Invariant_Generators_and_Spectral_Response.pdf) | Research manuscript |
| [Bridge 004 — scalar alignment](manuscripts/bridges/TFT_BRIDGE_004_Scalar_Alignment.pdf) | Exact auxiliary scalar slope and finite mixed SU(2) response; physical matching open |
| [Bridge 003 — gauge-dressed current](manuscripts/bridges/TFT_BRIDGE_003_Gauge_Dressed_Current.pdf) | External-link phase response and controlled finite-model limit |
| [C36 finite microscopic model](manuscripts/finite-microscopic/This_From_That_C36.pdf) | Explicit finite gauge benchmark, Gauss constraints and interacting plaquette |
| [Lean 4 formalization](formal/README.md) | Browsable source versions, archived kernel-check logs and instructions |
| [COSMO-019–028 — discrete–continuum voxel program](docs/cosmo/README.md) | Fourth-order SU(2) bulk operator, fixed-regulator gap/residue, metric response, gravitational obstructions and collective phase-space tests |
| [GAUGE-001–003C — microscopic gauge selection](docs/gauge-003c/README.md) | Collective carrier, fourth-order transfer, spin-inclusive ground obstruction and normalized excitation response |
| [GAUGE-003C-M — spectral distinction](docs/gauge-003c-moments/README.md) | Exact tenth-order trace-moment separation and vacuum probe sum rules |
| [VAR-001 — variational nilpotency](docs/variational/TFT_VAR_001.md) | Conditional factorization theorem, microscopic compatibility and counterexamples |
| [SYNC-006 — comparative physics](docs/comparative-physics/README.md) | Independent comparative benchmarks and mapping to GR–SM proof obligations |
| [Variable-metric Polyakov benchmark](https://github.com/BLZIX989/This-From-That/pull/13) | Exact rational variations, auxiliary metric and Weyl identities, convergence diagnostics and Lean checks |
| [Computational reproducibility](computational/README.md) | Exact certificates, numerical diagnostics, recorded JSON outputs and commands |

## Research strategy — reverse first, meet in the middle

Start with independently validated GR and SM reference constraints, derive their physical Ward, anomaly and principal-symbol requirements, and compare those to the original projected microscopic connected response. This is **unification by invariant governance**, not an assumption of a uniquely selected action. Keep the original forward chain and the 26 GRSM obligations; see [TFT-UG-001](docs/invariant-governance/README.md).

## Mathematical architecture

The finite specification (B.1) separates topology, states, symmetry, observables, Hamiltonian and preparation:

```math
\mathfrak M=(\mathcal C,\mathcal H_{\mathrm{kin}},\mathcal U,\mathcal A,H,\rho_0).
```

The program follows the chain:

**Microscopic configurations → admissible transformations → relational interactions → constrained operators → connected spectral responses → effective physical dynamics.**

For a chain complex (B.3), boundaries compose to zero:

```math
\partial_{j-1}\partial_j=0,\qquad Z_j=\ker\partial_j,\qquad B_j=\mathrm{im}\,\partial_{j+1}.
```

```math
B_j\subseteq Z_j,\qquad H_j(\mathcal C)=Z_j/B_j.
```

The [full equation registry](docs/canonical-equations.md) specifies each model and its hypotheses. The C36 model is a separate finite benchmark; its untwisted gauge construction is not interchangeable with the projectivity-twisted residual gauge model.

## Research status

**Selection rule:** retain a document if it supplies a recorded result, a derivation with explicit hypotheses, a reproducible certificate, a counterexample or obstruction, or a concrete proof dependency. Incomplete steps are marked conditional or open rather than presented as completed physical identifications.

| Layer | Result or objective | Evidence and limits |
| --- | --- | --- |
| Mathematical foundation | Cellular and algebraic identities; moment reconstruction and response distinction | [Formal statements and archived checks](formal/README.md); exact hypotheses matter |
| Finite canonical model | Twisted gauge constraints, neutral fluxes and charge-cost certificates | [Finite model archive](reproducibility/finite-microscopic/TFT_Finite_Canonical_Reproducibility.zip); model-specific finite results |
| Microscopic exchange | Constructive exchange, singlet selection in a specified benchmark | [Exchange archive](reproducibility/finite-microscopic/TFT_FM34_Exchange_Reproducibility.zip); analytical proof and computational certificates; Lean draft |
| C36 dynamics | Neutral-state counting and finite plaquette spectral certificates | [C36 archive](reproducibility/finite-microscopic/TFT_C36_Complete_Reproducibility.zip); full-size gap argument is analytical, not fully kernel-formalized |
| Calibration and renormalization | Conditional selection inequalities and finite matching | [Calibration](manuscripts/calibration-geometry/TFT_Calibration.pdf), [renormalized selection](manuscripts/calibration-geometry/TFT_Renormalized_Selection.pdf); not predictions of measured constants |
| Variational compatibility | Nilpotency, gauge symmetry and positive response interlock for a specified quadratic action | [VAR-001](docs/variational/TFT_VAR_001.md); no unconditional equivalence or physical action reconstruction |
| Collective gauge selection | Neutral multiplicity algebra and microscopic fourth-order propagation; strict ground-sector nonselection | [GAUGE-003B](docs/gauge-003b-maximal/README.md), [GAUGE-003C](docs/gauge-003c/README.md); excited-sector selection open |
| Geometry and gravitational response | Fixed-regulator spectral control, six-component metric source and induced inertia | [COSMO-022–028](docs/cosmo/README.md); autonomous metric dynamics, first-class constraints and physical tensor propagation open |
| Worldsheet benchmark | Exact variable-metric Polyakov action and local algebra | [Merged implementation](https://github.com/BLZIX989/This-From-That/pull/13); microscopic worldsheet selection and general continuum convergence open |
| Microscopic-to-physical bridge | Controlled effective descriptions and independent physical identification | [Canonical reference](docs/canonical-equations.md#physical-validation-and-open-problems); open |

A **mathematical theorem** concerns precise hypotheses. A **microscopic derivation** concerns a specified model. A **physical identification** requires independent evidence relating the model to observed quantities. One does not automatically imply the next.

## Latest merged results — December 31, 2026

The [GR–SM bridge map](docs/gr-sm/README.md) routes 5,540 source records through 26 explicit proof obligations. Routing is not proof of equation equivalence or physical emergence. The [comparative-physics integration](docs/comparative-physics/README.md) strengthens acceptance tests without changing canonical equations or promoting existing proof statuses.

### VAR-001 — stationary action, topology and spectral positivity

For fixed real linear maps B, D and a positive-definite response M, the source-free quadratic action and Hessian satisfy

```math
S_0[A]=\tfrac12(DA)^TM(DA),\qquad K=D^TMD\succeq0,\qquad M\succ0,
```

```math
DB=0\quad\Longleftrightarrow\quad S_0[A+B\lambda]=S_0[A]\ \forall A,\lambda
\quad\Longleftrightarrow\quad KB=0.
```

With a compatible source J, stationarity produces KA=J and B^T J=0. Solvability additionally requires orthogonality to all of ker K, including cohomological zero directions; stationarity alone does not imply boundary nilpotency. For a fixed geometric D, a positive-semidefinite symmetric response can factor through D with strictly positive M precisely when its kernel agrees with ker D. The original nonflat projectivity law also obstructs naive transported-loop nilpotency; ordinary cellular boundary nilpotency is not invalidated.

[Derivation and 32 scoped equations](docs/variational/TFT_VAR_001.md) · [exact computational certificate](computational/var-001/README.md). This is a finite variational benchmark and microscopic compatibility test, not a new fundamental equation or a completed effective-action derivation.

### GAUGE-001–003C — collective symmetry, transport and spectral selection

| Checkpoint | Established result | Remaining limitation |
| --- | --- | --- |
| [GAUGE-001](docs/gauge-001/README.md) | Original 3,600-node, 7,200-edge flag-orbit lift has nonflat spin holonomy; restricted connected, number-preserving, on-site one-particle symmetry commuting with the finite gauge action and acting trivially on link registers is only the common number U(1). Four-spin matched characters on two orbits furnish a neutral 27-dimensional spin-inclusive sector and an M3(C) multiplicity algebra. | Not electromagnetic U(1) or physical color; neutrality alone also permits larger multiplicities. |
| [GAUGE-002](docs/gauge-002/README.md) / [holonomy continuation](docs/gauge-002-holonomy/README.md) | Exact fourth-order neutral pair transfer is scalar on the three labels in adapted edge frames. The 9,000-position pair cover has four components; one permits full parallel su(3), three have smaller centralizers. The fixed-location pair algebra is not conserved at fourth order. | Transfer matrix elements are not the complete effective Hamiltonian or a dynamical gauge connection. |
| [GAUGE-003A](docs/gauge-003a/README.md) / [connected-support analysis](docs/gauge-003/README.md) | Exact 27,000-dimensional reduced kinetic spectrum: 83 distinct eigenvalues, ninefold minimum, zero triplet-selection gap; coherent microscopic embedding is isometric but not invariant under H2. Disconnected fourth-order supports cancel in the normalized expansion; 4,800 connected support sets remain. | The reduced spin-suppressed kinetic operator is not the full physical microscopic spectrum. |
| [GAUGE-003B (PR #27)](docs/gauge-003b-pair-bound/README.md) | Rigorous positive isolated-pair ground-energy cost, including entangled spin states; vanishing normalized pair ground weight at sufficiently small hopping in the fixed finite model. | Not a full many-body spectral gap or uniform refinement bound. |
| [GAUGE-003B (PR #28)](docs/gauge-003b-maximal/README.md) | Every ground state of the specified physical second-order exchange model lies in the all-spin-two sector. Original pair generators vanish on the true ground projector. Two excitation classes: 5,400 transposition and 3,600 three-cycle pair positions. | A collective color carrier must be sought in excited sectors or a distinct controlled regime, not identified with the second-order vacuum. |
| [GAUGE-003C](docs/gauge-003c/README.md) | Normalized gauge-neutral insertion measures, positive threshold, exact first and second moment sum rules and equal class centroids for the invariant vacuum ensemble. | Actual vacuum correlations, visible spectral edges, isolated projectors and individual pole residues remain unknown. |
| [GAUGE-003C-M](docs/gauge-003c-moments/README.md) | Normalized spin-sector trace moments agree through order nine and differ exactly at order ten; hence the two classes have distinct full trace spectra. | Not a proof of unequal lowest energies, actual ground-state response separation or physical color selection. |

The exact transfer coefficient at U=kappa=1 is Gamma_0=65/12 in model units; the fourth-order matrix element is minus a^4 Gamma_0 times the identity in the selected adapted frames. The reduced kinetic operator has minimum -4a^4 Gamma_0 and spectral gap above its nine-dimensional ground space

```math
\Delta_{\rm kin}=\frac{7-3\sqrt5}{2}a^4\Gamma_0,\qquad
\Delta_{\rm selection}^{\rm kin}=0.
```

Spin-inclusive exchange gives the independent paired-sector lower bound

```math
E_2(\mathrm{pair})-E_2(\mathrm{all\ spin\ two})\ge
\frac{J_{\rm ex}}{20724481}>0.
```

For the symmetry-invariant finite ground ensemble, the dimensionless normalized creation-response moments obey

```math
6\le m_{1,T}=m_{1,C}\le18,\qquad m_{2,p}\le324.
```

In contrast, for the normalized **sector trace** moments (not the vacuum insertion moments), using K=H2/J_ex+28800 I,

```math
\tau_T(K_T^n)-\tau_C(K_C^n)=0\quad(0\le n\le9),\qquad
\tau_T(K_T^{10})-\tau_C(K_C^{10})=\frac{9911582720}{3}.
```

The per-representative high-temperature spin-only free energy favors the transposition class sufficiently near zero dimensionless inverse temperature. This does not order the zero-temperature spectral edges. All coefficients above are finite model quantities, not measured particle masses or couplings. No new Lean proof or full 3,600-spin diagonalization is claimed for this campaign.

**Next gauge acceptance gate (GRSM.B11 remains OPEN):** certify relative excitation-sector spectral edges with errors smaller than any proposed separation; compute actual connected vacuum correlations and source residues; isolate a projector independently of the desired color multiplicity; derive the complete spin-resolved normalized fourth-order interaction (including folded terms); test leakage, algebra closure, dispersion and Ward identities. No new selection term is assumed.

### Variable-metric Polyakov benchmark

The [merged worldsheet implementation](https://github.com/BLZIX989/This-From-That/pull/13) supplies exact rational action evaluation for prescribed face metrics, covariant and contravariant metric variations, stress-tensor identities, Weyl invariance, auxiliary metric stationarity and the on-shell area identity. Seven new test groups passed, 18 refinement records reproduced byte-for-byte, and the tested error decreased by a factor of four per refinement doubling. [Eleven Lean axiom-dependency reports](formal/logs/polyakov-worldsheet.log) concern local algebra, not formal functional differentiation or general continuum convergence. Microscopic worldsheet selection, tension determination and physical string identification remain open.

### Grand Unified Theory Convergence Index (GUT-GCI-001)

| Milestone | Research assessment |
| --- | --- |
| GCI-0 — Structural compatibility | Established within specified finite models |
| GCI-1 — Variational integration | Conditional |
| GCI-2 — Microscopic emergence | Partial |
| GCI-3 — Structural selection | Partial; exact selection and nonselection theorems in specified sectors |
| GCI-4 — Quantitative unification | Open |
| GCI-5 — Predictive unification | Open |

This is a scope-limited assessment, not a new milestone award. No complete derivation of GR, the Standard Model group/matter content, measured interactions or physical continuum dynamics is claimed.

## Historical checkpoints — spectral reconstruction and continuum admissibility

Earlier checkpoints extend the finite-model program through BRIDGE-013 and the distinct COSMO-019–028 voxel investigation. See the [reconciled derivation](docs/gr-sm/bridge-009-013-spectral-decoupling.md), [LaTeX source](sources/latex/bridges/TFT_BRIDGE_009_013_Continuation.tex), [reproducibility archive](reproducibility/bridges/TFT_BRIDGE_009_013_Reproducibility.zip) and [Lean candidate](formal/lean-4.19/bridge-009-013/SpectralDecoupling.lean). The numerical correction supersedes the affected BRIDGE-008–011 estimates without replacing their historical sources.

| Investigation | Current result | Evidence status |
| --- | --- | --- |
| Scalar alignment (BRIDGE-004) | Exact auxiliary scalar slope and finite mixed SU(2) response | Finite result; electronic source map and electromagnetic identification open |
| Geometry selection (CAL.465–CAL.486) | Atomic matter–electric trace produces a low-temperature seam penalty within the girth-five comparison | Model-specific; shorter triangular cycles remain favored by this contribution |
| Transport and curvature | Hopping distinguishes regular geometries; a specified free-hopping curvature-matching direction has negative coefficient | Model-specific analytical and computational results; no universal positive curvature penalty established |
| Soft-mode criteria (BRIDGE-009–010) | Geometric softness can constrain quantum excitation energies through vacuum variance and torque/chirality correlations | Conditional inequalities, not unconditional gap closure |
| Isolated-loop response (BRIDGE-011) | Source-resolved infrared excitation in a twisted spin-2 exchange benchmark | Numerical; ten-site discrepancy reproduced and resolved by float64 matrix construction |
| Finite-size scaling (BRIDGE-012) | Exact geometric spectral closure; independent numerical evidence for a positive spin-2 quantum gap | Geometric theorem; quantum thermodynamic gap not proved |
| Spectral decoupling (BRIDGE-013) | Collinear-source torque vanishes; uniform positive source gap forces unrenormalized response suppression | Conditional analytical proof, exact symbolic check; Lean candidate pending fresh verification |
| Certified scaling (next BRIDGE-014) | Sector enclosures, source thresholds and normalized spectral response on larger cycles | Open |
| Full flag lift | Intersecting holonomies on the 3,600-vertex model | Many-body spectrum and physical continuum limit open |

### COSMO-019–021 — connected voxel spectral dynamics

The [new checkpoint](docs/cosmo/README.md) completes the three missing symmetry-resolved inverse spectral moments of the open SU(2) cube, independently reproduces the provisional two-face coefficients, corrects the unsubtracted E_g second-order shift to −57/35, and computes the exact fourth-order connected bulk stencil. The 158 embedded connected triples are checked against all 121 fourth-order matrix elements of two adjacent cubes. The long-wavelength branch of the truncated bulk operator is

```math
\Delta^{[4]}(\gamma,\mathbf q)=3-\frac{71}{105}\gamma^2-\frac{12097402853}{3972969000}\gamma^4+
\left(\frac{4}{63}\gamma^2+\frac{2441857}{8334900}\gamma^4\right)|\mathbf q|^2+O_\gamma(|\mathbf q|^4).
```

Here q = ak. Open-box scaling through 512 voxels is a numerical diagnostic of this truncated operator only. The coordinate length/area/volume tangent map has rank three at an orthogonal background; adding squared diagonal length probes supplies a rank-six kinematic map, not a dynamical metric. The original FM.18/electronic source map and continuum physical identification remain open.

- [Manuscript](manuscripts/gravity-cosmology/TFT_COSMO_019_021_Discrete_Continuum.pdf)
- [Reproducibility ZIP](reproducibility/gravity-cosmology/TFT_COSMO_019_021_Reproducibility.zip)
- [Claim register](docs/cosmo/equation_register.csv) and [target program](docs/cosmo/target_program.csv)

### COSMO-022 — nonperturbative fixed-regulator stability

Using Yarotsky's finite-volume weak perturbation theorem, block outgoing link rotors and transport physical Gauss-invariant spectral ranks across two uniform forbidden cutoffs. For sufficiently small absolute gamma, at fixed regulator and all open boxes, the full untruncated physical gap obeys

```math
3(1-\delta)\leq\Delta_{\rm phys}(\gamma,n)\leq3(1+\delta),\qquad \inf_{n\geq1}\Delta_{\rm phys}\geq93/32,
```

where delta = 8 c2 |gamma| ≤ 1/32 and the coupling threshold is existential. There are exactly Np physical first-band eigenvalues. This is an analytic application of a published theorem, not a continuum Yang–Mills result. The exact coefficients and scalar stability implications have 34 newly checked Lean declarations.

- [Analytic manuscript](manuscripts/gravity-cosmology/TFT_COSMO_022_Uniform_Stability.pdf)
- [Lean sources](formal/lean-4.19/cosmo-019-022/) and [verification register](formal/README.md)
- [Complete package](reproducibility/gravity-cosmology/TFT_COSMO_022_Uniform_Stability_Reproducibility.zip)

**TFT-COSMO-023: uniform physical spectral residue.** [Manuscript](manuscripts/gravity-cosmology/TFT_COSMO_023_Spectral_Residue.pdf) · [Lean proofs](formal/lean-4.19/cosmo-023/VoxelResidue.lean) · [reproducibility](reproducibility/gravity-cosmology/TFT_COSMO_023_Spectral_Residue_Reproducibility.zip). The local first-band residue is uniformly bounded below by 5363/16384 within the COSMO-022 coupling window intersected with |gamma| <= 3/54525952. Thirteen fresh Lean declarations cover the finite-sum and scalar consequences. Momentum-resolved frame estimates, explicit inherited stability constants, RG/refinement and original-action source identification remain open. COSMO-024 has established local electric-limit metric-source reconstruction; BRIDGE-014 continues many-body sector certification.

### COSMO-024 / BRIDGE-014 — many-body foundations and local metric sources

A centered SU(2) electric/magnetic metric-source extension preserves the rigid Hamiltonian at the identity metric, using M = g / sqrt(det g). For a single interior vertex metric insertion at zero magnetic coupling, six elementary plaquette energy branches reconstruct g exactly; their paired energy-response Jacobian has Gram matrix (9/32)I and rank six. The oriented shear responses cancel at zero momentum, so this is not a gravitational mode or a proof of dynamical geometry. The external source extension is not derived from FM.18.

- [Analytic manuscript](manuscripts/gravity-cosmology/TFT_COSMO_024_Metric_Source.pdf) and [reproducibility archive](reproducibility/gravity-cosmology/TFT_COSMO_024_Metric_Source_Reproducibility.zip)
- [Metric-source Lean module](formal/lean-4.19/cosmo-024/MetricSource.lean) (24 fresh declarations)
- [BRIDGE-014 many-body core](formal/lean-4.19/bridge-014/ManyBodyCore.lean) (8 fresh declarations), preserving the original certified-scaling target.

The research tracks now proceed in parallel: COSMO-023 (many-source frame and momentum scaling); COSMO-024A (nonzero-coupling stress response), COSMO-024B (microscopic geometric stiffness/constraints); BRIDGE-014 (certified scaling and algebraic foundations). The original action bridge and continuum gravitational targets remain open.

### COSMO-025 — induced metric inertia and restoring response

From the existing centered SU(2) external-metric Hamiltonian, the physical vacuum susceptibility derives the quadratic metric kernel K_E(nu)=contact−2 sum Δ|Q|²/(Δ²+nu²), with inertia 2 sum |Q|²/Δ³. The leading exact finite-periodic-volume source channels lie at electric energies 3, 9/2, 13/2 and 6, and give a spatial Fourier-resolved kernel. For homogeneous trace-free diagonal unit-norm sources, I=gamma²/6 to leading order; for h_ij=h_ji=1, I=(97853/91113984)gamma². The norm-adjusted ratio is ~0.00322, and the uniform conformal mode has exactly zero induced inertia. The nonzero homogeneous restoring term and anisotropy obstruct a gravitational tensor identification. The identity term in the source-dependent Wilson potential is retained. No uniform remainder, metric phase space, autonomous geometric dynamics or gravitational pole is claimed.

- [Analytic manuscript](manuscripts/gravity-cosmology/TFT_COSMO_025_Induced_Metric_Dynamics.pdf) and [reproducibility package](reproducibility/gravity-cosmology/TFT_COSMO_025_Induced_Metric_Dynamics_Reproducibility.zip)
- [24 fresh Lean statements](formal/lean-4.19/cosmo-025/InducedMetric.lean) and [exact checks](computational/cosmo-025/)

**Historical next target:** derive the constrained metric phase space and admissible shared-cell variations from the microscopic model, and test whether a gauge-invariant gapless tensor response can be recovered after controlling the anisotropy and static term. COSMO-023's smeared residue, BRIDGE-014 scaling and original-action equivalence remain independent open obligations. The separate Polyakov benchmark is not equated with this regulator.

### COSMO-026 — constrained geometry and the gravitational obstruction

The COSMO-022 fixed-regulator uniform physical gap excludes zero-energy vacuum poles of all normalized connected physical composites in the same open-box strong-coupling sector. This is not a continuum no-go. At the leading COSMO-025 periodic-source order the generic inertia rank is five, the auxiliary trace constraint is second class and a pure spatial gauge shear has nonzero response. Neither TT polarization has a gapless static kernel. Constant-metric cubical face gluing also excludes both axial TT strains.

An independent shared-edge Freudenthal simplicial regulator instead admits intrinsic curvature: seven edge variables per vertex, a rank-three vertex displacement map at every nonzero momentum, and four kinematic quotient directions (not four physical modes). Its unit-spacing axial spatial Regge Hessian is exactly minus one half the sum of squared adjacent-layer differences of both tensor amplitudes. Both tensor profiles on a 4³ periodic lattice have nonzero deficits and Hessian −32; a flat vertex displacement gives zero. This is a benchmark, not an inserted FM.18 term or autonomous gravitational dynamics.

- [Manuscript](manuscripts/gravity-cosmology/TFT_COSMO_026_Constrained_Geometry.pdf) and [reproducibility archive](reproducibility/gravity-cosmology/TFT_COSMO_026_Constrained_Geometry_Reproducibility.zip)
- [26 fresh Lean 4.19 Std statements](formal/lean-4.19/cosmo-026/ConstrainedGeometry.lean), [axiom log](formal/logs/cosmo-026.log), [exact certificate](computational/cosmo-026/)

**Historical next target: COSMO-027.** Derive shared-edge source pullback and physical constraint generators from the common microscopic action; first-class closure or its controlled continuum restoration, and universal matter coupling remain open. S7, S8, S9 are not complete.

### COSMO-027 / PCV-001–002 — phase space and physical continuum validation

[New research supplement](manuscripts/gravity-cosmology/TFT_COSMO_027_Phase_Space_and_Continuum.pdf) · [Reproducibility archive](reproducibility/gravity-cosmology/TFT_COSMO_027_Phase_Space_and_Continuum_Reproducibility.zip) · [17 new Lean statements](formal/lean-4.19/cosmo-027/PhaseSpace.lean).

- [Preserved 19-page GR–SM manuscript](manuscripts/gravity-cosmology/TFT_SM_GR_Derivations.pdf) and [reconciliation](docs/gr-sm/reconstruction-manuscript-reconciliation.md): current 26-obligation register distinguishes mathematical identities from microscopic physical emergence.
- [Physical continuum controls](computational/physical-continuum/): conventional string reaches 49.999921563 Hz at 512 intervals, observed second-order convergence 1.999998; illustrative SI inputs, no measured data. Untwisted spin-two N=4,6,8,10 gaps 1, 0.697294541, 0.545569280, 0.453224774 J; exact N=4 and numerical triplet/sector check. Larger controlled thermodynamic scaling remains open.
- [Geometric phase-space checks](computational/cosmo-027/): original fixed-chart FM.18 has no independent edge momentum. Exact axial shared-edge metric pullback has chart determinant (1+z)^3 and leaves the spatial Ward obstruction. Pure spin-frame rotation is statically isospectral but can have positive induced inertia; new projected four-flag 3270-dimensional electronic response checks this at a=0.3. Source inertia is not an independent symplectic metric phase space.

**Historical next target:** COSMO-028 actual microscopic shared-edge relational/source map and geometric state manifold, physical symplectic reduction and constraint closure; independent string observations and long-chain spin scaling in parallel. No gravitational or SM continuum derivation is claimed.


### COSMO-028 / FD-001B — microscopic collective phase space

[New manuscript](manuscripts/gravity-cosmology/TFT_COSMO_028_Collective_Phase_Space.pdf), [reproducibility ZIP](reproducibility/gravity-cosmology/TFT_COSMO_028_Collective_Phase_Space_Reproducibility.zip), [10 fresh Lean checks](formal/lean-4.19/cosmo-028/CollectivePhase.lean), [numerical and exact calculations](computational/cosmo-028/). The supplied [FD-001 manuscript](manuscripts/bridges/TFT_FD_001.pdf) and [source archive](reproducibility/bridges/TFT_FD_001_Source.zip) are byte-preserved; its symbolic certificate was rerun.

The FD two-state model has an exact canonical Bloch chart with Hamiltonian Delta/2 times (1-sqrt(1-q²/g²)cos(2gp)); it reproduces the static Legendre potential and dynamical kernel. For a physical finite observable Q, P=i[H,Q] gives physical expectation bracket 2m1. The induced tangent Hamiltonian has M=1/(2m1), C=m3/(2m1²), frequency squared m3/m1. A genuine single transition requires K²v=omega²v. The four-flag electronic hopping and imbalance have nonzero physical brackets but relative closure defects .737 and .470, respectively; neither is an exact single-mode excitation. These are not identified with geometrical lengths. Historical next target COSMO-029 derives actual joint relational-coordinate observables and their symplectic/energy moment matrices plus constraint nulls. No GR identification.

### BRIDGE-012 — geometric softness is not quantum gap closure

The controlled even-cycle family preserves spin two, antiferromagnetic exchange and half-turn holonomy. In exchange units its reference Hamiltonian is

```math
\frac{H_N}{J_{\mathrm{ex}}}=\sum_{j=1}^{N-1}\mathbf S_j\cdot\mathbf S_{j+1}+\mathbf S_N\cdot R_\pi\mathbf S_1-4NI,
\qquad R_\pi=\operatorname{diag}(-1,-1,1).
```

The transverse connection-Laplacian floor is exact (FS.08–09):

```math
\lambda_N^\perp=4\sin^2\!\left(\frac{\pi}{2N}\right)=\frac{\pi^2}{N^2}+O(N^{-4}).
```

Independent numerical work on the twisted spin-2 chain reports a thermodynamic gap estimate of $\Delta_\infty/J\approx0.0890\pm0.0007$ ([Nakano and Sakai, 2018](https://arxiv.org/abs/1809.01393)); a separate DMRG study reports $0.0891623(9)$ ([Ueda and Kusakabe, 2011](https://doi.org/10.1103/PhysRevB.84.054446)). These are reported numerical benchmarks, not a TFT proof of a positive thermodynamic gap.

The archived value $0.07568453334115684$ was reproduced by the float16 square-root rounding in the magnetic ladder matrix elements. Explicit float64 construction gives $0.07578414963018787$, agreeing with the reported $0.0757841496301$ within approximately $8.8\times10^{-14}$ exchange units. All four sampled even cycles (4, 6, 8, 10) agree with the published M=0 data within $10^{-13}J$. These are numerical Ritz estimates, not global ground-energy or continuum-gap certificates. The [precision check](computational/bridge-009-013/precision_check.json), [benchmark CSV](computational/bridge-009-013/benchmarks.csv) and [correction ledger](docs/gr-sm/bridge-009-013-numerical-corrections.csv) make the supersession explicit.

### BRIDGE-013 — conditional spectral decoupling

Let $g_N$ be the connected vacuum variance of a normalized geometric source, and let $\Delta_N$ bound its positive excitation energies from below. For bondwise collinear transported sources the new double-commutator derivation eliminates the torque coefficient identically without assuming zero vacuum chirality. With first spectral moment $M_{1,N}$,

```math
\Delta_N g_N\le M_{1,N}\le J_{\mathrm{ex}}s^2\lambda_N^\perp.
```

For a Hermitian source with connected positive spectral measure $\mu_N$ of total weight $g_N$ and no connected zero-energy weight, the Euclidean susceptibility satisfies

```math
\chi_N(i\xi)=2\int_{\Delta_N}^{\infty}\frac{E}{E^2+\hbar^2\xi^2}\,d\mu_N(E)
\le\frac{2g_N}{\Delta_N}
\le\frac{2J_{\mathrm{ex}}s^2\lambda_N^\perp}{\Delta_N^2}.
```

At fixed exchange coupling and spin, a uniformly positive gap therefore implies $g_N=O(N^{-2})$ and $\sup_\xi\chi_N(i\xi)=O(N^{-2})$. This is conditional source decoupling, not a proof that the uniform source-threshold hypothesis holds for the chain. Persistent positive unrenormalized source variance instead implies source-threshold collapse. Under the uniform-gap hypothesis a source rescaling by $Z_N$ needs $Z_N^2\lambda_N^\perp$ bounded away from zero for persistent static response, a necessary but not sufficient normalization criterion. Pole dominance alone does not establish a surviving nonzero residue.

### Continuum scaling

Thermodynamic growth ($N\to\infty$), lattice refinement ($h\to0$) and the vacuum limit ($\beta\to\infty$) are distinct. For a candidate relativistic dispersion with dimensionless gap $d_h$ and velocity $v_h$, finite physical mass and velocity require

```math
J(h)d_h\to mc_*^2,\qquad J(h)hv_h\to\hbar c_*.
```

If $v_h$ tends to a finite nonzero value, a fixed positive dimensionless gap is incompatible with a finite mass under the required $J(h)\sim h^{-1}$ scaling. Source normalization, correlation length and energy scaling must be controlled jointly. No physical field identification follows from the isolated-cycle limit alone.

## Reproduce the research

```bash
git clone https://github.com/BLZIX989/This-From-That.git
cd This-From-That
python3 scripts/check_repository.py
```

The integrity check verifies source hashes, archive provenance and the correspondence between preserved Lean sources and their archived reports. It does not run the Lean kernel.

For a fresh Lean check, install [Elan](https://github.com/leanprover/elan) and use the pinned Lean 4.19.0 / Mathlib revision:

```bash
cd formal/lean-4.19
lake update
lake exe cache get
bash verify.sh
```

The [formal verification register](formal/README.md) records 32 distinct Lean source versions across 46 direct source occurrences: 21 historical versions, nine freshly checked COSMO/BRIDGE sources, one merged Polyakov module and one BRIDGE-009–013 pending-check candidate. The default target selects 26 source versions (25 archived-check and one pending-check); that target count is not a fresh pass count. Successful kernel and axiom reports are required before describing the candidate as verified. Two unverified drafts and the separate Lean 4.37.1 companion are excluded. Both versions of the core file are retained and checked independently. See [formal verification](formal/README.md) for scope and logs.

Python certificates are organized by their original experiment; see [computational instructions](computational/README.md). Exact and floating-point calculations are distinguished.

### Main-branch reproducibility checkpoint

[PR #31](https://github.com/BLZIX989/This-From-That/pull/31) reconciles overlapping GAUGE-003B/C merges: historical PR #27 is restored at the required canonical path and preserved under `gauge-003b-pair-bound`, while PR #28 is preserved under `gauge-003b-maximal`. The two GAUGE-003C branches remain separate. Central provenance, equation registers and both workflows were repaired; 42 scoped gauge provenance hashes and five affected certificate replays passed locally before merging. No canonical research equations were changed.

At the inspected main commit [`c8626af`](https://github.com/BLZIX989/This-From-That/commit/c8626af4efbb7a98a65e0f6ac369e48a44c5160e), the [dedicated exact-selection workflow](https://github.com/BLZIX989/This-From-That/actions/runs/52906272251) passed; the [full Reproducibility workflow](https://github.com/BLZIX989/This-From-That/actions/runs/52906272235) also passed. Both runs certify the same inspected main commit within their configured verification scope. This README-only update produces a new commit, whose own workflow results must be checked separately; neither a workflow pass nor a documentation update constitutes additional physical or Lean proof. See [Actions](https://github.com/BLZIX989/This-From-That/actions) for the live status.

## Repository layout

```text
manuscripts/               Research PDFs organized by theme
sources/latex/             Editable manuscript sources
reproducibility/           Original self-contained source and verification archives
docs/                      Canonical equations, paper index, archived registries
formal/                    Lean sources, provenance, archived verification logs
  lean-4.19/               Pinned formal-check project
  companion/               Separate, unverified archived companion
computational/             Scripts, archived results and experiment provenance
scripts/                   Repository integrity checks
.github/workflows/         Reproducibility automation
```

Research manuscripts, source packages and reproducibility archives are organized by topic. The [migration ledger](docs/archive-import-manifest.csv) records renamed paths and exact duplicate dispositions. Retained research bytes are unchanged; earlier paths remain available in Git history. Superseded notes, speculative syntheses, and unrelated media are excluded from this proof checkpoint.

## Open research questions

See the [GR + SM obstruction campaign](docs/gr-sm/obstruction-campaign.md) and [bridge register](docs/gr-sm/bridge-register.csv). The electronic scalar-source map and exact third mixed source identity remain open obligations from the Bridge 005 direction; the auxiliary SU(2) probe is not assumed to be electromagnetic. The canonical priority remains [SEL-001 / BRIDGE-014 / GRSM.B01](docs/current-frontier.md): certified normalized connected source response and derivation from the original electronic Hamiltonian. SEL-001 proves finite complete-spectrum distinction, not ground-energy or response distinction. The parallel GRSM.B11 gauge excitation frontier is described above; the following obligations remain open.

- Extend the corrected twisted-chain benchmark beyond ten sites, certify ground and excitation ordering across magnetization sectors, and determine the asymptotic source threshold.
- Compute source variance, transported chirality, excitation energies, spectral weights, pole residues and infrared fractions across increasing even cycles.
- Test the hypotheses of conditional source decoupling and determine whether a physically normalized source retains a nonzero response.
- Establish joint thermodynamic/refinement scaling and transfer to the full flag lift before claiming continuum field reconstruction.

- Certify the relative spin-inclusive excitation edges, actual vacuum response correlations and source residues; derive all connected fourth-order contributions before claiming gauge-group selection.
- Recover microscopic metric phase space, first-class gravitational constraints and universal matter coupling; establish a massless spin-two response in a justified continuum limit.
- Establish controlled transfer from finite spin benchmarks to the full electronic Hamiltonian.
- Recover and test the original spin transporter; determine geometry selection without adding an unjustified term to the microscopic action.
- Derive normalized response coefficients and identify physical gauge, matter and gravitational observables.
- Establish locality-sensitive scaling and continuum limits, with independent empirical tests.
- Extend formal verification from finite statements to their remaining operator and analytical dependencies.

The project does not establish the continuum Yang–Mills mass gap, a complete derivation of the Standard Model or general relativity, or a unique physical microscopic universe.

## Citation

Use the [citation metadata](CITATION.cff) and cite a specific commit or archive when reporting a reproducible result. See [contributing guidelines](CONTRIBUTING.md). No software or manuscript license is asserted here.

**This From That** — Establish what follows from the rules, preserve what remains distinct, and test the bridge between mathematics and physical reality.
