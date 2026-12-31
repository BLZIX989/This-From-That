# COSMO-019–028 — Discrete–continuum voxel checkpoint

**Research checkpoint:** December 30, 2026. Reconciled research snapshot: `2f61ce572a08e004fd93a4da81d368c712693534`. This checkpoint preserves the existing BRIDGE and GRSM obligations; it does not identify the continuous SU(2) voxel regulator with the original residual-V4/electronic action.

## Artifacts and reproducibility

- [Compiled manuscript](../../manuscripts/gravity-cosmology/TFT_COSMO_019_021_Discrete_Continuum.pdf)
- [Editable LaTeX source](../../sources/latex/gravity-cosmology/TFT_COSMO_019_021_Discrete_Continuum.tex) and [figure](../../sources/latex/gravity-cosmology/figures/bulk_and_scaling.pdf)
- [Complete reproducibility package](../../reproducibility/gravity-cosmology/TFT_COSMO_019_021_Reproducibility.zip): calculations, exact rational results, numerical diagnostics, CSV inventories and provenance, original supplied COSMO notes, and verification logs.
- [Claim crosswalk](claim_crosswalk.csv), [CV.01–52 claim/equation register](equation_register.csv), and [dependency/acceptance plan](target_program.csv).

Extract the ZIP into a disposable directory, verify its `SHA256SUMS`, install the pinned Python requirements and run `bash run_all.sh`. For the manuscript, run `latexmk -pdf TFT_COSMO_019_021_Discrete_Continuum.tex` in the extracted directory or in the gravity-cosmology LaTeX source directory. The figure is included at its expected relative path. The original artifact bytes are retained.

## Results and scope

| Investigation | Result | Evidence |
| --- | --- | --- |
| COSMO-019 | Three missing inverse spectral moments and complete canonical fourth-order cube coefficients | Exact rational calculation, no spin cutoff at this insertion order |
| COSMO-019 correction | Unsubtracted E_g second-order shift is −57/35, not −23/15 | Exact, with removed-energy spectral weight check |
| COSMO-020 | 158 embedded connected triples, 19 diagonal and 31 ordered off-diagonal classes; bulk fourth-order stencil | Exact rational cluster arithmetic; all 121 two-voxel matrix elements independently agree |
| COSMO-020 | Fourth-order bulk zero-momentum coefficient −12097402853/3972969000 and long-wavelength stiffness 2441857/8334900 | Exact coefficients, uniform form comparison only for the truncated bulk operator |
| COSMO-020 | Open boxes through 8³ voxels (1,728 plaquette states) | Floating-point eigenvalues of the fourth-order effective operator, not nonperturbative gap certificates |
| COSMO-021 | Coordinate length/area/volume metric tangent map rank 3; augmented squared-diagonal probe Jacobian determinant 8 | Exact kinematic calculation, not dynamical geometry |

## COSMO-022 — full-Hamiltonian stability and Lean verification

- [Analytic theorem and next obligation](../../manuscripts/gravity-cosmology/TFT_COSMO_022_Uniform_Stability.pdf), [LaTeX](../../sources/latex/gravity-cosmology/TFT_COSMO_022_Uniform_Stability.tex), [reproducibility ZIP](../../reproducibility/gravity-cosmology/TFT_COSMO_022_Uniform_Stability_Reproducibility.zip).
- [Exact algebra (22 declarations)](../../formal/lean-4.19/cosmo-019-022/VoxelExact.lean), [conditional stability (12 declarations)](../../formal/lean-4.19/cosmo-019-022/VoxelUniform.lean). Fresh Lean 4.19.0 checks, [exact log](../../formal/logs/cosmo-019-021.log), [stability log](../../formal/logs/cosmo-022.log).

For the full untruncated SU(2) rotor Hamiltonian, the cited Yarotsky stability theorem gives a quarter-grid spectral enclosure after site blocking. Gauss-invariant projector rank transport counts exactly Np first-band eigenvalues at sufficiently strong coupling and proves Δ_phys ≥ 93/32 uniformly in open-box volume. The coupling threshold is existential; there is no claimed explicit numerical threshold or uniform fourth-order truncation error. Lean verifies the algebra and conditional scalar statements, not the external theorem or the operator-theoretic proof steps.

The bounded plaquette probe also satisfies C(t) ≤ 4 exp(−93t/32) and χ ≤ 256/93 in dimensionless units. S3's existential fixed-regulator gap obligation is satisfied by an alternate nonperturbative estimate. COSMO-023 now proves a uniform nonzero local projected residue (below); momentum and physical scale dependence remain open. Scale setting, continuum Yang–Mills gap, gravitational tensor dynamics, and the original-action-to-voxel matching remain open. All original BRIDGE/GRSM identifiers remain intact.


## COSMO-024 — shear-sensitive metric sources (parallel with COSMO-023)

- [Analytic manuscript](../../manuscripts/gravity-cosmology/TFT_COSMO_024_Metric_Source.pdf), [LaTeX](../../sources/latex/gravity-cosmology/TFT_COSMO_024_Metric_Source.tex), [reproducibility ZIP](../../reproducibility/gravity-cosmology/TFT_COSMO_024_Metric_Source_Reproducibility.zip).
- [24 metric-source and backreaction Lean declarations](../../formal/lean-4.19/cosmo-024/MetricSource.lean) and [8 BRIDGE-014 many-body algebra declarations](../../formal/lean-4.19/bridge-014/ManyBodyCore.lean), freshly checked. [Metric log](../../formal/logs/cosmo-024.log), [many-body log](../../formal/logs/bridge-014-core.log).

An external metric coefficient M = g/sqrt(det g) is used in a centered-electric/clover magnetic extension preserving the rigid Hamiltonian at g=I. For a single interior vertex and gamma=0, six gauge-invariant elementary plaquette electric energy branches reconstruct all six components of g nonlinearly; the linearized paired source Gram is (9/32)I. The exact four-corner shear force cancels under uniform shear and factors as -(3/8)(1-exp(-iak_i))(1-exp(-iak_j)). This is a local source completeness result, not an interacting vacuum susceptibility, a derivation of the geometric stiffness, or a graviton.

COSMO-023 closes the uniform local source residue obligation; full momentum scaling remains open. COSMO-024A targets nonzero-coupling stress response and infrared scaling; COSMO-024B targets dynamical geometry (derived stiffness and kinetic term, shared metric compatibility and constraints). BRIDGE-014's certified scaling program remains open, with its first algebraic many-body core now verified. S8a is a candidate-regulator source branch preceding S8, not a substitute for the original-action bridge S7.


## COSMO-023 — uniform local excitation survival

[Analytic manuscript](../../manuscripts/gravity-cosmology/TFT_COSMO_023_Spectral_Residue.pdf), [LaTeX](../../sources/latex/gravity-cosmology/TFT_COSMO_023_Spectral_Residue.tex), [reproducibility ZIP](../../reproducibility/gravity-cosmology/TFT_COSMO_023_Spectral_Residue_Reproducibility.zip), [Lean source](../../formal/lean-4.19/cosmo-023/VoxelResidue.lean), [13 fresh axiom reports](../../formal/logs/cosmo-023.log), [exact rational certificate](../../computational/cosmo-023/residue_results.json).

Local vacuum reset and the Casimir identity m1 = 4 - <W_p²> give a uniform lower first-band residue Z_p >= 5363/16384 on the COSMO-022 window intersected with |gamma| <= 3/54525952. The connected Euclidean correlator obeys Z_* exp(-99t/32) <= C_p(t) <= 4 exp(-93t/32); susceptibility lies between 5363/25344 and 256/93. The reset is a full-space variational trial with the complement retained, valid because the COSMO-022 full ground is physical. All 13 Lean declarations were checked with Lean 4.19.0 and pinned Mathlib; the analytic rotor and trace-distance arguments remain outside that formal scope.

S4 is still partial: local diagonal residue is not a lower many-source Gram eigenvalue. The next criterion is a covariance floor and a uniform first-moment margin below the complementary floor for all normalized smeared sources. BRIDGE-014 continues independent spin-two sector bounds and the formal many-body foundation; COSMO-024 has established the candidate metric-source tomography; COSMO-024A/B still require interacting response and dynamical geometry. No gravity or continuum mass identification follows.


## COSMO-025 — gauge-induced metric inertia and restoring response

[Analytic manuscript](../../manuscripts/gravity-cosmology/TFT_COSMO_025_Induced_Metric_Dynamics.pdf), [LaTeX](../../sources/latex/gravity-cosmology/TFT_COSMO_025_Induced_Metric_Dynamics.tex), [reproducibility ZIP](../../reproducibility/gravity-cosmology/TFT_COSMO_025_Induced_Metric_Dynamics_Reproducibility.zip), [24 Lean statements](../../formal/lean-4.19/cosmo-025/InducedMetric.lean), [verification log](../../formal/logs/cosmo-025.log), [exact computation](../../computational/cosmo-025/).

The connected vacuum source kernel at finite periodic volume yields a positive inverse-cubic spectral inertia. Four exact electric-energy channels (3, 9/2, 13/2, 6) give leading spatial/momentum coefficients without projecting away the complement. The homogeneous diagonal trace-free unit-norm inertia is gamma²/6; off-diagonal h_ij=h_ji=1 gives (97853/91113984)gamma²; normalized ratio 97853/30371328. The homogeneous conformal source has zero inertia at all coupling when the vacuum is simple. Static contact, nonzero restoring coefficient and anisotropy do not yield a gapless tensor. Leading coefficients only: no uniform perturbation remainder or continuum limit.

S8a is partially advanced: source completeness and leading interacting stress kernel established in the candidate; uniform control and physical identification remain open. S8 is partial: the gauge-induced response is derived, not the independently dynamical metric, constraints, kinetic phase space or original-action map. The next obligation is the constrained geometric variational theory and continuum Ward/TT tests. Do not identify the fixed-weight Polyakov benchmark with this gauge-source model.

## COSMO-026 — physical degree count, compatibility and curvature

[Manuscript](../../manuscripts/gravity-cosmology/TFT_COSMO_026_Constrained_Geometry.pdf), [LaTeX](../../sources/latex/gravity-cosmology/TFT_COSMO_026_Constrained_Geometry.tex), [ZIP](../../reproducibility/gravity-cosmology/TFT_COSMO_026_Constrained_Geometry_Reproducibility.zip), [Lean](../../formal/lean-4.19/cosmo-026/ConstrainedGeometry.lean), [26 axiom reports](../../formal/logs/cosmo-026.log), [exact checks](../../computational/cosmo-026/).

The COSMO-022 gap excludes gapless connected composites of that fixed Hamiltonian in its open-box regime. The distinct periodic leading COSMO-025 source kernel has generic rank-five inertia, second-class null constraints and failed spatial Ward identity. Constant-cell cubical face gluing obstructs axial TT. An independent shared-edge Freudenthal regulator realizes both axial intrinsic tensor deformations, and its exact spatial Regge Hessian is −1/2 times their squared layer differences. This benchmark does not add a gravity term to FM.18. S8 remains partial; COSMO-027 targets the shared-edge source pullback, common microscopic action, physical symplectic and gauge constraint structure. S7 and S9 remain open.

## COSMO-027 / PCV-001–002

[Report](../../manuscripts/gravity-cosmology/TFT_COSMO_027_Phase_Space_and_Continuum.pdf), [editable LaTeX](../../sources/latex/gravity-cosmology/TFT_COSMO_027_Phase_Space_and_Continuum.tex), [ZIP](../../reproducibility/gravity-cosmology/TFT_COSMO_027_Phase_Space_and_Continuum_Reproducibility.zip), [Lean 4.19 Std proof module](../../formal/lean-4.19/cosmo-027/PhaseSpace.lean), [axiom log](../../formal/logs/cosmo-027.log), [exact/numerical phase-space checks](../../computational/cosmo-027/), [two continuum controls](../../computational/physical-continuum/).

Fixed FM.18 data do not support independent edge-length momentum; a state-manifold symplectic pullback is a separate obligation. The axial shared-edge map with body-diagonal residual gives det=(1+z)^3 and an exact nonzero spatial Ward response for the six-source pullback. The statically isospectral single-edge spin-frame family permits positive driven inertia, numerically checked in the archived four-flag comparison. This is not the full FM.18 or autonomous geometry. COSMO-028 targets the actual shared-edge operator/state dictionary and constraint dynamics. PCV-001/002 establish conventional string convergence and finite periodic spin-two spectra with an explicit extrapolation obstruction; no physical measurements or continuum gauge identification.

## COSMO-028 / FD-001B

[Manuscript](../../manuscripts/gravity-cosmology/TFT_COSMO_028_Collective_Phase_Space.pdf), [ZIP](../../reproducibility/gravity-cosmology/TFT_COSMO_028_Collective_Phase_Space_Reproducibility.zip), [Lean](../../formal/lean-4.19/cosmo-028/CollectivePhase.lean), [calculation](../../computational/cosmo-028/). FD exact canonical chart; physical Q and commutator P form conditional nondegenerate quantum variational plane. Spectral closure requires a single positive line. Projected hopping and imbalance fail closure despite nonzero brackets. The actual relational length dictionary and full constrained geometry remain open (COSMO-029).
