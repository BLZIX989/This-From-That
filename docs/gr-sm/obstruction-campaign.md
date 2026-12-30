# Obstruction campaign: from equations to executable acceptance tests

The bridge register is a directed acyclic list of necessary obligations, not a percent-complete estimate. Statements are classified as **finite or conditional** when their inputs are supplied; **partial** means proven components but not the full obligation; **open** means the required microscopic/physical step is unestablished. Negative results are recorded as constraints. No theorem is made true by choosing a new term or fitting the desired output.

## Priority order

| Workfront | Earliest decisive test | Why first | Stop condition / next action |
| --- | --- | --- | --- |
| O01 — Original action (B01) | Freeze the original FM.18, URS P0203, state, projector, dimensional conventions and local source maps in one versioned specification. Derive or reject equality of the corresponding transfer matrices / correlators. | Otherwise the two reconstruction paths may be using different microscopic systems. | If no compatible map exists, retain both models and explicitly state the gap; do not add silent terms. |
| O02 — Electronic sources (B02/B15/B22) | Construct q/l doublet operators and the common Abelian phase derivative on the physical Fock sector; derive H_delta, H_theta and each contact. Exact diagonals or projected small-cell thermal traces, then controlled small hopping. | Bridge 003 and Bridge 004 currently use different probe sectors. | A source must be gauge-covariant with the original action and agree at zero source. Recompute if P changes with source. If the map fails, keep only auxiliary alignment. |
| O03 — Geometry and cutoff (B03/B04) | Build a sequence of admissible complexes with a defined metric scale, volume, incidence and boundary conditions; run joint finite-size scaling and derive uniform bounds. | Finite graph size, atomic finite gap and heat-plateau observations do not create a continuum. | Require a uniform error estimate over each declared scaling window; no proof by extrapolating one regular polytope. |
| O04 — Common cone and tensor (B06–08) | Independent physical principal symbols and stress-source vertices; use T01 and cubic Ward test. | Scalar/spin response alone cannot imply GR. | Reject shared-metric claim on mismatched normalized matrices/cones, wrong signature, or extra modes; isolate gauge vs physical zero modes. |
| O05 — Connected gauge/chirality (B11–14) | Determine collective charge algebra and independent generators; derive left Weyl multiplets without doubling; compare representation and anomalies. | V4/Z4 do not supply the SM Lie algebra or chirality directly. | A vectorlike spectrum, incorrect commutators or anomalous measure obstructs the target. Identify missing modes or representation assumptions explicitly. |
| O06 — Joint infrared dynamics (B09–10/B16–21) | Match EH and gauge kinetic residues, the same gravitational coupling to every matter species, scalar vacuum and light spectrum, flavor and stress Ward identity. | A separate fit to each field is not unification. | Reject if curvature signs differ, c_R depends on an unfixed matching term, stress exchange fails, or light unwanted fields remain. |
| O07 — Renormalized continuum and observations (B05/B19–26) | Controlled state/correlation reconstruction, quantum gauge consistency, thresholds, operator corrections and held-out experimental comparisons. | Required for full physical rather than mathematical identification. | No calibration parameters may be called predictions; no finite spectral gap promoted to continuum Yang–Mills gap. |

The table is not a requirement to solve one entire field before another. O02 is a finite, testable next step while O03/O04 and O05 can proceed once a common source specification exists.

## 1. TFT-BRIDGE-005 proposed finite electronic source calculation

Start with the actual half-filled FM.18 projected Hamiltonian, with centered Hubbard U>0, electric kappa>0, the specified transporter and hopping. Let V_q[H_q], V_l[H_l] be unknown insertions to derive, not prescribed interactions. At zero sources require H_phys(0,0)=P H_FM.18 P on ran P; if the external scalar background changes the baseline, state the exact reference instead of conflating it with zero source.

1. Write the original microscopic field content and its gauge representation at each cell/edge/flag. Construct the source parametrization at fixed scalar norms covariantly. Show each source perturbation preserves the physical sector or account for all source derivatives of the projector. If delta is a coordinate singular at alignment, the fundamental components must be differentiated first and a justified one-sided/analytic invariant limit taken. Do not differentiate a singular parameterization as if independently smooth.
2. Obtain the phase source from the actual Abelian electronic link insertion (Bridge 003), with number-current sign and hbar normalization and all diamagnetic/contact operators. Do not replace it by the relative noncentral SU(2) spurion of SA.10.
3. Use T05 to build the exact source derivative, including C2(H_delta,H_theta theta), 2 C2(H_delta theta,H_theta) and H_delta theta theta. For the finite projected Gibbs ensemble, calculate by spectral representation/Duhamel or exact matrix exponentiation on a two-cell/triangle benchmark; compare centered finite differences over multiple step sizes. The derivative expansion is valid at fixed positive b and fixed finite size. For a ground-state limit use separate spectral-gap control and ordering of limits.
4. Compare the auxiliary Z and electronic trace through a controlled reduction with the same mapped insertions. Match the value **and** the derivatives, including contacts. For finite-size small hopping use the FM.35 bound plus additional derivative/resolvent hypotheses; a norm bound on one H does not automatically bound every source derivative. Vary both scalar angle and external link phase near alignment.
5. To infer an action-density coefficient identify physical volume V_phys, physical source normalization, time scale/temperature and scheme. For an actual thermal Gibbs trace, a static free-energy density is F_micro/(b V_phys). With delta_phys=G_phys det Q_phys and a smooth mapped microscopic source, use the chain rule to convert derivative; include source-dependent eliminated sectors and any other invariant contributions. A dimensionless per-site SA.28 value is **not** c_R in the physical effective action.
6. Only then compare the matching value to the archived convention c_R=c(mu)+(3/(32 pi²)) log(mu²/m_Z²) for the isolated gauge contribution. This does not determine the matching datum from a loop logarithm alone, and omitted sectors/scheme dependence remain obligations.

**Falsifiers.** No admissible local doublet insertions; pure-gauge phase giving zero response under an invariant probe; contact mismatch; no fixed-norm differentiability; nonvanishing baseline perturbation; incompatible signs or units; failure of a small-hopping derivative bound. A negative test closes a candidate mapping, not the valid auxiliary scalar positivity theorem.

## 2. Geometric obstruction and quantitative matching

The CAL records already obstruct an unrestricted regular-600-cell selection mechanism: a positive seam excess within a girth-five class does not force girth five, and the specified kinetic curvature-matching directional coefficient has the opposite sign to the desired positive scalar-curvature-only penalty. Keep the original action unchanged. Compute microscopic geometric variations with fixed matter and gauge constraints and recover the **joint** quantum effective Hessian, not a raw classical Hessian.

**Acceptance tests on the physical quotient, in a declared chart:**
- Incidence/refinement maps and physical volumes; holonomy or metric dictionary; compare 5-cell, 16-cell, 600-cell and seam test families; prove structural limits rather than infer dimension from one graph.
- For q-dependent kinetic tensors evaluate M^{mu nu}=Z^{-1}K^{mu nu}-tr(Z^{-1}K^{mu nu})I/n, with error relative to ||Z^{-1}K||; require M→0 and a uniform lower bound for the positive reference block. Check common light cone and projective free fall; determine independent scale.
- Use tensor probes with spectral measures (B.12–13) to isolate physically *non-gauge* massless modes. Establish pole residues and dispersion at momenta in an expanding continuum window; no pole count imported from GR. The target pole has two tensor polarizations in four dimensions, but inversion of the polarization counting formula requires an independently identified spin-two representation.
- Test constraints K r=0, K A + A^T K=-B and nonlinear bracket closure (B08). A null direction due to a redundancy or spectator is not a graviton. Check the corresponding matter Ward identities and identical stress coupling across species.
- Fit neither R nor G to a single deformation. Show the leading generally covariant curvature response and independently bound R², Weyl², torsion/nonmetricity, nonminimal couplings, Lorentz-breaking terms and nonlocal effects. Compare Newton, tensor residue and stress vertex using the same G; identify vacuum contribution and background Lambda separately.

## 3. Gauge, matter and nonperturbative consistency

On low-energy physical windows construct candidate charges Q^a_h and intertwining maps. Commutator residuals ||[Q^a_h,Q^b_h]-i f^{abc}Q^c_h|| must tend to zero in an explicitly defined physical norm, with independent nonvanishing normalized generators and representation multiplicities. A mere abstract isomorphism of a matrix subalgebra does not establish local gauge dynamics or physical vector bosons. Identify line operators and global bundles, since the local SM content alone determines only the central kernel, not the global gauge group. Perform independent triangle anomaly/index and nonperturbative measure tests; T02/T03 are checks of the assumed spectrum, not derivation of that spectrum.

Derive physical chiral projectors from the microscopic Dirac or hopping operator and prove no light mirror spectrum. A discretization with modified chiral symmetry may evade naive lattice doubling hypotheses, but one must derive the mechanism and its measure in this model. Recover positive gauge two-point kinetic residues and the linked three/four-point vertices; compute beta coefficients from measured microscopic representation indices rather than assuming the SM values. For QCD establish the actual renormalized correlation lengths and gauge-invariant hadron spectrum; finite charge separation, inverse moments and positivity do not imply the needed uniform continuum mass-gap criterion.

For Higgs and flavor, establish the effective scalar kinetic matrix and covariant potential at the stable physical vacuum; determine the spectrum and interactions of any second doublet before claiming minimal SM. Compute Y_u,Y_d,Y_e from matrix elements/vertices and field normalizations; test singular values, weak mixing, CP and family multiplicity with held-out predictions. Treat neutrino mixing/masses separately from the minimal renormalizable SM.

## 4. Full closure and falsification criteria

| Quantity | Must originate from | Independent validation |
| --- | --- | --- |
| c and common causal metric | independent physical kinetic/principal symbols and spin/constraint structure | propagation cones, free fall, tensor and matter modes |
| G, Lambda | physical curvature and stress vertices plus renormalized vacuum term | Newtonian and gravitational-wave tests, background cosmology |
| g3, g2, gY | normalized physical gauge residues and vertices | fixed-scheme running and threshold observables |
| v, lambda, Higgs potential and c_R | scalar-source effective action, joint normalized current response | Higgs and electroweak masses/decays, independent alignment observables |
| Yukawa, CKM, strong CP | microscopic chiral vertices and global gauge sector | fermion masses, mixing, CP invariants, flavor observables |
| Corrections and continuum state | controlled map of measures/functional derivatives, cutoff and volume estimates | Ward identities, physical spectral positivity, causality, nonperturbative tests |
| Neutrino extension | explicit extra field or higher operator with scale and symmetry | oscillation data and held-out lepton-sector tests |

Parameter estimates calibrated to data must be labeled calibrated; only independent model outputs with uncertainty and tested regimes are predictions. Structural nonselection B.40–41 survives unless the observable dictionary and model class exclude invisible spectators through justified additional data. Use an identifiable parameter quotient and rank/singular-value tests rather than equating ability to reproduce a curve with uniqueness.

## 5. Update protocol

When a new proof is established, record its exact hypotheses, statement, proof and scope; add original source IDs and the relevant GRSM.B nodes. Commit source, regenerated certificates, verification logs and provenance. For Lean, archive the toolchain and actual kernel results; do not call an unchecked theorem verified. For numerical tests report error and distinguish diagnostics from interval/exact results. Mark a bridge solved only once its acceptance test—not merely an ingredient—has been demonstrated. Keep counterexamples, and keep the next unresolved obligation visible.


## Bridge 005 checkpoint (subsequent result)

The [electronic source proof](bridge-005-electronic-source.md) now supplies one explicit gauge-invariant homogeneous source family and its exact finite, mixed and high-temperature loop results, GRSM.T06–T12. It rejects exact auxiliary matching for this candidate and establishes source nonselection at zero hopping. Do not promote B15 or B04: the actual weak q/l channel dictionary and controlled continuum matching are still missing. The next proposed Bridge 006 tests independently defined electronic channels, their pair-source vertices, contact insertions, actual transport and intensive bounds.

## Bridge 006 disposition

The independent disjoint orbit probes now have an exact distance exclusion, a closed canonical leading coefficient under the previously checked full twist rank, and a finite-volume sign certificate. Adjacent probes favor opposite spin directions in the mixed infinitesimal-source response at sufficiently high temperature; the shared probe favors alignment. This closes a finite calculation, not GRSM.B15 physical selection. The pair-source compression is spin-block diagonal under the singlet and positive-Gram hypotheses. In the next phase, derive a low-energy physical channel dictionary and compute its contact and transport response along the same refinement sequence, including nontrivial spin transport. Demand uniform estimates and independently normalized scalar, metric and gauge response before determining any physical coupling.

## Bridge 007 disposition

The prior singlet and exchange theorem now implies a strictly sign-staggered, full-rank-on-quotient susceptibility and an isolated preferred spatial ray under the specified local norm. The weak-hopping limit carries it into the entire finite projected identity-spin Hamiltonian. An independently varied normalization can choose any nonzero quotient ray, so a physical source kinetic metric is still required. The original full spin transporter yields covariant exchange; a certified regular lifted decagon has nontrivial SO(3) holonomy and no flat-frame reduction exists, so identity-spin response is not a theorem about that nonflat model. Next compute the response on finite nonflat patches including the exact witnessed cycle, derive its constrained eigenmode and physical metric, and test whether these persist in a common refinement. No new physical constant or continuum limit is claimed.

### Bridge 008 refinement

The regular full lift has an exact global parallel-axis obstruction (GRSM.T31–T32), even though the isolated ten-edge ring exhibits a dominant numerical axial staggered response (GRSM.T30). This rules out extending the loop ray by covariantly parallel transport. B02/B03/B04/B15/B22/B24 remain open; derive the full quantum susceptibility eigenspace and physical source metric, then control refinement. Distinguish the finite vector connection Laplacian from a quantum mass gap or a gravitational constraint operator.
