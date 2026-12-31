# TFT-VAR-001 — Variational nilpotency, spectral positivity and gauge reconstruction

**Checkpoint:** December 30, 2026. **Scope:** exact finite-dimensional real Abelian variational benchmark; separate exact finite-field comparison using the FM.09–10 gauge law; exact static energy result for FM.18/21. **Evidence:** analytic proofs and fresh integer/rational/F2 certificates, not Lean kernel verification. No original Hamiltonian term, gauge group, field normalization or continuum identification is added.

This note reconciles the supplied VAR.001–022 derivation with the canonical repository at inspected main commit 71179f5a7903c058bacfc4a17fca1b8edc567c29, which already incorporates [TFT-SYNC-006](../comparative-physics/TFT-SYNC-006.md). It does not supersede FM, B, CAL, UFT, GRSM or SEL identifiers or the [current frontier](../current-frontier.md). New extensions use VAR.023–032. The mathematical mechanisms are known in linear algebra, cohomology, lattice gauge theory and Noether theory; this is a constructive benchmark and a falsifiable crosswalk, not a novelty or empirical claim.

## 1. Definitions and the exact interlock (VAR.001–016)

Let $C_j$ be a finite real cellular chain complex with oriented incidence maps $\partial_j:C_j\to C_{j-1}$. For a simplex the alternating-face boundary satisfies $\partial_{j-1}\partial_j=0$ (VAR.001), since deleting positions $i<j$ in either order produces opposite signs. Dualize using chosen cellular bases:

$$d_j=\partial_{j+1}^{T},\qquad d_jd_{j-1}=0.\tag{VAR.002}$$

Fix field degree $k$. Set $B=d_{k-1}=\partial_k^T:C^{k-1}\to C^k$, $D=d_k=\partial_{k+1}^T:C^k\to C^{k+1}$. Consequently $DB=(\partial_k\partial_{k+1})^T=0$. The degree shift is essential: the supplied VAR.012 used $\partial_{k-1}\partial_k$ for a field of degree $k$; that expression is the same identity with the field degree relabeled to $k-1$. Both are correct at their respective degrees; do not equate incompatible matrix sizes.

For arbitrary real linear maps $B,D$ of these dimensions, initially without assuming nilpotency, let $M=M^T\succ0$, $A\in C^k$, and let $J$ be a source in the dual field coordinates. All transposes below use the fixed Euclidean coordinate pairings; $M$ supplies the independent response metric.

$$F=DA,\tag{VAR.003}$$

$$S_J[A]=\tfrac12(DA)^TM(DA)-J^TA.\tag{VAR.004}$$

Arbitrary field variation $\eta$ gives $\delta S_J=\eta^T(D^TMDA-J)$. Therefore

$$E(A)=D^TMDA-J=0.\tag{VAR.005}$$

When $DB=0$, left multiplication of the equation by $B^T$ yields (VAR.006–007)

$$ B^TJ=0,\qquad \partial_k J=0. $$

This is the appropriate discrete source conservation condition in these coordinates. It is necessary for stationarity. It is not sufficient in general (§4).

For the transformation $A\mapsto A+B\lambda$, nilpotency gives $F'=F$ (VAR.008). Under nilpotency the change in action is $-\lambda^TB^TJ$, hence full action invariance holds iff $B^TJ=0$ (VAR.009).

**Theorem (VAR.010–012, VAR.013–016).** For fixed $M\succ0$ and arbitrary linear $B,D$, define $S_0[A]=\tfrac12(DA)^TM(DA)$ and

$$K_{\rm var}=D^TMD.\tag{VAR.013}$$

Then

$$
DB=0\quad\Longleftrightarrow\quad
S_0[A+B\lambda]=S_0[A]\quad\forall A,\lambda
\quad\Longleftrightarrow\quad K_{\rm var}B=0.
$$

Proof: $DB=0$ implies $D(A+B\lambda)=DA$ and $K_{\rm var}B=0$. Conversely set $A=0$ in action invariance. It gives $(DB\lambda)^TM(DB\lambda)=0$ for all $\lambda$. Positive definiteness forces $DB=0$ (VAR.010–011). Similarly $K_{\rm var}B=0$ gives $(DB\lambda)^TM(DB\lambda)=0$. The factorization yields $v^TK_{\rm var}v=(Dv)^TM(Dv)\ge0$ and $\ker K_{\rm var}=\ker D$ (VAR.014–015), proving the last equivalence (VAR.016). Dualizing $DB=0$ recovers the correctly indexed boundary identity (VAR.012).

**Not an equivalence with stationary action alone.** The source-free action always has a stationary point $A=0$, even for $B=D=M=1$, where $DB\ne0$. Conversely the chain identity holds independently of the field $A$, so it does not make every $A$ stationary for a nonconstant action. Exact full gauge invariance, not an isolated stationary point, is the reciprocal premise. There is no unique dynamics: changing $M$ while holding $B,D$ fixed leaves the structural relations unchanged but changes response coefficients.

Strict positivity is important. For $B=D=1,M=0$, or $B=1,D=(1,1)^T,M=\operatorname{diag}(1,-1)$, the action is identically zero and $K_{\rm var}B=0$ but $DB\ne0$. The positive-semidefinite or indefinite case therefore does not permit the converse in general. Lorentzian dynamics must be handled separately; in particular the unreduced ADM kinetic form is not a positive congruence.

## 2. Exact example (VAR.017–018)

Use the cyclic edge orientation $(01,12,20)$:

$$\partial_1=\begin{pmatrix}-1&0&1\\1&-1&0\\0&1&-1\end{pmatrix},
\qquad \partial_2=\begin{pmatrix}1\\1\\1\end{pmatrix}.$$

With $M=1$, $D=(1,1,1)$ and $K_{\rm var}=\mathbf 1\mathbf 1^T$ (VAR.017). Eigenvectors $(1,-1,0)$, $(0,1,-1)$ and $(1,1,1)$ have eigenvalues $0,0,3$ respectively (VAR.018, multiplicities explicit). They span all of $\mathbb R^3$. The zero subspace is precisely $\operatorname{im}B$; the positive direction is curvature response. Setting $M=5$ instead changes the spectrum to $0,0,15$ without changing gauge symmetry.

For $J=(1,1,1)$, $A=(1/3,1/3,1/3)$ solves the stationary equation exactly. These are dimensionless benchmark values, not physical masses or measured couplings.

## 3. Noether identity and cohomology (VAR.019–022)

For a differentiable action invariant under $A\mapsto A+B\lambda$ for all fields and parameters, differentiation at zero parameter gives

$$B^TE(A)\equiv0.\tag{VAR.019}$$

This is off shell, unlike $E(A)=0$ (VAR.020). Conversely the off-shell identity integrates along each straight gauge orbit to finite invariance. In the quadratic example, $B^TE=B^TK_{\rm var}A-B^TJ$ vanishes for nilpotent $DB$ and conserved $J$. This is the finite-dimensional counterpart of a Noether-II identity, not a derivation of continuous spacetime gauge dynamics.

For a real cellular complex, $DB=0$ and $M\succ0$ give

$$\ker K_{\rm var}/\operatorname{im}B=\ker D/\operatorname{im}B=H^k(C;\mathbb R),\tag{VAR.021}$$

$$\dim\ker K_{\rm var}=\operatorname{rank}B+b_k.\tag{VAR.022}$$

The orthogonal decomposition
$C^k=\operatorname{im}B\oplus(\ker D\cap\ker B^T)\oplus\operatorname{im}D^T$
follows by splitting $\ker D$ along $\operatorname{im}B$ and taking its orthogonal complement. It gives a concrete representative of each cohomology class. On the gauge quotient the remaining zero directions are cohomological; they are not propagating particles by definition.

## 4. Extension: conservation versus solvability (VAR.023–024)

**Theorem.** For $M\succ0$, the equation $K_{\rm var} A=J$ has a solution iff

$$J\in\operatorname{im}D^T=(\ker D)^\perp=\operatorname{im}K_{\rm var}.\tag{VAR.023}$$

Proof: $\operatorname{im}K_{\rm var}=(\ker K_{\rm var})^\perp$ by symmetry, then use VAR.015. The set of solutions, when nonempty, is $K_{\rm var}^+J+\ker D$, where $+$ denotes the Moore–Penrose inverse. In particular, if $DB=0$, a conserved source $B^TJ=0$ is solvable iff it also annihilates the harmonic subspace $\mathcal H^k=\ker D\cap\ker B^T$:

$$B^TJ=0\quad\text{and}\quad J\perp\mathcal H^k.\tag{VAR.024}$$

These two conditions are jointly necessary and sufficient by the orthogonal decomposition in §3. The stationary value is the global minimum, since the Hessian is positive semidefinite; gauge-inequivalent minima are parametrized by $H^k$.

Counterexample to conservation alone: remove the face from the oriented triangle, retaining all three edges. Then $D$ maps into the zero space, $K_{\rm var}=0$, and the same $J=(1,1,1)$ obeys $B^TJ=0$ but is nonzero. No stationary point exists. Here $b_1$ increases from zero to one. On a filled triangle the current is solvable as shown above.

## 5. Extension: fixed-differential factorization theorem (VAR.025–027)

Let $K_*$ be a candidate microscopic static response on the same real field space, symmetric positive semidefinite, and let $D$ be independently prescribed from the cellular/transport geometry. There exists $M=M^T\succeq0$ on the target space so that $K_*=D^TMD$ **iff**

$$\ker D\subseteq\ker K_*.\tag{VAR.025}$$

There exists a positive-definite $M\succ0$ **iff**

$$\ker D=\ker K_*.\tag{VAR.026}$$

Proof of necessity: $Dv=0$ implies $K_*v=0$ for any factorization. Strict positivity gives the reverse inclusion as in VAR.015. For sufficiency define a symmetric form on $\operatorname{im}D$ by
$m(Du,Dv)=u^TK_*v$. This is well-defined because changing either preimage by a vector in $\ker D$ does not change the form. The form is positive semidefinite and is definite if the kernels coincide. Extend it orthogonally onto the target complement, choosing the identity there and zero cross terms. Its representing matrix is the required $M$. This proof includes the zero-rank case; the restriction to a zero-dimensional image is vacuously definite.

With $P_{\ker D}$ the Euclidean orthogonal projector onto the independently known kernel,

$$\mathcal R_D=K_*P_{\ker D}=0\quad\Longleftrightarrow\quad\text{VAR.025 holds}.\tag{VAR.027}$$

To test strict positivity as well, verify that $K_*$ is strictly positive on $(\ker D)^\perp$ (when nonzero). An arbitrary abstract PSD square root always factors $K_*$, but choosing $D=K_*^{1/2}$ after seeing the response is circular for a geometric reconstruction. Neither gauge symmetry nor $K_*B=0$ suffices: take $B=e_1$, $D=(0,1,0)$ and $K_*=\operatorname{diag}(0,1,1)$. Then $DB=K_*B=0$ but $De_3=0\ne K_*e_3$, ruling out a factorization through this fixed $D$.

A factorization established on a single finite regulator still gives no local metric, uniform refinement bound, Lorentzian kinetic structure or physical normalization. Independently control those properties of $M$ and $D$ across scales. For the canonical FM.18 theory there is not yet an identified common field-space dictionary between $K_*$ and this $D$.

## 6. Reconciliation with the original microscopic gauge law (VAR.028–030)

FM.02 uses ordinary cellular nilpotency. FM.09–10 instead act on link coordinates of $V_4\cong\mathbb F_2^2$ by $h_{xy}\mapsto h_{xy}+g_y+A_{xy}g_x$, where $A_{xy}$ is conjugation by the archived projectivity in $S_4$. This is a finite-field map, not the real $B$ used in §1.

For an oriented simple cycle of length $m$ based at $x_0$, write $A_i$ for transport from $x_i$ to $x_{i+1}$ ($x_m=x_0$), and $H=A_{m-1}\cdots A_0$. Define the based transported link sum
$Lh=\sum_{i=0}^{m-1}A_{m-1}\cdots A_{i+1}h_i$, with empty product identity. Substitute $(\delta g)_i=g_{i+1}+A_i g_i$. Interior pairs cancel in characteristic two, leaving

$$ L\delta g=(I+H)g_0.\tag{VAR.028} $$

Thus the *naive transported loop differential* is nilpotent on all gauge shifts iff the induced $V_4$ holonomy is identity. This does not invalidate FM.02 or FM.19: nonflat transport and exact discrete group covariance can coexist. In particular, a loop sum with nontrivial induced holonomy is not a gauge-invariant linear curvature under arbitrary finite shifts. Actual nonlinear holonomy observables or an appropriate complex with its own proof are different constructions.

On this isolated cycle $\delta g=0$ iff $g$ is parallel along edges with $g_0\in\ker(I+H)$. Set $f=\dim_{\mathbb F_2}\ker(I+H)$. Rank-nullity then gives

$$\operatorname{rank}_{\mathbb F_2}\delta=2m-f,
\qquad \dim\ker\delta^T=f,
\qquad |\ker\delta^T|=2^f.\tag{VAR.029}$$

For nonzero neutral characters, the two adjacent edge characters at each vertex are related by invertible dual transport. A zero character propagates all the way around the cycle; hence every nonzero neutral character has support $m$. Its FM.14 electric energy is $m\kappa$ on this isolated pure-electric benchmark. This is consistent with the local loop-counting mechanism of FM.25 without proving the full graph's spectrum or its matter-interacting gap.

S4 acts on the three nonidentity V4 elements through S3, with kernel V4. For a five-link isolated cycle, exact enumeration of all 24 projectivities (after frame relabeling, identity transports on four edges and the total projectivity on the fifth) yields:

| Induced action on V4 | Number in S4 | $f$ | Rank of $\delta$ | Neutral characters | Nonzero neutral characters |
|---|---:|---:|---:|---:|---:|
| Identity | 4 | 2 | 8 | 4 | 3 |
| Transposition | 12 | 1 | 9 | 2 | 1 |
| 3-cycle | 8 | 0 | 10 | 1 | 0 |

The proof uses only the exact FM.09–10 algebra. The code checks all 24,576 gauge assignments and all 24,576 electric-character assignments over these 24 pentagon tests. This is a finite test of the transport law, not a computation on the full 600-cell or the full flag-lift.

**Finite/continuous obstruction (VAR.030).** A homomorphism from a finite additive group to a real vector space under addition is zero: if $ng=0$ then $n\phi(g)=0$ implies $\phi(g)=0$. Therefore the nontrivial FM.10 finite translations cannot be identified, by a group homomorphism, with nontrivial real additive translations $A\mapsto A+B\lambda$. This does not exclude nonlinear embeddings, representations on real/complex spaces, continuous enlargements, or a genuinely derived effective continuum gauge symmetry. It excludes the direct identification of the two translation laws.

## 7. Reconciliation with microscopic spectral stability (VAR.031–032)

In FM.18–22 the physical Hilbert space is $\operatorname{im}\Pi$, with $H_{\rm phys}$ self-adjoint, $E_0=\min\operatorname{spec}H_{\rm phys}$, and $K_{\rm micro}=H_{\rm phys}-E_0I\succeq0$. The real-time Schrödinger variational action in FM.22 is first order in time. It is not the static real quadratic cochain action of §1.

Nevertheless there is an exact static bridge, without adding a term to FM.18. Let $\Omega$ be any normalized physical ground vector and let $v\in\mathcal H_{\rm phys}$ satisfy $\langle\Omega,v\rangle=0$. For real $t$ define the normalized variational chart
$\psi(t)=(\Omega+tv)/(1+t^2\|v\|^2)^{1/2}$. Expanding the Rayleigh quotient and using $H_{\rm phys}\Omega=E_0\Omega$ gives

$$\langle\psi(t),H_{\rm phys}\psi(t)\rangle-E_0
=\frac{t^2\langle v,K_{\rm micro}v\rangle}{1+t^2\|v\|^2}.\tag{VAR.031}$$

In particular its first derivative vanishes at zero and its second derivative is

$$\left.\frac{d^2}{dt^2}\langle\psi(t),H_{\rm phys}\psi(t)\rangle\right|_{t=0}
=2\langle v,K_{\rm micro}v\rangle\ge0.\tag{VAR.032}$$

Polarization identifies the real bilinear form of the static energy Hessian with $2\operatorname{Re}\langle v,K_{\rm micro}w\rangle$ on this tangent chart. Its null directions orthogonal to $\Omega$ are other ground vectors, if present. The phase direction has been excluded by the chosen chart. This is a static variational result from the original positive Hamiltonian, **not** a derivation of the cochain Hessian or a gauge-mode count. Gauge transformations already act trivially on $\operatorname{im}\Pi$ in FM.11. Their exact kinematical action and possible effective gauge fields must not be equated with ground-space degeneracy.

For the illustrative diagonal Hamiltonian $(2,5,7)$, ground vector $(1,0,0)$ and $v=(0,1,2)$, the static directional Hessian is exactly 46 in the model energy units; at $t=1/3$ the energy excess is $23/14$. No many-body spectrum is claimed. The general proof applies to the finite physical Hamiltonian without relying on that illustrative matrix.

## 8. Computation and evidence

Run from repository root:

```bash
python3 computational/var-001/certificate.py --check computational/var-001/results.json
```

The script uses only Python 3.10+ standard library integer, rational and binary-field arithmetic and was freshly executed; deterministic JSON matched. See the [certificate README](../../computational/var-001/README.md) and [results](../../computational/var-001/results.json).

| Ordinary real cochain test | Degree | Gauge directions/rank B | Hessian nullity | Cohomology dimension |
|---|---:|---:|---:|---:|
| Filled triangle | 1 | 2 | 2 | 0 |
| Unfilled triangle | 1 | 2 | 3 | 1 |
| Tetrahedron boundary | 1 | 3 | 3 | 0 |
| Tetrahedron boundary | 2 | 3 | 4 | 1 |
| Filled tetrahedron | 1 | 3 | 3 | 0 |
| Filled tetrahedron | 2 | 3 | 3 | 0 |
| Periodic 3x3 triangulated torus | 1 | 8 | 10 | 2 |
| Periodic 3x3 triangulated torus | 2 | 17 | 18 | 1 |

The nonuniform strictly positive diagonal weights in the certificate check rank/ker consequences without choosing identity metrics alone. The cyclic triangle spectrum is separately checked through three independent exact eigenvectors. Negative examples test failure of the positivity and fixed-differential premises.

## 9. Canonical dependency crosswalk and next acceptance tests

| Existing register | Relevant VAR results | What is now constrained | What remains open |
|---|---|---|---|
| FM.02 / B.2–3 | 001–003, 021–022 | Ordinary topology; cohomology as null quotient under the chosen action | Physical field identification |
| FM.03, FM.09–13, FM.19, FM.25 | 028–030 | Exact twisted loop defect and finite/real translation distinction; isolated cycle neutrality | Full projectivity-dependent gauge dynamics and continuum source map |
| FM.18, FM.20–22 | 031–032 | Exact static energy stationarity and positive tangent Hessian | Variational action/transfer matrix equality, autonomous geometry, microscopic cochain field map |
| FM.23–24 / SPG | 013–016, 025–027, 032 | Static positivity and a kernel matching test; distinguish excitation Hamiltonian and response Hessian | Uniform spectral/source control, physical residue and dispersion |
| GRSM.B01 (PARTIAL), B02 (PARTIAL), B04 (OPEN) | 025–032 | A proposed fixed-D falsification criterion and concrete static bridge | Original shared action, physical source dictionary, uniform effective limit |
| GRSM.B08 (OPEN), B11 (OPEN), B16 (PARTIAL), B20 (OPEN), B21 | 008–019, 023–030 | Abelian benchmark and explicit obstacle to naive twisted nilpotency | Nonlinear generators, Ward/BRST, gravitational and quantum constraint closure, gauge kinetic residues |
| COSMO-024–028 | 021–027, 031–032 | Separate null quotient, static Hessian, and prescribed geometric tangent | Symplectic phase space, physical tensor propagation and universal matter coupling |
| SEL-001 / BRIDGE-014 | 025–032 | Provides acceptance test only, not a new source-response certificate | Central current frontier unchanged |

The next microscopic acceptance test is to construct physically admissible Hermitian source insertions and a **fixed** cellular/transport differential on their *shared* field domain, evaluate the original connected effective Hessian including contact terms and physical projection, and check VAR.027 (exactly or with justified bounds). Test positivity on the quotient independently. Neither a recovered square root nor a graph cycle count is a physical identification. If the factorization fails, retain the obstruction rather than insert a curvature term. Preserve the distinct twisted gauge law. No status of any existing GRSM bridge is promoted, and no new GCI milestone is established. Under the GUT-GCI-001 standard the contribution is a conditional structural and variational benchmark, an exact static microscopic-Hamiltonian identity, and concrete obstruction tests; it removes no independent physical calibration inputs. V1–V2 apply to the analytic statements under their hypotheses; V4 applies to the executed certificate cases. V3 (Lean), V5 (physical identification), V6 (empirical validation), and V7 (independent prediction) are not awarded.

## References

- [Canonical equations](../canonical-equations.md), especially FM.02–03, FM.09–13, FM.18–25; [GR–SM bridge register](../gr-sm/bridge-register.csv).
- M. Desbrun, A. N. Hirani, M. Leok, J. E. Marsden, *Discrete Exterior Calculus* (2005), [arXiv:math/0508341](https://arxiv.org/abs/math/0508341).
- A. Stern, Y. Tong, M. Desbrun, J. E. Marsden, *Geometric computational electrodynamics with variational integrators and discrete differential forms*, [author manuscript](https://geometry.caltech.edu/pubs/STDM14.pdf).
- S. G. Avery, B. U. W. Schwab, *Noether's second theorem and Ward identities for gauge symmetries*, JHEP 02 (2016) 031, [doi:10.1007/JHEP02(2016)031](https://doi.org/10.1007/JHEP02(2016)031).

See [equation register](equation-register.csv) for local identifiers and evidence scope. No full many-body numerical test, new Lean kernel check or empirical prediction is asserted by this checkpoint. The local full-repository clone could not be obtained because the HTTPS certificate chain was not trusted; the canonical base was inspected using the authenticated GitHub connection instead. Full archive checks must be read from CI rather than presumed.
