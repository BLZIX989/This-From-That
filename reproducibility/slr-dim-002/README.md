# TFT-SLR-DIM-002 — Dimensional extension, not dimensional selection

Companion to the independently merged DIM-001 (PR #58) and SLR-615 (PR #57). This is a deliberately inexpensive parallel investigation, not a claim that the 1D ring itself produces extra dimensions. The original ring and the scalar-floor/pair-separation problems remain unchanged.

## A. Exact graph geometry and diffusion scaling

For even N>=4 take the spatial graph C_N Cartesian-powered d times, V=N^d, h=L/N, with L fixed. The bare scalar graph Laplacian is the sum of d commuting factor Laplacians (Kronecker sum). Its exact physical eigenvalues are

\[
\lambda_h(\mathbf k)=4h^{-2}\sum_{i=1}^d\sin^2(hk_i/2),\qquad k_i=2\pi n_i/L.
\]

From the cosine Taylor inequalities, valid on the real line by integration of the bounds on cosine,

\[
0\le |\mathbf k|^2-\lambda_h(\mathbf k)
\le \frac{h^2}{12}\sum_i k_i^4.
\]

Thus at each fixed mode convergence is O(h²). This is the bare graph spectrum, not a calculation of the interacting Hamiltonian spectrum or a covariant Laplacian with nontrivial holonomy.

With physical diffusion time tau, P_d=N^{-d} Tr exp(-tau L_h)=(P_1)^d by exact factorization. The running spectral dimension satisfies d_s^(d)=-2 tau d(log P_d)/d tau=d*d_s^(1). At fixed finite volume d_s tends to zero at infinite diffusion time (zero mode), and at fixed finite N also tends to zero as tau tends to zero. The continuum window is h² << tau << L².

For an exact scaling example set tau=L²/(8N). For signed mode j in [-N/2,N/2), tau lambda_j=(N/2) sin²(pi j/N). With q=j/sqrt(N), this converges on bounded q to pi² q²/2. The sine bound sin u >= 2u/pi on [0,pi/2] gives tau lambda_j >=2q², and sin u <= u gives tau lambda_j <=pi² q²/2. These integrable Gaussian bounds control the Riemann sums for both exp(-tau lambda_j) and tau lambda_j exp(-tau lambda_j), including their tails. Their ratio tends to 1/2 by the Gaussian second moment. Consequently d_s^(1) tends to 1 and d_s^(3) to 3 on this sequence. The heat trace CSV evaluates this exact finite product formula in floating point in O(N) time; no O(N³) matrix is allocated. The spatial dimension is selected by the graph construction, not dynamically derived.

## B. Controlled higher-dimensional microscopic model

At each vertex retain the four spin-1/2 flags indexed by V4; at each undirected edge retain a V4 link. Use the original matched exchange X_e=sum_f (4 s_xf dot s_y,f+g_e - I) and electric projector P_e (uniform average of link translations). Gauge transformations translate flags and their incident links. Set H=sum_e [X_e+rho(1-P_e)] in the same fixed exchange units, rho>0. This is an explicit model-family extension: coordination increases from 2 to 2d, not a dynamics that changes the graph. It reduces to the earlier unreduced ring at d=1. It does not refine the original electronic signed-Fock Hamiltonian or the 600-cell flag lift.

Use chi(x)=(-1)^(sum_i x_i), v_x=S_x^z and s_x=S_x dot S_(x+e1) (one specified orientation, not an orientation sum). O_a=V^(-1/2) sum_x chi(x) d_a,x. The scalar choice is a new directional extension. Every bare probe commutes with all P_e.

Exactly as for the ring, the Marshall sign makes every nonzero exchange off-diagonal negative on the even torus; electric moves preserve the sign. In the total Sz=0 sector the configuration graph is connected: independent link translations allow any matched flags on a given edge, and swaps on the connected graph of spin positions generate all permutations of fixed down-spin count. Thus the Perron ground is unique and strictly positive, invariant under local gauge permutations and translations. The latter may exchange the two sublattices but the total down-spin count 2V is even. A product of even-odd singlets on a perfect matching at fixed links has nonzero overlap in Marshall coordinates; global SU(2) invariance and uniqueness force a singlet ground. Each spin multiplet has integer total spin, hence intersects Sz=0. This justifies the same vector isotropy and translation identities as in SLR-612. For any physical local B_i the stability matrix is exactly G_ij=<B_i Omega,(H-E0)B_j Omega> >=0.

## C. Uniform vector first-moment bounds

There are dV edges. The exchange flip changes O_v by +/-2/sqrt(V), and spin isotropy gives

\[
M_{1,v}=-\tfrac43(\langle X\rangle/V+4d).
\]

For a matched spin and z=2d neighbors, let their total spin be j<=z/2. The central sum of exchange operators is at least -2z-2: the lower eigenvalue of 4 s dot J is -2(j+1) when j>0, and zero for j=0. Summing over the 4V centers counts edges twice, so X/V >= -4(2d+1). Hence M1_v <=16(d+1)/3.

For a better floor, pair sites into dimers along direction e1 and use spin-two symmetric-site states (|2,-2>-t|1,-1>)/sqrt(1+t²) on the even-odd dimers. Uniform link states have zero electric cost. Each site is symmetric under every flag translation and each matched exchange compresses to S_x dot S_y-4, independent of links. Internal dimers have dot expectation -(4+4t+t²)/(1+t²); every other edge crosses distinct dimers with opposite mean magnetizations of magnitude m=(2+t²)/(1+t²). The two sites per dimer and dV total edges give

\[
\langle X\rangle_{\Omega}/V\le E_0/V
\le -4d-\tfrac12\frac{4+4t+t^2}{1+t^2}
-(d-\tfrac12)\left(\frac{2+t^2}{1+t^2}\right)^2 .
\]

At d=3, t=1/10 this establishes exactly

\[
\boxed{164364/10201\le M_{1,v}\le64/3}.
\]

No fit or interacting eigensolve is used. The scalar floor is not proved.

## D. Uniform connected-commutator estimates

Take a Hermitian gauge-invariant bare density d_x supported on a connected translated shape of l sites and internal links, norm <=b, commuting with electric projectors. The exact odd moment is M_m=1/2 <[O,ad_H^m O]> for odd m. A connected support of n vertices meets at most zn-(n-1)=(2d-1)n+1 edges (at least n-1 internal). After r commutators it has at most l+r sites. There are at most l(l+m) translates of the outer density meeting a final support: each overlap chooses one site from the shape and one from the support. The first commutator uses exchange spectral diameter 16; each remaining one costs <=16+rho; the outer costs 2b and the factor 1/2 cancels it. Expanding all sequences and the translation sums gives

\[
0\le M_m\le 16b^2l(l+m)(16+\rho)^{m-1}
\prod_{r=0}^{m-1}[(2d-1)(l+r)+1].
\]

The absolute estimate remains valid with periodic wrapping and does not require a unique state for the counting itself. At d=3 the vector (l,b)=(1,2) and directional scalar (2,6) give M3_v<=270336(16+rho)^2 and M1_s<=38016. They are conservative bounds, not sharp spectral estimates. The old 548 scalar bound was ring-specific. If a positive first-moment floor is present the factorial growth also supplies the fixed-exchange exponential envelope by the same even-series argument as SLR-614, but the scalar floor remains open.

Using the normalized energy-weighted vector measure, p_v(R)>=1-M3_v/(M1_v R²). The certified radii for at least half the vector weight in 3D are R=4580 at rho=9 and R=14655 at rho=64. These very loose fixed-exchange-unit radii do not certify separation at R=10/3 or any physical relativistic refinement J_N->infinity. Indeed rescaling the Hamiltonian multiplies M3/M1 by J_N²; these bounds alone do not give finite physical support.

## E. Lorentzian reference and next test

A reference wave equation I ddot(phi)+C L_h phi=0 with I,C>0 has omega²=(C/I)lambda_h(k) and converges to a 3+1 wave equation. Its speed is supplied by C/I, not derived here from H. The microscopic matrix response still needs a gapless sector and well-defined frequency and spatial derivative expansion, positive inertia and the common limiting tensor I_s^(-1/2) C_s^{ij} I_s^(-1/2) -> c_*² g^{ij} 1_s. A gapless density requires its Ward-compatible response treatment, not indiscriminate inverse moments. Neither dynamical geometry, Lorentz invariance of the full many-body theory, selection of three dimensions, scalar normalization, paired separation nor a 600-cell transporter-consistent refinement follows from this graph test.

Next: compute a low-dimensional directional scalar/vector resolvent benchmark on the actual 3D family, then test the dimension-dependent scalar floor and paired local stability constraints. Keep SLR-616 separate and retain prior negative results. The original goal is distinct sectors sharing geometry, not force merger.

## Verification

Run `python dim001.py` and `python -m unittest -v`. The exact coefficients are rational and the heat-trace/dispersion figures are numerical. Seven Lean supporting scalar arithmetic declarations are checked in [Dimensional.lean](../../formal/lean-4.19/slr-dim-002/Dimensional.lean); the graph construction, ground-state argument, connected counting and Gaussian limit are analytical rather than Lean-formalized. No new many-body eigensolve or physical continuum identification is claimed.
