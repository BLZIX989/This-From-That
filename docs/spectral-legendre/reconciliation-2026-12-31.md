# Spectral–Legendre reconciliation — December 31, 2026

## Subsequent update through 611

See the [new crosswalk](../../registers/slr/), [proof supplement](proofs.pdf), [LaTeX](proofs.tex), [Lean reports](../../formal/logs/slr.log) and [matched-energy replay](../../reproducibility/slr-611/). The historical baseline below predates the recovery of additional tagged excerpts and the Lean replay. The improved finite bounds do not establish persistence.

Baseline: main commit 9093dce68be6bbffa5085dfde01fbec825cd3493 (merged PR #48, SLR-610A–D). Initial audit was at f8f2e17086bebe88764a9f9a2c3ec3316ab82903 (SLR-609).
Scope: SLR-A01 and SLR-263–266 from the December 31 chat, its finite benchmarks, and reconciliation with the newer repository SLR-608–610D results. The original 262-row extended registry is byte-identical to the supplied chat CSV (Git blob 26e49506b136f8bb44da53cac1ea47b5a86e97a0). It is retained unchanged. The supplementary register uses the four chat investigation IDs and A01, not the local 1–290 display-equation numbering, which is not canonical. No identifier is assigned to the undocumented intervening SLR-267–607 sequence.

The objective is to explain why distinct interactions exist, not to force the four interactions into a single force. Shared admissible rules and, if established, a common causal geometry need not imply identical couplings or sectors. The independent SM/GR reverse reconstruction, the forward electronic Hamiltonian, and their matching gate remain distinct. No GCI milestone is promoted.

## SLR-A01: independently constructed reference theory

For a static positive spatial metric and positive constants chi_0,D_0, use the phase-density action

\[
S=\int dt\,d^dx\sqrt g\left[\hbar n(\partial_t\theta-A_0)
-\frac{(n-n_0)^2}{2\chi_0}
-\frac{\mathcal D_0}2 g^{ij}(\partial_i\theta-A_i)(\partial_j\theta-A_j)\right].
\]

Under theta -> theta+alpha, A -> A+d alpha the source-coupled action is invariant. With sources zero, n-n_0=hbar chi_0 dot theta and hbar dot n=D_0 Laplacian theta; j^i=-(D_0/hbar)g^{ij} partial_j theta gives continuity. The Hamiltonian is the sum of positive density and gradient squares, e''=1/chi_0. For a fixed twist branch on a periodic interval of length L, E_0(Phi)-E_0(0)=D_0 Phi^2/(2L) near zero twist. These are reference-action properties, not proof of the microscopic compressibility/stiffness.

Eliminate n, discarding the background total derivative for fixed boundary data, to obtain

\[
S_\theta=\frac12\int\sqrt g\,dt\,d^dx\,[\hbar^2\chi_0\dot\theta^2-\mathcal D_0|\nabla\theta|_g^2],
\quad c_*^2=\mathcal D_0/(\hbar^2\chi_0).
\]

At nonzero momentum k, E_k=hbar c_*|k|_g, the physical density response and measure are

\[
\chi_{nn}(i\omega,k)=\frac{\mathcal D_0|k|_g^2}{\hbar^2\omega^2+E_k^2},\quad
d\mu_k(E)=\frac{\mathcal D_0|k|_g^2}{2E_k}\delta_{E_k}(dE),\quad
M_r(k)=\frac{\mathcal D_0|k|_g^2}{2} E_k^{r-1}.
\]

Thus M_-1=chi_0/2, M_0=chi_0 E_k/2, M_1=chi_0 E_k^2/2, M_3/M_1=E_k^2. The equal-time moment inequality saturates. The source cannot satisfy SLR-129: -partial_i partial_j M_-1=0 while 2 hbar^2 c_*^2 g^{ij} M_-3=chi_0 g^{ij}/|k|_g^2. The correct phase kernel is hbar^2 chi_0 omega^2+D_0 |k|_g^2, whereas the density inverse is chi_0^-1+hbar^2 omega^2/(D_0|k|_g^2); their ratio is chi_0 D_0 |k|_g^2. This is not an inconsistency of dispersion. SLR-071 also needs vanishing first momentum derivatives of chi (or the additional inverse-derivative terms).

With forward spatial differences, k_hat=2 sin(kh/2)/h and E_h/E=1-k^2 h^2/24+O(h^4) at bounded nonzero k. The response uses k_hat instead of k. Extend the positive response multipliers by zero outside the momentum band and treat conserved zero modes separately. Pointwise a.e. convergence and 0<=chi_h<=chi_0 imply strong convergence of chi_h and its positive square root. For J_h weak-to J, chi_h^(1/2) J_h weak-to chi^(1/2) J; lower semicontinuity of the norm gives the Mosco lower bound for W_h=1/2<J,chi_h J>. Constant J gives recovery. Convex conjugacy gives Mosco convergence of Gamma_h=W_h^*, with inverse quadratic form on its natural domain and infinity outside (do not assert a bounded inverse). For multiple sectors, I=hbar^2 C, C>0, imposing D=c_*^2 I gives I^-1/2 D I^-1/2=c_*^2 Id. This is constructed, not inferred from microscopic dynamics.

## SLR-263: ultraviolet filter

Assume a physical source and a finite-dimensional self-adjoint H_N (or justified spectral calculus in an infinite-dimensional extension), nonzero connected f_N, positive excitation operator K_N=H_N-E_0, no residual zero-energy weight in inverse moments, and M_1=integral E dmu>0. For the Hermitian source, let Q_L=f_L(ad_H)Q with f_L(E)=L^2/(E^2+L^2), L>0. Even real f_L preserves Hermiticity, and conjugation-commuting gauge transformations preserve physical-source invariance if H and Q are invariant. The Hamiltonian is unchanged, but the observable is changed for finite L; locality is not proved. In the eigenbasis the transition amplitude is multiplied by f_L(E), so dmu_L=f_L^2 dmu exactly. For a complex Fourier channel one uses the adjoint-paired positive measure or Hermitian real/imaginary components.

From (E^2-L^2)^2>=0, E^2 f_L(E)^2<=L^2/4, hence

\[
M_3^{(L)}\le \tfrac14 L^2 M_1.
\]

For A_N>0 and M_1<=b A_N this proves the uniform filtered third-moment bound b L^2/4 at fixed physical L. Since 0<=1-f_L^2<=2E^2/L^2, the difference of susceptibilities (defined with 2E/(E^2+hbar^2 omega^2)) satisfies

\[
0\le(\chi_N-\chi_{N,L})/A_N\le4b/L^2
\]

uniformly in N and real Euclidean frequency where responses are defined. If fixed-L normalized responses converge as N grows, the triangle inequality gives the two-stage limit lim_N chi_N/A_N=lim_L lim_N chi_{N,L}/A_N. This does not bound the *unfiltered* third moment, prove derivative convergence, locality, or prove existence of fixed-L limits.

Let p_N(R)=integral_[0,R] E dmu/M_1. Then M_1^(L)>=f_L(R)^2 p_N(R) M_1. Under aA_N<=M_1 and positive uniform p_N(R), the filtered first-moment floor follows. For the normalized u=K^(1/2)f/sqrt(M_1), if a unit witness w has <w,K w><=E_* and |<w,u>|>=q_*>0, split into the spectral projector on [0,R] and its complement. Markov and Cauchy–Schwarz give q_*<=sqrt(p_N(R))+sqrt(E_*/R), hence p_N(4 E_*/q_*^2)>=q_*^2/4. These are conditional microscopic survival theorems.

## SLR-264: static susceptibility

For fixed k_phys>0, J_N=alpha N, k_N=k_phys/N, lambda_N=4 sin^2(k_N/2), fixed nonzero s, A_N=J_N s^2 lambda_N=alpha s^2 k_phys^2/N+O(N^-3). At large N, 4 alpha s^2 k_phys^2/(pi^2 N)<=A_N<=alpha s^2 k_phys^2/N. Both J_N^2 lambda_N -> alpha^2 k_phys^2 and J_N sqrt(lambda_N) -> alpha k_phys.

The desired dimensionless finite-momentum inequality is J_N chi_N(0,k_N)<=C_comp s^2. It implies M_-1/A_N<=C_comp/(2 J_N^2 lambda_N) and limsup <= C_comp/(2 alpha^2 k_phys^2). Equivalently, on the positive excitation subspace,

\[
M_{-1}=\sup_\psi[2\Re\langle f,\psi\rangle-\langle\psi,K\psi\rangle],\quad
|\langle f,\psi\rangle|^2\le\frac{C_{\rm comp}s^2}{2J_N}\langle\psi,K\psi\rangle.
\]

The last inequality is a *required microscopic estimate*, not a consequence of generic thermodynamic convexity. Homogeneous compressibility need not control the simultaneous nonzero-momentum finite-size limit. Finite positive reference chi_0 cannot establish this for the original electronic source.

## SLR-265: structure factor and corrections

Cauchy–Schwarz gives M_1^2<=M_0 M_2 and M_0^2<=M_-1 M_1. Thus M_0>=M_1^2/M_2 but M_0<=sqrt(M_-1 M_1). Likewise Delta_min <= M_1/M_0 implies M_0<=M_1/Delta_min for Delta_min>0, not a lower bound. An acoustic mode may have zero density-source weight. If M_1<=b A_N and M_-1<=C_-1 A_N, M_0<=sqrt(b C_-1) A_N. The missing lower bound M_0>=c_0 A_N needs an independent estimate. Sufficient alternatives are M_2<=C_2 A_N with M_1>=aA_N (c_0=a^2/C_2), source mean energy M_1/M_0<=c_v J_N sqrt(lambda_N) (asymptotic c_0=a/(c_v alpha k_phys)), or acoustic pole weight Z_N>=z_* s^2 sqrt(lambda_N) (asymptotic c_0=z_*/(alpha k_phys)). The 2/3 coefficient from SLR-245 is scoped to its reduced matter-electric hypotheses and is not transferred to the electronic source without proof.

Counterexample: choose A_N=1/N and dmu_N=(A_N/N) delta_N. Then M_1/A_N=1, M_-1/A_N=1/N^2, but M_0/A_N=1/N and for every fixed R, p_N(R)=0 eventually. This measure can be realized by a finite self-adjoint diagonal system and a Hermitian source; adding a source-invisible eigenstate at E=1 leaves every moment unchanged. A first-moment floor, inverse-moment upper bound and mere existence of a soft state cannot prove survival.

## SLR-266: direct low-energy survival

Assume a A_N<=M_1<=b A_N, M_0>=c_0 A_N and M_-1<=C_-1 A_N with constants positive and finite. Jensen for x=1/E gives M_(1/2)^2>=M_0^3/M_-1, hence the natural witness f/sqrt(M_0) has E_*<=b/c_0 and q_*^2>=c_0^2/(b C_-1). A stronger direct result eliminates fractional moments. Split the measure at R: integral_(R,infty) dmu<=M_1/R. Cauchy–Schwarz restricted to (0,R] gives (integral dmu)^2<=M_-1 integral E dmu. Therefore

\[
p_N(R)\ge\frac{(M_0-M_1/R)_+^2}{M_{-1} M_1}
\ge\frac{(c_0-b/R)_+^2}{C_{-1}b}.
\]

Taking R=2b/c_0 gives p_N(R)>=c_0^2/(4 C_-1 b), and

\[
M_1^{(L)}/A_N\ge \frac{a c_0^2}{4 C_{-1}b}
\left(\frac{L^2}{L^2+4 b^2/c_0^2}\right)^2.
\]

The three-moment hypotheses suffice for a response-preserving finite-cutoff route; the cutoff-free electronic M_3 bound remains open. Asymptotic hypotheses give the corresponding eventual bounds rather than bounds for all finite N. The diagnostic S_N=M_0^2/(M_-1 M_1) lies in (0,1], with equality iff the nonzero measure is supported at a single energy. It is not on its own a limit or pole-identification theorem.

## Numerical evidence and reconciliation to SLR-609

See [replay and data](../../computational/slr-chat-reconciliation/README.md). The chat benchmark has five regulator grids, a three-sector constructed matrix, two twisted spin-two sizes and nine distinguishable path composite calculations. All were replayed. The new projected inverse solves for the twisted comparator give normalized M_-1 of 0.00306099 and 0.00233242, normalized M_0 of 0.03870858 and 0.03290480, and S_N of 0.990145 and 0.973368 for N=4,6. The physical third/first moment ratio grew from 181.349 to 291.992 under illustrative J=N. Neither two-size trend proves a limit. The comparator's antiperiodic source has k_phys=pi; it is not the four-flag ring longitudinal source or the unchanged original electronic Hamiltonian. Nine positive finite distinguishable-path binding values do not prove infinite-volume binding or the exclusion-constrained result.

The repository main has newer SLR-429/470/492/608/609 scripts and data. SLR-609 derives conditional diagnostics from SLR-608's matrix-free momentum-reduced *reduced* model. Its rho=9, Lambda=5 staggered/scalar response ratios are 19.75277 at N=4 and 26.13857 at N=6; rho=64, N=6 gives 35.05333. With the declared cutoff 20, the saved conditional staggered lower spectral fractions are 0.359850, 0.330317 and 0.490329, respectively. The scalar and longitudinal lower bounds are zero at those sizes (not evidence of zero actual weight). Staggered momentum q=N/2 is not fixed physical longitudinal k_N=2pi/N. These distinct probes cannot be substituted for one another. Ground identification and model errors are not covered by the stored conditional linear-solve error. Replaying SLR-609 aggregation from both stored 608 inputs gave 15 identical summary rows and zero fit rows; the latter is correct because no group has three sizes. This does not independently recompute SLR-608 eigenstates.

While preparing this update, PR #48 merged [SLR-610A–D](../../reproducibility/slr-610/README.md) into main. Preserve it in full: its unscaled Hamiltonian excitation variable epsilon is related to this chat's scaled E by E=J_N epsilon, with m_r the moments in epsilon and M_r=J_N^r m_r. Thus a fixed cutoff R in E corresponds to epsilon<=R/J_N; the 610 fixed unscaled window is a different limit, not a contradiction or replacement of SLR-263. In particular 610B's B_N=||f||^2/m_1, and our M_0/M_1=B_N/J_N. If B_N=o(N), 610B directly obstructs survival in this chat's fixed scaled-energy window, consistently with the necessity of a structure-factor floor. Its 610D fixed-unscaled-window separation criterion concerns distinct scalar and staggered vector channels and does not establish longitudinal density-source survival. The fixed-window lower separation margins at rho=9,64 and N=4 are 0.03298985 and 0.16300733, respectively; at N=6 they are 0.08986497 and 0.23799165. The sufficient uniform second-moment/inverse-moment test AB^2<4/27 fails at both four-site couplings (0.426756 and 2.125946); this is inconclusive, not a falsification. The current 609 aggregation including N=2 independently replayed with all 21 summary and 20 fit data rows matching exactly. At N=2 the staggered scalar probe vanishes exactly and the two vector momenta alias, so these exploratory fits are not thermodynamic evidence. The earlier 15-row/empty-fit replay applies only to the older two-size snapshot; do not conflate these tables.

Repository history already integrates reverse reconstruction PRs 38–47, including chiral and Yang–Mills ADM, interaction curvature, spin-symplectic reduction, independent-physics IPR-001/002 and archive organization. Those source files and evidence records are retained; no claim is made to have recovered uncommitted material from every prior chat. The current matching gate is the physically identified normalized M_-1, M_0, M_1 for the same source and unchanged original electronic Hamiltonian, followed by finite-energy spectral survival, source locality/renormalization, measure convergence and reference kernel matching. Matrix-valued and higher-vertex matching, chiral/gauge constraints, gravity and empirical identification remain open.

Verification in this update: symbolic elementary identities, rational single-pole moments and counterexample, finite numerical replays, projected solve residuals, and SLR-609 CSV aggregation at both the initial and post-PR-48 baselines. No Lean kernel replay: pinned Lean executable unavailable in this execution environment. No new Lean source or archived proof report is registered. Full repository checker requires a complete checkout including archived binaries and was not run with the connector-only repository access. Existing sources, archive hashes and routing artifacts are unmodified.

## Subsequent SLR-611 checkpoint

The [canonical register, new direct-survival proof and finite numerical replay](slr-611.md) extend this reconciliation without changing the archived original equations. The source-visible bounded mean-energy and coherence criterion is now recorded with checked finite-sum and scalar ingredients; the full electronic uniform bounds remain open.
