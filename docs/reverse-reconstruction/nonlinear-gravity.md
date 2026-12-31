# TFT-REV-004 — Nonlinear Einstein variation, boundaries and constraints

The reference theory assumes a smooth four-dimensional oriented, time-oriented Lorentzian manifold, metric signature \((-+++)\), the torsion-free metric-compatible connection, differentiable variations and a fixed positive \(\kappa=8\pi G\) in natural units. The curvature convention is
\(R^\rho{}_{\sigma\mu\nu}=\partial_\mu\Gamma^\rho_{\nu\sigma}-\partial_\nu\Gamma^\rho_{\mu\sigma}+\Gamma^\rho_{\mu\lambda}\Gamma^\lambda_{\nu\sigma}-\Gamma^\rho_{\nu\lambda}\Gamma^\lambda_{\mu\sigma}\);
\(R_{\sigma\nu}=R^\rho{}_{\sigma\rho\nu}\). Smooth non-null boundaries with fixed induced metric are considered. Corners, null boundaries, asymptotic charges and quantum geometry are separate obligations. The Einstein--Hilbert action and allowable boundary data are reference physical inputs. For the ADM constraint algebra use pure gravity with constant \(\Lambda\), smooth compact spatial slices without boundary or compactly supported smearings, a spacelike foliation, positive lapse and regular constraints. Matter contributions are indicated but their canonical algebra requires separate model-specific proof.

## REV.31 — Inverse metric and measure variations

Let \(h_{\mu\nu}=\delta g_{\mu\nu}\) be symmetric. Vary \(g^{\mu\alpha}g_{\alpha\nu}=\delta^\mu_\nu\) to get \((\delta g^{-1})g+g^{-1}\delta g=0\). Multiply by \(g^{-1}\) to obtain
\(\delta g^{\mu\nu}=-g^{\mu\alpha}g^{\nu\beta}h_{\alpha\beta}=-h^{\mu\nu}\).
Multilinearity of the determinant in its columns yields the sum of determinants with one varied column. The cofactor identity for an invertible matrix makes the sum \(\delta\det g=(\det g)\operatorname{tr}(g^{-1}h)\). Since \(\det g<0\) on a Lorentz chart, the derivative of its positive volume factor is

\[
\boxed{\delta\sqrt{-g}=\tfrac12\sqrt{-g}\,g^{\mu\nu}h_{\mu\nu}
=-\tfrac12\sqrt{-g}\,g_{\mu\nu}\delta g^{\mu\nu}.}
\tag{REV.31}
\]

Here \(h=g^{\mu\nu}h_{\mu\nu}\) denotes the trace when no indices are displayed. These formulas hold locally for nondegenerate metrics; crossing a degeneracy is not covered.

## REV.32 — Levi-Civita connection and its true tensor variation

Metric compatibility gives \(\partial_\mu g_{\nu\rho}=\Gamma^\sigma_{\mu\nu}g_{\sigma\rho}+\Gamma^\sigma_{\mu\rho}g_{\nu\sigma}\). Add the two cyclic equations and subtract the third, use torsion-free lower-index symmetry and multiply by \(g^{-1}\):

\[
\Gamma^\rho_{\mu\nu}=\tfrac12 g^{\rho\sigma}
(\partial_\mu g_{\sigma\nu}+\partial_\nu g_{\sigma\mu}-\partial_\sigma g_{\mu\nu}).
\tag{REV.32a}
\]

This also proves uniqueness. The connection variation is tensorial: the inhomogeneous coordinate-transform term is independent of the metric variation. Vary \(\nabla_\mu g_{\nu\sigma}=0\), giving \(\nabla_\mu h_{\nu\sigma}=\delta\Gamma^\lambda_{\mu\nu}g_{\lambda\sigma}+\delta\Gamma^\lambda_{\mu\sigma}g_{\nu\lambda}\). Repeat the preceding permutation argument:

\[
\boxed{\delta\Gamma^\rho_{\mu\nu}=\tfrac12 g^{\rho\sigma}
(\nabla_\mu h_{\sigma\nu}+\nabla_\nu h_{\sigma\mu}-\nabla_\sigma h_{\mu\nu}).}
\tag{REV.32b}
\]

No flat-background approximation occurred. The symbolic certificate independently compares this formula against a direct variation of the nonlinear connection for an arbitrary FLRW scale factor with arbitrary time lapse.

## REV.33 — Palatini identity and scalar-curvature variation

Differentiate the defining Riemann tensor, keeping both connection-product derivatives. The result is
\(\partial_\mu\delta\Gamma^\rho_{\nu\sigma}-\partial_\nu\delta\Gamma^\rho_{\mu\sigma}+\delta\Gamma^\rho_{\mu\lambda}\Gamma^\lambda_{\nu\sigma}+\Gamma^\rho_{\mu\lambda}\delta\Gamma^\lambda_{\nu\sigma}-(\mu\leftrightarrow\nu)\), where the antisymmetrization of the product terms is meant. These are exactly the terms in the covariant curl of the connection variation: the extra lower \(\mu,\nu\) terms cancel by torsion-free symmetry. Hence

\[
\delta R^\rho{}_{\sigma\mu\nu}
=\nabla_\mu\delta\Gamma^\rho_{\nu\sigma}-\nabla_\nu\delta\Gamma^\rho_{\mu\sigma},\quad
\delta R_{\mu\nu}=\nabla_\rho\delta\Gamma^\rho_{\nu\mu}-\nabla_\nu\delta\Gamma^\rho_{\rho\mu}.
\tag{REV.33a}
\]

Contracting with \(g^{\mu\nu}\) and using \(\nabla g=0\), \(g^{\mu\nu}\delta\Gamma^\rho_{\mu\nu}=\nabla_\mu h^{\rho\mu}-\tfrac12\nabla^\rho h\) and \(\delta\Gamma^\rho_{\rho\mu}=\tfrac12\nabla_\mu h\). Thus

\[
\delta R=-R^{\mu\nu}h_{\mu\nu}+\nabla_\rho v^\rho,\qquad
v^\rho=\nabla_\nu h^{\rho\nu}-\nabla^\rho h.
\tag{REV.33b}
\]

Both the inverse variation and curvature variation are needed. Dropping the divergence without specifying a boundary problem would not be legitimate.

## REV.34 — Einstein equation and contracted Bianchi identity

Take \(S_{\rm EH}=(2\kappa)^{-1}\int_M\sqrt{-g}(R-2\Lambda)d^4x\). Combine REV.31 and REV.33. For compactly supported \(h\), no surface term remains. Define \(T_{\mu\nu}=-2(\sqrt{-g})^{-1}\delta S_m/\delta g^{\mu\nu}\) for the specified covariant matter action. Thus \(\delta S_m=\tfrac12\int\sqrt{-g}T^{\mu\nu}h_{\mu\nu}\) and

\[
\delta(S_{\rm EH}+S_m)=\frac1{2\kappa}
\int\sqrt{-g}\,(-G^{\mu\nu}-\Lambda g^{\mu\nu}+\kappa T^{\mu\nu})h_{\mu\nu}.
\]

Arbitrary compactly supported symmetric variations give, by the fundamental lemma of the calculus of variations,

\[
G_{\mu\nu}+\Lambda g_{\mu\nu}=\kappa T_{\mu\nu},
\qquad R=4\Lambda-\kappa T,\qquad
R_{\mu\nu}=\kappa(T_{\mu\nu}-\tfrac12g_{\mu\nu}T)+\Lambda g_{\mu\nu}.
\tag{REV.34a}
\]

The algebraic Riemann symmetries follow from the torsion-free commutator, metric compatibility and the cyclic sum (in normal coordinates the first Bianchi identity follows by cancellation of second derivatives of the metric; tensoriality extends it to all charts). The differential Bianchi identity follows from the Jacobi identity of the covariant derivative commutators; equivalently in normal coordinates the cyclic sum of covariant derivatives of \(R^\rho{}_{\sigma\mu\nu}\) reduces to cancelling third derivatives. Contract it using the Riemann pair symmetries and \(\nabla g=0\), yielding \(\nabla^\mu R_{\mu\nu}=\tfrac12\nabla_\nu R\). Consequently

\[
\nabla^\mu G_{\mu\nu}=0,\qquad \nabla^\mu T_{\mu\nu}=0
\tag{REV.34b}
\]

on the Einstein equations with constant \(\Lambda,\kappa\). An independent matter identity holds on the matter equations: a compactly supported diffeomorphism has \(\delta g_{\mu\nu}=2\nabla_{(\mu}\xi_{\nu)}\); diffeomorphism invariance and integration by parts give \(-\int\sqrt{-g}\xi_\nu\nabla_\mu T^{\mu\nu}=0\). Conservation applies to the total stress; individual interacting components can exchange it. It does not select the conserved improvement coefficient of REV.20. The analytic general argument uses smooth geometry; Lean checks the trace and contracted algebra, while exact computations test the tensor identities on FLRW and verify Ricci-flat but nonzero tidal curvature in a Schwarzschild patch.

## REV.35 — Dirichlet boundary variation and Gibbons--Hawking--York term

For outward unit normal \(n\), set \(\epsilon=n^\mu n_\mu=\pm1\), induced metric \(\gamma_{\mu\nu}=g_{\mu\nu}-\epsilon n_\mu n_\nu\), and \(K=\gamma^{\mu\nu}\nabla_\mu n_\nu\). The divergence theorem gives the EH surface variation \((2\kappa)^{-1}\int_{\partial M}\epsilon\sqrt{|\gamma|}n_\rho v^\rho\). Use a Gaussian normal collar \(ds^2=\epsilon\,ds_{\perp}^2+\gamma_{ab}dy^ady^b\) with \(n=\partial_{s_\perp}\), and boundary-adapted variations with fixed collar coordinate and \(\delta g_{\perp\perp}=\delta g_{\perp a}=0\). Fix the induced metric \(\delta\gamma_{ab}=0\) at the boundary, but permit its normal derivative to vary. At the boundary \(n_\rho v^\rho=-\gamma^{ab}\partial_\perp\delta\gamma_{ab}\); the unvaried metric factors and tangential derivatives of the zero boundary variation cancel. As \(K_{ab}=\tfrac12\partial_\perp\gamma_{ab}\), the variation of \(K\) is \(+\tfrac12\gamma^{ab}\partial_\perp\delta\gamma_{ab}\). Therefore the action

\[
S_{\rm GHY}=\frac1{\kappa}\int_{\partial M}d^3y\,\epsilon\sqrt{|\gamma|}K
\tag{REV.35}
\]

cancels precisely the normal-derivative term. This collar computation establishes the cancellation in a boundary-adapted gauge; the standard coordinate-independent Dirichlet variation follows by covariance and the freedom to choose a Gaussian collar. It requires a smooth non-null boundary and fixed induced metric, not arbitrary boundary data. Additional corner or null-boundary terms must be reconstructed separately.

## REV.36 — Foliation and curvature split

Let the metric be \(ds^2=-N^2dt^2+\gamma_{ij}(dx^i+N^idt)(dx^j+N^jdt)\), with \(N>0\). Block determinant gives \(\sqrt{-g}=N\sqrt\gamma\), and the unit future normal is \(n=N^{-1}(\partial_t-N^i\partial_i)\). The spatial projection of \(\nabla n\) defines
\(K_{ij}=\frac1{2N}(\dot\gamma_{ij}-D_iN_j-D_jN_i)\), with \(D\) the induced Levi-Civita derivative. For tangent vectors \(X,Y\), projection gives \(\nabla_XY=D_XY+K(X,Y)n\) and \(\nabla_Xn=K(X,\cdot)^\sharp\). Insert this in the curvature commutator: the projected tangent terms yield the Gauss relation \(R^{(4)}_{ijkl}=R^{(3)}_{ijkl}+K_{ik}K_{jl}-K_{il}K_{jk}\). The normal term yields the Codazzi relation, equivalently the momentum projection \(G_{\mu\nu}n^\mu\gamma^\nu_i=D_jK^j_i-D_iK\) in this convention. Contracting the Gauss relation gives the spatial curvature sum \(R^{(3)}+K^2-K_{ij}K^{ij}\).

Set \(a^\mu=n^\nu\nabla_\nu n^\mu\). From \(\nabla_\mu n^\mu=K\), commuting derivatives in \(n^\nu\nabla_\nu\nabla_\mu n^\mu\) and applying the product rule gives \(R_{\mu\nu}n^\mu n^\nu=-n^\mu\nabla_\mu K-K_{ij}K^{ij}+\nabla_\mu a^\mu\); the last term is the acceleration divergence. The spacetime scalar curvature is spatial contraction minus twice this normal contraction. As \(\nabla_\mu(n^\mu K)=n^\mu\nabla_\mu K+K^2\), it follows that

\[
R^{(4)}=R^{(3)}+K_{ij}K^{ij}-K^2+2\nabla_\mu(n^\mu K-a^\mu).
\tag{REV.36a}
\]

For closed spatial slices, the temporal divergence cancels the GHY contribution at initial and final hypersurfaces with their outward normal signs. The remaining action is

\[
S_{\rm ADM}=\frac1{2\kappa}\int dt\,d^3x\,N\sqrt\gamma
(R^{(3)}+K_{ij}K^{ij}-K^2-2\Lambda).
\tag{REV.36b}
\]

A nonclosed spatial slice needs its own spatial boundary action. The independent certificate tests the curvature split for arbitrary lapse FLRW and three independently evolving Bianchi I scale factors.

## REV.37 — Canonical momentum and Legendre transform

Holding \(N,N^i,\gamma\) fixed, \(\partial K_{ab}/\partial\dot\gamma_{ij}=\delta^i_{(a}\delta^j_{b)}/(2N)\). Hence the density conjugate to \(\gamma_{ij}\) and its inverse relation in three spatial dimensions are

\[
\pi^{ij}=\frac{\sqrt\gamma}{2\kappa}(K^{ij}-K\gamma^{ij}),\quad
\pi=-\frac{\sqrt\gamma}{\kappa}K,\quad
K^{ij}=\frac{2\kappa}{\sqrt\gamma}(\pi^{ij}-\tfrac12\pi\gamma^{ij}).
\tag{REV.37a}
\]

The trace-reversal map is invertible in three dimensions. Use \(\dot\gamma_{ij}=2NK_{ij}+D_iN_j+D_jN_i\) in \(\pi^{ij}\dot\gamma_{ij}-\mathcal L\). Integration by parts on the shift term (covariant derivative of a weight-one density) produces the Hamiltonian

\[
H_{\rm bulk}[N,\mathbf N]=\int d^3x\,(N\mathcal H+N^i\mathcal H_i),
\tag{REV.37b}
\]
\[
\mathcal H=\frac{2\kappa}{\sqrt\gamma}(\pi_{ij}\pi^{ij}-\tfrac12\pi^2)
-\frac{\sqrt\gamma}{2\kappa}(R^{(3)}-2\Lambda),\qquad
\mathcal H_i=-2D_j\pi^j{}_i .
\tag{REV.37c}
\]

There are no lapse or shift time derivatives. Their conjugate momenta vanish as primary constraints if these variables are retained in phase space.

## REV.38 — Hamiltonian and momentum constraints

Vary the lapse and shift independently in the canonical action \(\int(\pi^{ij}\dot\gamma_{ij}-N\mathcal H-N^i\mathcal H_i)\); for vacuum \(\mathcal H=\mathcal H_i=0\). Substituting REV.37 gives \(R^{(3)}+K^2-K_{ij}K^{ij}=2\Lambda\), \(D_jK^j{}_i-D_iK=0\). These equal the normal-normal and normal-tangent projections of the Einstein equations by REV.36. With minimally coupled matter, the geometric projection equations instead read

\[
R^{(3)}+K^2-K_{ij}K^{ij}=2\Lambda+2\kappa T_{nn},\qquad
D_jK^j{}_i-D_iK=\kappa T_{ni}.
\tag{REV.38}
\]

For a flat FLRW slice \(K^i_j=H_{\!F}\delta^i_j\), \(H_{\!F}=\dot a/(Na)\), so \(3H_{\!F}^2=\Lambda+\kappa T_{nn}\). This is independently verified in the vacuum lapse variation. Scalar density weights, boundary conditions and signs are fixed here; the numerical cosmological evolution has not been calibrated.

## REV.39 — Classical vacuum hypersurface-deformation algebra

Let \(H[N]=\int N\mathcal H\), \(D[X]=\int X^i\mathcal H_i=\int\pi^{ij}\mathcal L_X\gamma_{ij}\) with supported smearings. Use the canonical bracket \(\{F,G\}=\int(\delta F/\delta\gamma_{ij}\,\delta G/\delta\pi^{ij}-\delta F/\delta\pi^{ij}\,\delta G/\delta\gamma_{ij})\). Variation of \(D[X]\) in \(\pi\) gives the Lie derivative of \(\gamma\); integration by parts in the \(\gamma\) variation gives the Lie derivative of the contravariant weight-one \(\pi\) in its Hamiltonian flow. Thus \(D\) generates spatial diffeomorphisms. The Lie derivative commutator and the transformation of \(\mathcal H\) as scalar density yield \(\{D[X],D[Y]\}=D[[X,Y]]\), \(\{D[X],H[N]\}=H[\mathcal L_X N]\), with the stated bracket order.

For the remaining bracket, terms in \(\delta H[N]/\delta\gamma_{ij}\) containing no derivatives of the lapse cancel under antisymmetrization in \(N,M\). Vary the curvature using REV.33 in the three-dimensional spatial metric and integrate by parts twice. The derivative-of-lapse contribution and the momentum derivative are

\[
\frac{\delta H[N]}{\delta\gamma_{ij}}\Big|_{DN}
=-\frac{\sqrt\gamma}{2\kappa}(D^iD^jN-\gamma^{ij}D^2N),\qquad
\frac{\delta H[M]}{\delta\pi^{ij}}=\frac{4\kappa M}{\sqrt\gamma}
(\pi_{ij}-\tfrac12\pi\gamma_{ij}).
\]

Their contraction simplifies to \(-2M\pi^{ij}D_iD_jN\): in three dimensions the trace terms cancel exactly. Antisymmetrizing gives \(2\int\pi^{ij}(N D_iD_jM-M D_iD_jN)\). Integrating by parts and using the symmetry of \(\pi\) cancels the terms bilinear in first derivatives. Hence

\[
\boxed{
\{H[N],H[M]\}=
D[\gamma^{ij}(N D_jM-M D_jN)] .
}
\tag{REV.39}
\]

Together with the two spatial brackets this is the classical vacuum hypersurface-deformation algebra under the stated support and regularity assumptions. The metric-dependent structure function \(\gamma^{ij}\) is essential; it is not a fixed Lie algebra of four commuting generators. The exact certificate checks the trace contraction and an independent polynomial smearing integration-by-parts witness. Lean verifies the corresponding finite algebraic identities, not the unrestricted functional-Poisson proof. Inclusion of interacting matter, boundary charges or a quantum regulator requires a separate closure proof.

## REV.40 — Conditional degrees of freedom and microscopic acceptance gate

On a regular region of vacuum phase space the symmetric \(\gamma_{ij}\) has six components and six conjugate momenta. Four independent first-class constraints remove four constraint directions and four gauge directions, leaving \(12-2(4)=4\) phase dimensions per spatial point, or two configuration degrees of freedom. Equivalently, retaining lapse and shift adds eight phase variables and four primary first-class constraints, leaving the same count. This count invokes regular first-class symplectic reduction; singular configurations, global modes, nontrivial boundaries and quantum constraints can require separate treatment. The two local radiative polarizations agree with REV.05, without proving a graviton exists microscopically.

The reverse target now includes the nonlinear metric variation, Dirichlet action, normal and tangential constraints and structure-function closure, not merely a flat TT Hessian. No finite projected source map has been identified with these continuum operators. To make that identification, isolate the original constrained microscopic Hamiltonian, state, metric/lapse/shift source variations and their connected responses and prove sewing/refinement limits and the appropriate constraint bracket convergence. Positive pole weight, a common cone and transversality alone do not imply this nonlinear reconstruction. Newton's constant, the cosmological constant and allowed covariant higher-curvature terms remain independent physical input or effective parameters unless derived. No GCI advancement is asserted.

References: Arnowitt, Deser and Misner, The Dynamics of General Relativity (1962; reprint arXiv:gr-qc/0405109), https://arxiv.org/abs/gr-qc/0405109; Arnowitt, Deser and Misner, Dynamical Structure and Definition of Energy in General Relativity, Phys. Rev. 116 (1959) 1322, https://doi.org/10.1103/PhysRev.116.1322. The variation and constraint derivations above are supplied explicitly under the fixed conventions.
