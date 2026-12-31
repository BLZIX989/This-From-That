# TFT-REV Phase I — Reconciled geometric and action foundations (REV.50–58)

Base: main commit `51b32a8a64c42eb621f1e7e7dea3d46cc7a28211`, including merged PRs 35–37 and the later causal-geometry manuscripts. The original geometry-action branch was created at PR 35 but never committed because the session reached a usage limit. Its staging directory and exact Git blob identifiers cannot be retrieved after workspace maintenance and available Library/history searches. This checkpoint **rederives** the nine intended results from the stated reference structures, rather than claiming byte-for-byte recovery of the 38-page manuscript, 26 prior Lean reports or its original ledger. Only newly executed checks and kernel reports are registered here. P1-ADM.01–05 and P1-YM.01–06 retain their original identifiers and their proof scopes. No existing result is removed or renumbered.

Conventions follow REV.31–40: smooth Lorentzian signature $(-+++)$, $c=1$, $\kappa=8\pi G$; the curvature is $R(u,v)=[\nabla_u,\nabla_v]-\nabla_{[u,v]}$. We begin with independently specified classical reference fields, not a microscopic TFT ansatz.

## REV.50 — Nondegenerate metric duality and local connection existence

Let $V$ be a finite-dimensional real vector space, $g$ a symmetric bilinear form with trivial radical. The linear map $g^\flat:V\to V^*$, $g^\flat(v)(w)=g(v,w)$, is injective. Since $\dim V=\dim V^*$, it is surjective. Thus

```math
\boxed{\forall \ell\in V^*,\quad\exists! v\in V:\quad g(v,w)=\ell(w)\quad\forall w.}
```

No positive-definiteness assumption occurs. In a smooth chart with coordinate direction vectors $u,v,w$, put $d_x(u,v,w)=Dg_x[u](v,w)$. The Koszul covector is

```math
C_x(u,v)(w)=\frac12[d_x(u,v,w)+d_x(v,u,w)-d_x(w,u,v)].
```

The Fréchet derivatives are continuous multilinear maps, so $C_x(u,v)$ is a continuous covector. Define $\Gamma_x(u,v)=g_x^\sharp C_x(u,v)$, with $g^\sharp=(g^\flat)^{-1}$. In finite dimensions all linear maps are continuous; the inverse varies smoothly wherever the metric is invertible because matrix cofactors and determinant are smooth and the determinant is nonzero. REV.47 establishes symmetry and the metric compatibility relation, giving torsion freedom and uniqueness. This constructs the connection in a coordinate chart. Lean verifies algebraic duality and the actual continuous covector. A global smooth tangent-bundle definition is not substituted by a pointwise theorem.

## REV.51 — Coordinate transitions and a covariant derivative

On an overlapping chart with coordinate map $f$, let $J_x=Df_x$ be invertible and $H_x=D^2f_x$ symmetric. Write $\widetilde g_x(v,w)=g_{f(x)}(J_xv,J_xw)$. The ordinary Fréchet product and chain rules give

```math
\begin{aligned}
D\widetilde g_x[u](v,w)={}&Dg_{f(x)}[J_xu](J_xv,J_xw)\\
 &+g_{f(x)}(H_x(u,v),J_xw)+g_{f(x)}(J_xv,H_x(u,w)).
\end{aligned}
```

Substitution into the three Koszul terms cancels the two extraneous Hessian terms by symmetry. Invertibility of $J_x$ and nondegeneracy of $g$ then determine the raised coefficient:

```math
\boxed{J_x\widetilde\Gamma_x(u,v)=\Gamma_{f(x)}(J_xu,J_xv)+H_x(u,v).}
```

If $Y_{\rm old}\circ f=JY_{\rm new}$ on a neighborhood, differentiate this identity to obtain $DY_{\rm old}[Ju]=J DY_{\rm new}[u]+H(u,Y_{\rm new})$. Hence the inhomogeneous terms cancel and

```math
J_x(\widetilde\nabla_uY_{\rm new})=\nabla_{J_xu}Y_{\rm old}.
```

The local formula thus defines a smooth connection consistently across coordinate overlaps, analytically establishing chart descent for any smooth nondegenerate metric. The Lean module proves the actual pullback derivative, the Koszul overlap cancellation, pointwise nondegenerate raising, and differentiation of the neighborhood vector identity. It does not yet instantiate those statements as a global connection object on Mathlib's tangent bundle.

The independent exact witness uses $f(t,x,y,z)=(t+x^2,x,y,z)$, $g=J^T\eta J$, $\det g=-1$. Direct curvature computation gives $\Gamma^0{}_{11}=2$ but $R^i{}_{jkl}=0$ for every component. Nonzero connection coefficients alone cannot identify physical curvature.

## REV.52 — Curvature, metric compatibility and pair interchange

For commuting coordinate directions, write $P(u,v,w)=Dg[u](v,w)$ and $Q(u,v,p,q)=D^2g[u,v](p,q)$. Metric compatibility gives

```math
P(u,p,q)=g(\Gamma(u,p),q)+g(p,\Gamma(u,q)).
```

Differentiate with respect to another fixed direction and use symmetry of $Q$ in its derivative indices. Subtract the two equations. The terms involving one connection in each slot cancel; the remaining terms give

```math
\boxed{g(R(u,v)p,q)+g(p,R(u,v)q)=0.}
```

Thus no positive metric hypothesis is needed for skew-adjoint curvature. With $R_{abcd}=g(R(a,b)c,d)$, the first and last pair are antisymmetric. The torsion-free algebraic Bianchi identity, already established locally in REV.47, yields pair interchange. For explicit verification set $X=R_{abcd}$, $Y=R_{acbd}$, $Z=R_{adbc}$, $X'=R_{cdab}$, $Y'=R_{bdac}$ and $Z'=R_{bcad}$. The four cyclic identities reduce by the two antisymmetries to

```math
X+Z'-Y=0,\quad -X+Y'-Z=0,\quad
-Y+X'+Z=0,\quad -Z'-X'+Y'=0.
```

Eliminating $Y,Z,Y',Z'$ gives $X'=X$. Lean checks the differentiated compatibility-jet cancellation and the four cyclic identities; the general jet-to-tensor identification is analytical. The exact FLRW certificate independently checks every pair symmetry and the first Bianchi identity.

## REV.53 — Full local differential Bianchi identity

In a trivialization, let $A$ be a twice continuously differentiable one-form valued in an associative normed algebra, and set

```math
F_x(u,v)=DA_x[u](v)-DA_x[v](u)+[A_x(u),A_x(v)].
```

The derivative follows from the linear and product rules:

```math
\begin{aligned}
DF_x[u](v,w)={}&D^2A_x[u,v](w)-D^2A_x[u,w](v)\\
 &+[DA_x[u](v),A_x(w)]+[A_x(v),DA_x[u](w)].
\end{aligned}
```

Summing this expression and $[A_x(u),F_x(v,w)]$ cyclically cancels the second derivatives by Schwarz symmetry, the first-derivative commutators by pairwise antisymmetry, and the three remaining double commutators by the associative Jacobi identity:

```math
\boxed{\sum_{\rm cyc(u,v,w)}\{DF_x[u](v,w)+[A_x(u),F_x(v,w)]\}=0.}
```

For $A=\Gamma$ acting on tangent vectors, the full covariant derivative of the two curvature direction slots includes $-F(\Gamma(u,v),w)-F(v,\Gamma(u,w))$. Their cyclic sum vanishes exactly if $\Gamma(u,v)=\Gamma(v,u)$ and $F$ is alternating. Hence $\nabla_{[\lambda}R^\rho{}_{|\sigma|\mu\nu]}=0$. Lean verifies the actual derivative of the curvature expression, differentiable cyclic Bianchi identity and torsion-free slot cancellation. It does not conflate the endomorphism-valued exterior identity with the global covariant derivative of the entire tangent tensor.

## REV.54 — Double contraction and Einstein tensor conservation

At a point choose a pseudo-orthonormal frame with diagonal weights $e_a\in\{-1,1\}$. Write $D_{uabcd}=(\nabla_uR)_{abcd}$. Metric compatibility allows the covariant derivative to commute with the trace. The full differential Bianchi identity reads

```math
D_{abjab}+D_{bjaab}+D_{jabab}=0.
```

Sum with weights $e_ae_b$. In the second term exchange the dummy indices $a,b$, and use **both** pair antisymmetries to identify it with the first; in the third term use the last-pair antisymmetry. This yields

```math
2\sum_{a,b}e_ae_bD_{abjab}=\sum_{a,b}e_ae_bD_{jabba}.
```

The first sum is $\nabla^a R_{ja}$ with the stated curvature convention, and the right is $\nabla_j R$ (where $R$ on the right denotes scalar curvature). Hence

```math
\boxed{\nabla^\mu G_{\mu\nu}=0,\qquad G_{\mu\nu}=R_{\mu\nu}-\tfrac12g_{\mu\nu}R.}
```

The Lean contraction is a genuine finite-index proof for arbitrary weights and a derivative tensor satisfying the stated symmetries and differential cyclic identity. The use of normal frames and realization of the tensor contraction in global geometry remain analytical, not an assumption that a finite array of samples proves the manifold theorem. Contracted Bianchi forces source conservation for the Einstein equation; it does not determine $\kappa$ or a matter representation.

## REV.55 — Einstein–Hilbert density and boundary variation

For an admissible smooth metric path $g(\epsilon)=g+\epsilon h+O(\epsilon^2)$ with $h_{\mu\nu}=\delta g_{\mu\nu}$ symmetric, the inverse and determinant formulas give

```math
\delta g^{\mu\nu}=-h^{\mu\nu},\qquad
\delta\sqrt{-g}=\tfrac12\sqrt{-g}\,h,\qquad h=g^{\mu\nu}h_{\mu\nu}.
```

Jacobi's determinant identity follows by multilinearity of the determinant (the cofactor expansion of its differential) and $g^{-1}=\operatorname{adj}(g)/\det g$. Differentiate metric compatibility and torsion freedom, or take the variation of the Koszul formula in a normal frame:

```math
\delta\Gamma^\rho{}_{\mu\nu}=\tfrac12g^{\rho\sigma}(\nabla_\mu h_{\nu\sigma}+\nabla_\nu h_{\mu\sigma}-\nabla_\sigma h_{\mu\nu}).
```

The curvature variation is the covariant curl of the tensor $\delta\Gamma$, since the connection products combine with its ordinary derivative. Thus $\delta R_{\mu\nu}=\nabla_\rho\delta\Gamma^\rho{}_{\nu\mu}-\nabla_\nu\delta\Gamma^\rho{}_{\rho\mu}$. Substitution yields

```math
\delta R=-R^{\mu\nu}h_{\mu\nu}
+\nabla_\mu(\nabla_\nu h^{\mu\nu}-\nabla^\mu h).
```

For $S_{\rm EH}=(2\kappa)^{-1}\int_M\sqrt{-g}(R-2\Lambda)\,d^4x$ this gives the density derivative

```math
\delta\mathcal L_{\rm EH}=
\frac{\sqrt{-g}}{2\kappa}\left[-(G^{\mu\nu}+\Lambda g^{\mu\nu})h_{\mu\nu}
+\nabla_\mu(\nabla_\nu h^{\mu\nu}-\nabla^\mu h)\right].
```

The divergence gives a normal boundary flux. REV.35 supplies the non-null smooth-boundary Dirichlet compensation $S_{\rm GHY}=\kappa^{-1}\int_{\partial M}\epsilon\sqrt{|\gamma|}K$, with $\epsilon=n^\mu n_\mu$, outward normal and the stated extrinsic curvature convention. For fixed induced metric the normal-derivative boundary term cancels; the remaining boundary variation is proportional to $\delta\gamma$. Smooth disjoint boundary components or the required corner terms are assumptions; null and corner variational problems are not covered. Lean checks the actual square-root density and product path derivatives; the determinant identity and general covariant metric-path/normal-boundary assembly are analytical. The next result is a nontrivial exact boundary witness.

## REV.56 — Arbitrary-lapse FLRW Einstein–Hilbert/GHY witness

Take a flat spatial FLRW metric on a compact comoving cell of volume one, with time endcaps, lapse $N(t)>0$ and scale $a(t)>0$; use a toroidal cell or no lateral boundary. Direct computation from its connection and curvature yields

```math
ds^2=-N^2dt^2+a^2d\mathbf x^2,\quad
R=6\left(\frac{\ddot a}{aN^2}+\frac{\dot a^2}{a^2N^2}-\frac{\dot a\dot N}{aN^3}\right),\quad
\sqrt{-g}=Na^3.
```

Multiplying by the volume factor rather than fixing the lapse prematurely gives

```math
\begin{aligned}
\frac{Na^3}{2\kappa}(R-2\Lambda)
&=\frac{d}{dt}\left(\frac{3a^2\dot a}{\kappa N}\right)+L_{\rm red},\\
L_{\rm red}&=-\frac{3a\dot a^2}{\kappa N}-\frac{\Lambda Na^3}{\kappa}.
\end{aligned}
```

The time endcaps are spacelike with outward future/past normals and $\epsilon=-1$. Their GHY term is the negative endpoint difference of $3a^2\dot a/(\kappa N)$, exactly removing the total derivative. Keeping $N$ independent in $L_{\rm red}$ gives

```math
\boxed{\partial_N L_{\rm red}=\frac{3a\dot a^2}{\kappa N^2}-\frac{\Lambda a^3}{\kappa}.}
```

It is proportional to $G_{00}-\Lambda N^2$, so the vacuum lapse stationarity is precisely $3(\dot a/(Na))^2=\Lambda$. In this model neither $N$ nor $\Lambda$ is selected microscopically. Lean verifies the actual scalar derivative, and SymPy verifies the normal, lapse, curvature, all Bianchi components, and density identities. This restricted result is not the general ADM bracket. The subsequently merged P1-ADM and P1-YM results independently establish analytic classical constraint expressions and their supported-domain closure, including nonzero matter and Gauss terms.

## REV.57 — Multidimensional action differentiation and test-function separation

Let $L(t,x)$ be a measurable parameterized density on a measure space, integrable at $t_0$. Suppose its actual parameter derivatives exist almost everywhere in a uniform neighborhood of $t_0$, are measurable as required, and satisfy $|\partial_t L(t,x)|\le b(x)$ for an integrable $b$. The dominated derivative theorem yields

```math
\frac{d}{dt}\bigg|_{t=t_0}\int L(t,x)\,d\mu
=\int \partial_t L(t_0,x)\,d\mu.
```

On a finite-dimensional real chart, if $r$ is locally integrable and continuous and the locally finite measure is positive on every nonempty open subset, the distributional fundamental lemma gives

```math
\boxed{(\forall v\in C_c^\infty,\ \int vr\,d\mu=0)\iff r=0.}
```

Indeed smooth tests first imply $r=0$ almost everywhere, then continuity and positivity on opens give pointwise equality. Lean verifies the dominated derivative, multidimensional test separation, and stationarity given the actual first variation. These are genuine statements about measurable integrals and smooth test functions, not a finite lattice quadrature. For symmetric metric variations choose each diagonal component and each symmetric off-diagonal pair independently. Once the concrete geometric density and boundary hypotheses are connected to this result, variation of the minimal matter stress term yields the analytical bulk equation

```math
\boxed{G_{\mu\nu}+\Lambda g_{\mu\nu}=\frac{8\pi G}{c^4}T_{\mu\nu}.}
```

The global action functional on Lorentz metrics and manifold boundary variation in Lean remain open. The theorem is not a microscopic prediction of the measured coupling or of entanglement equilibrium.

## REV.58 — Fresh PyR@TE reference generation

The user archive was recovered intact (SHA-256 `57a5f2dedec455ed8e217ddc343a2193ea711a02d7a4f8426d0f95ade8f7fbb0`), along with the eight-page FSG SM3RHN report (SHA-256 `4980238feba7a1c12d96a0aa6d0e9cfd59761fb2d94135904598bf543e78abf6`). Using Python 3.12, h5py 3.16.0 and the pinned dependencies, fresh SM one- and two-loop and three-sterile-neutrino two-loop exports succeeded twice. Only the vendor post-export command was changed to `true`; no generator scientific source was patched. The model is reconstructed from report sections 1–2, not the original author's model file. The SM two-loop output exactly reproduces the interrupted session's SHA-256 `a6d5e938f714fb9c628544e63b7c106918a96b6324861701c9638f19af767568`. The reconstructed SM3RHN output has a different hash than that session, and is not represented as the lost original.

Use GUT-normalized hypercharge and the loop convention $\beta_g=\sum_\ell(16\pi^2)^{-\ell}\beta_g^{(\ell)}$. For $g_1=\sqrt{5/3}g'$ the minimal SM and SM3RHN have the same exact one-loop coefficients

```math
(b_1,b_2,b_3)=(41/10,-19/6,-7).
```

With the three neutrinos gauge singlets, every pure gauge representation contribution to the one-loop difference vanishes. The two-loop difference is independently compared to the supplied report:

```math
\boxed{\begin{aligned}
\Delta\beta_{g_1}^{(2)}&=-\tfrac3{10}g_1^3\operatorname{tr}(Y_\nu^\dagger Y_\nu),\\
\Delta\beta_{g_2}^{(2)}&=-\tfrac12g_2^3\operatorname{tr}(Y_\nu^\dagger Y_\nu),\\
\Delta\beta_{g_3}^{(2)}&=0.
\end{aligned}}
```

The full two-loop pure-gauge and Yukawa-trace coefficient expressions in all three exports are checked symbolically against independently transcribed reference polynomials for the orders present. Fifteen binary64 benchmark evaluations are compared against exact rational arithmetic at the identical binary64 inputs; maximum observed error is less than 1.36 ULP. The nonzero synthetic Yukawa traces demonstrate a change in the two-loop gauge beta functions without a one-loop shift. These tests are not a new perturbative first-principles QFT derivation, a validation of every generated beta function, or an RG solution through physical thresholds. Benchmark coupling values are synthetic and their displayed digits are numerical, not experimental precision.

Source: L. Sartore and I. Schienbein, [PyR@TE 3](https://arxiv.org/abs/2007.12700), and user-supplied FSG SM3RHN report, 25 December 2026, sections 1–3.2. See the exact certificate, full report, model, generated Python and regeneration script in `computational/rev-geometry-rebuild/`.

## Reconciliation with the later causal-geometry program

The recently added [Universal Causal Geometry](../../manuscripts/spectral-universality/TFT_Universal_Causal_Geometry.tex) separates gauge-admissible states, cone consensus, chiral transport, modular equilibrium and real-time spin-two dynamics. The geometric reference identities above supply an independent test of the continuum metric/stress side of that argument. Specifically:

- Common principal symbols and gauge matching alone are not a theorem of emergent Lorentz geometry (REV.08). Cone normalization, nondegeneracy and convergence must be established independently.
- The conditional area coefficient relation $G_N=c_*^3/(4\hbar\eta)$ does not derive $\eta$ from microscopic dynamics. Conservation follows from the reconstructed geometric identity, but physical identification of the source and modular equilibrium are separate.
- P1-ADM and P1-YM provide classical constraint and flux conditions, not an entropy area law. A static entropy Hessian alone does not supply a dynamical spin-two propagator.
- The chiral transport statement requires an actual spin geometry and anomaly-consistent representation, not simply a common causal cone. It is a priority Phase I dependency.

No GCI advancement, completion of Phase I, new empirical effect or full 60-checkpoint roadmap registration is asserted. Mathematical proofs, exact witnesses, imported reference loop formulae and calibrated constants remain distinct.
