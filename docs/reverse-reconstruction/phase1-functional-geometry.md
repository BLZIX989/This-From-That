# TFT-REV-001–004 — Phase I functional and geometric extension

December 2026. Continuation of REV.01–40, not a new microscopic action.
The reference theories remain independent of TFT's microscopic model. Throughout, an exact result means a mathematical implication of stated hypotheses; it does not mean that the hypotheses or physical parameter inputs have been derived.

## REV.41 — Fréchet variation of a quadratic action

Let $E$ be a real inner-product space, and $K:E\to E$ a bounded linear self-adjoint map. Define $S(x)=\langle x,Kx\rangle/2$. Direct expansion gives

```math
S(x+h)-S(x)-\langle Kx,h\rangle
=\tfrac12\langle h,Kh\rangle,\qquad
|\langle h,Kh\rangle|\le\|K\|\|h\|^2.
```

Dividing the residual by $\|h\|$ proves the Fréchet derivative, not merely a directional derivative:

```math
\boxed{DS[x](h)=\langle Kx,h\rangle,\qquad DS[x]=0\iff Kx=0.}
```

For necessity evaluate the zero functional at $h=Kx$. The Hessian is the bounded bilinear form induced by $K$. The Lean theorems use the actual continuous-linear-map derivative on an arbitrary real inner-product space; they do not prove differentiability of an unbounded kinetic operator without its domains.

## REV.42 — Integrated action and first variation

For continuous profiles on a compact interval and a real constant $w$, let

```math
S[q,p]=\int_a^b\frac{p^2-wq^2}{2}\,dt.
```

For variations $h,k$ and real parameter $\epsilon$, expand the integrand and use linearity of the interval integral:

```math
\begin{aligned}
S[q+\epsilon h,p+\epsilon k]&=S[q,p]+\epsilon J+\epsilon^2S[h,k],\\
J&=\int_a^b(pk-wqh)\,dt.
\end{aligned}
```

The remainder is an exact polynomial, so the actual parameter derivative at zero is $J$. This is proved in Lean for arbitrary continuous real profiles, using the Mathlib interval integral; the exact computational certificate independently uses polynomial profiles. No coercivity or quantum assertion follows.

## REV.43 — Integration by parts and actual path stationarity

Assume $p=q'$ and $k=h'$, with continuous $q,p,p',h,h'$ and derivatives on the integration interval. Integration by parts gives

```math
\boxed{\delta S=[q'h]_a^b-\int_a^b(q''+wq)h\,dt.}
```

When $h(a)=h(b)=0$, any solution of $q''+wq=0$ makes the first variation vanish. Lean verifies the integration by parts, the sufficiency implication and the derivative of the action evaluated on the *actual differentiated path* $q+\epsilon h$. In the analytical converse for all smooth compactly supported $h$ in an interval with $a<b$, continuity and a nonnegative bump supported where a nonzero residual has one sign contradict the vanishing integral. This converse is not yet kernel-formalized here. Multi-dimensional test-function spaces, boundaries, and distributional field equations require separate results.

The same analytical pattern defines the field variation for $\mathcal L(\phi,\partial\phi)$ on a flat domain, with compact support away from the boundary:

```math
\delta S=\int d^4x\,
\left(\frac{\partial\mathcal L}{\partial\phi}
-\partial_\mu\frac{\partial\mathcal L}{\partial(\partial_\mu\phi)}\right)\delta\phi .
```

This continuum generalization is analytical only; the one-dimensional certificate is not its formal proof.

## REV.44 — Actual mixed derivatives and local Abelian gauge curvature

For a $C^2$ scalar or normed-vector-valued function $f$ on a real normed space, Mathlib's symmetry of the second Fréchet derivative gives $D^2 f(x)[u,v]=D^2 f(x)[v,u]$. For a differentiable local one-form $A$, define

```math
(dA)_x(u,v)=DA(x)[u](v)-DA(x)[v](u).
```

Replacing $A$ by $A+D\lambda$ changes curvature by the difference of mixed derivatives of $\lambda$; hence $d(A+D\lambda)=dA$. Lean uses actual Fréchet differentiation, not an assumed equality of symbols. This supplies the local gauge identity underlying Maxwell propagation; the global exterior derivative, cohomology and Maxwell action on arbitrary bundles remain separate obligations.

## REV.45 — Non-Abelian local covariant derivative

Let $R$ be a real normed algebra, $A$ a differentiable one-form valued in $R$, and $\psi$ a $C^2$ $R$-valued field. Normalize the connection so that $\nabla_u\psi=D\psi[u]+A(u)\psi$. Use constant chart vectors $u,v$. Expanding with the product rule gives

```math
\begin{aligned}
\relax[\nabla_u,\nabla_v]\psi
&=\{DA[u](v)-DA[v](u)\\
&\quad +A(u)A(v)-A(v)A(u)\}\psi,\\
F(u,v)&=(dA)(u,v)+[A(u),A(v)].
\end{aligned}
```

Terms with one derivative of $\psi$ cancel, and the two-derivative terms cancel by REV.44. This is kernel-checked using actual differentiable functions into a potentially noncommutative algebra. The convention absorbs the representation and gauge coupling into $A$; no physical coupling is inferred. It is not a formal construction of the SM principal bundle or spinor module. In arbitrary frames the curvature definition also subtracts $\nabla_{[u,v]}$.

## REV.46 — Differentiating inverse fields and the volume factor

For a differentiable field $g$ of invertible elements of a real normed algebra with the geometric-series inverse theorem, the inverse derivative is

```math
\boxed{D(g^{-1})[h]=-g^{-1}(Dg[h])g^{-1}.}
```

The algebraic identity follows by differentiating $gg^{-1}=1$; actual inverse differentiability and composition are kernel-checked. In a nondegenerate finite matrix chart this gives the inverse metric variation. For determinant, multilinearity yields $D\det(g)[h]=\det(g)\operatorname{tr}(g^{-1}h)$, and on a Lorentzian chart with $\det g<0$, the scalar chain rule gives

```math
\delta\sqrt{-\det g}=\tfrac12\sqrt{-\det g}\,g^{\mu\nu}\delta g_{\mu\nu}
=-\tfrac12\sqrt{-\det g}\,g_{\mu\nu}\delta g^{\mu\nu}.
```

The determinant and volume identities are analytical here; finite symbolic controls for inverses and determinants are separate from the Lean inverse theorem. The global density, orientation and volume functional have not been constructed.

## REV.47 — Local metric connection and curvature

For a differentiable field of symmetric continuous bilinear forms $g$, set $B(u,v,w)=Dg[u](v,w)$ in constant chart directions. Differentiating symmetry proves $B(u,v,w)=B(u,w,v)$. Metric compatibility and torsion-freeness respectively require $C(u,v,w)+C(u,w,v)=B(u,v,w)$ and $C(u,v,w)=C(v,u,w)$ for the lowered connection coefficients. Adding the first identity with its two cyclic permutations and subtracting the third yields

```math
\boxed{C(u,v,w)=\tfrac12\{B(u,v,w)+B(v,u,w)-B(w,u,v)\}.}
```

Lean proves that this formula satisfies both identities and is unique. Nondegeneracy makes raising the last covector index unique if a solution exists; finite-dimensional nondegenerate linear algebra supplies existence analytically. This is the coordinate Koszul formula, not yet a global tangent-bundle connection construction.

For a differentiable symmetric connection field $\Gamma$, in constant chart directions,

```math
\begin{aligned}
R(u,v)w={}&D\Gamma[u](v,w)-D\Gamma[v](u,w)\\
&+\Gamma(u,\Gamma(v,w))-\Gamma(v,\Gamma(u,w)),\\
R(u,v)w+R(v,w)u+R(w,u)v={}&0 .
\end{aligned}
```

The cyclic first Bianchi identity follows by cancelling the derivative and quadratic terms using symmetry (including the differentiated symmetry); it is proved with actual Fréchet derivative in Lean. This is stronger than a collection of matrix witnesses but does not certify global metric connection existence, curvature pair symmetry, the second Bianchi identity or the contracted Bianchi identity for general Lorentz manifolds.

Independent exact four-dimensional controls: the nondegenerate Rindler chart $g=\operatorname{diag}(-(1+x)^2,1,1,1)$ for $x\ne-1$ has zero curvature; $g=\operatorname{diag}(-e^{2x},1,1,1)$ has nonzero Riemann tensor and scalar curvature $R=-2$ in the reference convention. Both pass all component metric compatibility, torsion, first Bianchi and contracted Bianchi checks. These controls demonstrate that connection coefficients alone are not a curvature invariant.

## REV.48 — Smooth-manifold shift algebra

For smooth-enough tangent vector fields $U,V,W$ on a manifold (the source specifies the model with corners, regularity and complete model space), the geometric Lie bracket satisfies

```math
[U,[V,W]]=[[U,V],W]+[V,[U,W]].
```

This uses the actual Mathlib manifold bracket and its Leibniz/Jacobi theorem, not a finite Lie-algebra surrogate. In charts it represents the algebra of shifts; the ADM constraint-functional Poisson bracket, the field-dependent inverse-metric structure function and boundary differentiability still require formal construction. It would be circular to assume the desired Hamiltonian bracket as a hypothesis and report its verification.

## REV.49 — Physical reference inventory and numerical certification

The archived PyR@TE SM model independently specifies three families of $Q_L$, $u_R$, $d_R$, $L_L$, $e_R$ and one complex Higgs doublet under $SU(3)_c\times SU(2)_L\times U(1)_Y$. It includes GUT-normalized hypercharge $g_1=\sqrt{5/3}\,g'$. This is imported reference content, not a derivation of the gauge group or generation number. The standard one-loop formula for Weyl fermions and complex scalars is

```math
b_a=-\tfrac{11}{3}C_2(G_a)
+\tfrac23\sum_f T_a(R_f)+\tfrac13\sum_s T_a(R_s).
```

With spectator multiplicities, the normalized fermionic sums are $(6,6,6)$; the scalar sums are $(3/10,1/2,0)$; and the adjoint Casimirs are $(0,2,3)$. Inserting them gives

```math
(b_1,b_2,b_3)=\left(\tfrac{41}{10},-\tfrac{19}{6},-7\right),\qquad
\beta_{g_a}^{(1)}=\frac{b_ag_a^3}{16\pi^2}.
```

The index formula is imported established perturbative physics; deriving it with regularization, counterterms and loop integrals belongs to Phase II. The arithmetic is kernel-checked. The exact script reads the user's existing root archive `pyrate-master.zip`, checks its SHA-256, validates the model and extracts the three gauge functions from the archived generated Python export. The six one-/two-loop coefficient evaluations are executed in binary64 and independently in exact rational arithmetic at identical binary64 inputs; every observed error is at most eight ulps (maximum less than 1.36 ulps on the recorded inputs). The exact decimal benchmark inputs are separately evaluated as rationals. Generated functions omit the loop denominators; these numbers are coefficient evaluations, not evolved couplings or measured inputs. This is a finite numerical certificate, not a universal floating-point error theorem. Fresh generation was attempted but blocked by unavailable `h5py`; only the archived output is replayed.

For the tree-level relation of REV.30 use the independently measured Fermi constant (PDG 2024 electroweak review) $G_F=1.1663788(6)\times10^{-5}\,\mathrm{GeV}^{-2}$. Then

```math
v=(\sqrt2 G_F)^{-1/2},\qquad 2 G_F^2 v^4=1.
```

Treating the printed central value as an exact rational, the positive root lies within

```math
\begin{aligned}
246.219640239262063459&\le v/\mathrm{GeV}\\
&<246.219640239262063460 .
\end{aligned}
```

The polynomial inequalities at these rational endpoints are kernel-checked; positivity and monotonicity of the fourth power justify the enclosure. Varying the measured input by its quoted standard uncertainty yields the conditional enclosing interval $[246.219576910038681116,\,246.219703568534311852]$ GeV. The latter is not a guaranteed confidence bound; the extra digits of the central calculation do not represent physical measurement accuracy. Tree matching is not a radiatively corrected scheme-independent determination of the Higgs vacuum expectation value.

References: [PDG 2024 electroweak review](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-standard-model.pdf); [PyR@TE 3, arXiv:2007.12700](https://arxiv.org/abs/2007.12700). For preexisting field conventions and reference vertices see REV.01–40.

## Verification boundary

The new source contains actual functional and manifold-level mathematics alongside exact arithmetic. The source-bound kernel report and exact benchmark JSON specify the scope; the separate closure register enumerates remaining acceptance gates. No new microscopic interaction, GCI milestone, or physical parameter determination is claimed.
