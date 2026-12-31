# Phase I supplement — Einstein–Yang–Mills Gauss and deformation algebra

This independent investigation P1-YM.01–06 extends REV.37–39 and the merged P1-ADM.01–05. It preserves the provisional identifiers and does not replace the earlier chart/Bianchi or PyR@TE work. The newly supplied repository notes [Gauss's Law](Gauss%27s%20Law.pdf) and [Geometry from Gauge-Invariant Quantum Information](TFT_Gauge_Modular_Gravity.pdf) distinguish boundary matching from the independent hypotheses required for modular gravity. Here the reference theory is classical Einstein–Yang–Mills, not the TFT microscopic Hamiltonian. No modular equilibrium, entropy area law, continuum emergence or Newton constant is derived.

Assume a smooth Lorentzian metric of signature $(-+++)$, a spacelike foliation, positive lapse, spatial Riemannian metric $h_{ij}$, $s=\sqrt{\det h}$, and a compact gauge group with invariant positive Lie-algebra inner product $\langle\cdot,\cdot\rangle$. Use a smooth connection on a fixed principal bundle; local formulas glue for adjoint tensors. The canonical formulas for ordinary spatial generators use a chosen local trivialization (or global trivial bundle for the displayed ordinary Lie derivatives). Work on closed slices with smooth fixed smearings or compactly supported fields/variations in the relevant chart. General bundle automorphisms, boundaries and differentiability require explicitly stated domains. Coupling $g>0$, $\kappa=8\pi G$, and cosmological constant are reference parameters in natural units; do not insert them into TFT as derived quantities.

## P1-YM.01 — Action, Legendre transform and Gauss law

Take $F_{\mu\nu}=\partial_\mu A_\nu-\partial_\nu A_\mu+[A_\mu,A_\nu]$, $D_\mu Z=\partial_\mu Z+[A_\mu,Z]$ and the action

```math
S_{\rm YM}=-\frac{1}{4g^2}\int_M\sqrt{-\det g_{\mu\nu}}\,
 \langle F_{\mu\nu},F^{\mu\nu}\rangle\,d^4x .
\tag{P1-YM.01a}
```

The coupling is outside the curvature convention. Put $n=N^{-1}(\partial_t-X^i\partial_i)$ and $f_i=n^\mu F_{\mu i}$. In the ADM inverse metric $F^2=F_{ij}F^{ij}-2h^{ij}\langle f_i,f_j\rangle$ with the color pairing implicit in the first term. Since $F_{0i}=\dot A_i-D_i A_0$, one has $\dot A_i=Nf_i+X^jF_{ji}+D_iA_0$. The canonical momentum density is $E^i=s h^{ij}f_j/g^2$; $A_0$ has no velocity and its conjugate momentum is zero. Inverting $f_i=g^2h_{ij}E^j/s$ and subtracting the action density from $\langle E^i,\dot A_i\rangle$ gives

```math
\begin{aligned}
H_m[N]&=\int N\mathcal H_m\,d^3x,\
\mathcal H_m&=\frac{g^2}{2s}h_{ij}\langle E^i,E^j\rangle
 +\frac{s}{4g^2}\langle F_{ij},F^{ij}\rangle,\\
C_m[X]&=\int X^i\langle E^j,F_{ij}\rangle\,d^3x,\\
G[\lambda]&=\int\langle\lambda,D_i E^i\rangle\,d^3x .
\end{aligned}
\tag{P1-YM.01b}
```

In $D_iE^i=\partial_iE^i+[A_i,E^i]$, the spatial density weight eliminates the ordinary Christoffel divergence term. Invariance of the inner product yields $\int\langle E^i,D_i A_0\rangle=-G[A_0]$ plus a boundary flux. The canonical Hamiltonian with no boundary is $H_m[N]+C_m[X]-G[A_0]$. Independent $A_0$ variation enforces $D_iE^i=0$ (no charged matter). Adding gravity replaces $H_m,C_m$ by total generators, but does not alter the pure Yang–Mills Gauss law. Charged matter would add its algebra-valued charge density.

## P1-YM.02 — Actual functional variations and gauge algebra

Use $\{U,V\}=\int(\langle U_A,V_E\rangle-\langle U_E,V_A\rangle)$ plus the usual metric pair. For fixed $\lambda$, the Gauss variation is

```math
\begin{aligned}
\delta G[\lambda]
={}&\int\big(\langle[E^i,\lambda],\delta A_i\rangle
 -\langle D_i\lambda,\delta E^i\rangle\big)d^3x\\
&+\int_{\partial\Sigma}\langle\lambda,\delta E^i\rangle d\Sigma_i .
\end{aligned}
\tag{P1-YM.02a}
```

Here $d\Sigma_i$ is the outward coordinate surface element for a vector density, independent of the metric. Thus $\{A_i,G[\lambda]\}=-D_i\lambda$ and $\{E^i,G[\lambda]\}=[\lambda,E^i]$ on the differentiable bulk domain. Vary $F_{ij}$: $\delta F_{ij}=D_i\delta A_j-D_j\delta A_i$. The commutator of two covariant derivatives is $[D_i,D_j]Z=[F_{ij},Z]$, which follows by expanding the product rule and Jacobi identity. Consequently the gauge variation is $\delta_\lambda F_{ij}=[\lambda,F_{ij}]$; the variation of $D_i E^i$ is $[\lambda,D_iE^i]$. Invariant pairing gives

```math
\boxed{\{G[\lambda],G[\mu]\}=G[[\lambda,\mu]],\qquad
\{G[\lambda],H_m[N]\}=\{G[\lambda],C_m[X]\}=0.}
\tag{P1-YM.02b}
```

No equations of motion are needed for these identities. They are for fixed smearings; when a smearing is field-dependent its variation contributes to the Poisson bracket. The Lean kernels establish associative commutator Jacobi, the infinitesimal curvature cancellation, smooth local product derivatives and SU(2) invariant pairing. They do not encode the full infinite-dimensional functional derivatives.

## P1-YM.03 — Ordinary versus covariant spatial deformation

For a fixed vector field $X$, define $D_m[X]=\int\langle E^i,\mathcal L_XA_i\rangle$. The connection identity follows by expanding $X^j F_{ji}+D_i(X^j A_j)=X^j\partial_jA_i+(\partial_i X^j)A_j$: the connection commutators cancel exactly. Thus

```math
\mathcal L_X A=i_X F+D(X^i A_i),\qquad
\boxed{D_m[X]=C_m[X]-G[X^iA_i].}
\tag{P1-YM.03a}
```

The equality assumes the integrated boundary term vanishes. $D_m$ produces the ordinary Lie derivative on $A_i$ and the contravariant weight-one $E^i$, via integration by parts. It is not gauge invariant off the Gauss surface. $C_m$ instead gives $\{A_i,C_m[X]\}=X^jF_{ji}$ and $\{E^j,C_m[X]\}=D_i(X^iE^j-X^jE^i)$. To obtain the latter, vary $C_m$ in $A$: antisymmetry yields $\int\langle X^iE^j-X^jE^i,D_i\delta A_j\rangle$, then integrate by parts.

For total gravity and gauge generators, set $D=D_g+D_m$, $C=D_g+C_m=D+G[\alpha_X]$ with $\alpha_X=X^iA_i$, and $H=H_g+H_m$. $D$ transforms all canonical fields by ordinary spatial Lie derivatives. In particular, $\{D[X],G[\lambda]\}=G[\mathcal L_X\lambda]$, $\{D[X],D[Y]\}=D[[X,Y]]$ and $\{D[X],H[N]\}=H[\mathcal L_XN]$: the latter two follow from the Lie-derivative commutator and scalar-density transformation respectively, integrating by parts with support. The covariant generator has $\{G[\lambda],C[X]\}=0$. The two types generate the same transformation on gauge-invariant observables after imposing Gauss, but are inequivalent as off-shell phase-space functions.

## P1-YM.04 — Normal-normal bracket and gravitational backreaction

At fixed metric the Hamiltonian derivatives follow from the inverse Legendre relation and the covariant curl variation:

```math
\begin{aligned}
\frac{\delta H_m[N]}{\delta E^j}&=\frac{Ng^2}{s} h_{ji}E^i,\\
\frac{\delta H_m[N]}{\delta A_j}&=-D_i\left(\frac{Ns}{g^2}F^{ij}\right).
\end{aligned}
\tag{P1-YM.04a}
```

Integration by parts requires no surface variation or appropriate surface compensation. Substitute into the normal bracket, and expand the derivative of both lapse-weighted curvatures. Terms with $NM$ cancel by antisymmetry; the remaining terms give

```math
\begin{aligned}
\{H_m[N],H_m[M]\}_m
&=\int (N\partial_i M-M\partial_iN)
 h_{jk}\langle E^k,F^{ij}\rangle\,d^3x\\
&= C_m[W],\
W^i&=h^{ij}(N\partial_jM-M\partial_jN).
\end{aligned}
\tag{P1-YM.04b}
```

The metric derivative at fixed canonical $A,E$ is $N Q^{ij}$, where $\mathcal E$ and $\mathcal B$ denote the separate electric and magnetic densities in P1-YM.01b:

```math
Q^{ij}=\frac{g^2}{2s}\langle E^i,E^j\rangle
+\frac{h^{ij}}2(-\mathcal E+\mathcal B)
-\frac{s}{2g^2}\langle F^i{}_k,F^{jk}\rangle .
\tag{P1-YM.04c}
```

This follows by differentiating $s$ and both inverse spatial metrics in the magnetic term. No metric derivatives occur. In the gravitational variation, $\delta H_g[N]/\delta\pi^{ij}=NP_{ij}$ with $P_{ij}=4\kappa(\pi_{ij}-h_{ij}\pi/2)/s$. Thus the mixed gravity–matter contribution is $\int(-NP_{ij}MQ^{ij}+NQ^{ij}MP_{ij})=0$ without imposing constraints. Combining with REV.39 gives $\{H[N],H[M]\}=C[W]$, not generally $D[W]$ off shell.

Independently, covariant metric variation of the spacetime action gives

```math
T_{\mu\nu}=g^{-2}\left(\langle F_{\mu\rho},F_\nu{}^\rho\rangle
-\tfrac14g_{\mu\nu}\langle F_{\rho\sigma},F^{\rho\sigma}\rangle\right).
\tag{P1-YM.04d}
```

Using $f_i=n^\mu F_{\mu i}$ gives $sT_{nn}=\mathcal E+\mathcal B$, $sT_{ni}=\langle E^j,F_{ij}\rangle$, and $Q^{ij}=-sT^{ij}_{\rm spatial}/2$. These relations use the same action and canonical field map, not independently inserted gravitational couplings. The trace vanishes classically in four dimensions; the quantum trace anomaly is not included here. Lapse and shift variation imposes the Einstein–Yang–Mills normal and tangential constraints:
$R^{(3)}+K^2-K_{ij}K^{ij}=2\Lambda+2\kappa T_{nn}$ and
$D_j K^j{}_i-D_iK=\kappa T_{ni}$, with spatial Levi-Civita derivative on geometric indices. Full Einstein equations follow from REV.34 with this variational stress tensor, not from Gauss law alone.

## P1-YM.05 — Off-shell curvature correction and coupled algebra

Field-dependent smearing is the decisive distinction. Denote $F(X,Y)=X^iY^jF_{ij}$ and $\alpha_X=X^iA_i$. Expanding $C[X]=D[X]+G[\alpha_X]$ in the Poisson bracket yields two cross terms, each $G[\alpha_{[X,Y]}]$. For example $\{D[X],G[\alpha_Y]\}=G[\mathcal L_X\alpha_Y-i_Y\mathcal L_XA]=G[\alpha_{[X,Y]}]$. The field-dependent Gauss–Gauss bracket has smearing
$[\alpha_X,\alpha_Y]-i_X D\alpha_Y+i_Y D\alpha_X
=-X(\alpha_Y)+Y(\alpha_X)-[\alpha_X,\alpha_Y]$.
The curvature definition implies $F(X,Y)=X(\alpha_Y)-Y(\alpha_X)-\alpha_{[X,Y]}+[\alpha_X,\alpha_Y]$. Hence the extra Gauss term is negative in the chosen convention $G=+\int\lambda D_iE^i$. Similarly, $\{G[\alpha_X],H[N]\}=G[X^i\{A_i,H[N]\}]=G[Ng^2 X^i h_{ij}E^j/s]$. The bracket of fixed gauge smearing with $H$ is zero. Together,

```math
\boxed{\begin{aligned}
\{C[X],C[Y]\}&=C[[X,Y]]-G[F(X,Y)],\\
\{C[X],H[N]\}&=H[\mathcal L_XN]+G[Ng^2X^ih_{ij}E^j/s],\\
\{H[N],H[M]\}&=C[W],\\
\{G[\lambda],C[X]\}&=\{G[\lambda],H[N]\}=0,\\
\{G[\lambda],G[\mu]\}&=G[[\lambda,\mu]].
\end{aligned}}
\tag{P1-YM.05}
```

The Gauss terms cannot be dropped before restriction to the constraint surface: the covariant deformation algebra is not the ordinary spatial Lie algebra off shell. The exact SU(2) controls integrate polynomial fields on a cube with non-diagonal positive metric, smearings vanishing on every face, and nonzero Gauss, curvature and bracket contractions. They independently evaluate both sides from canonical derivatives, including the metric contribution in the mixed shift–lapse bracket. These are explicit matter-sector witnesses, including metric variation, not a replay of the full gravitational Hamiltonian on a spatial boundary or general manifold formalization. The classical analytical algebra is first-class on the stipulated smooth differentiable domain; at a regular independent constraint point the local configuration count is two gravitational plus $2\dim G$ gauge degrees, excluding singular/global modes. The quantum constraint anomaly and continuum realization are separate.

## P1-YM.06 — Regional flux and differentiability

For a subregion, the surface variation in P1-YM.02a shows that Gauss generators require boundary conditions or a differentiable surface term. If the smearing is fixed and the electric flux varies freely, the improved generator $\widetilde G[\lambda]=G[\lambda]-\int_{\partial\Sigma}\langle\lambda,E^i\rangle d\Sigma_i$ has the displayed bulk derivative; on $G=0$ its value is a surface charge rather than necessarily zero. Whether boundary transformations are gauge redundancies or physical symmetries depends on the chosen boundary data and phase space. The magnetic variation of $H$ adds the surface term $\int (Ns/g^2)\langle F^{ij},\delta A_j\rangle d\Sigma_i$. The covariant shift adds $\int\langle X^iE^j-X^jE^i,\delta A_j\rangle d\Sigma_i$. These terms do not establish the full boundary charge algebra; they give its differentiability obligations. Gravitational surface terms from P1-ADM remain necessary as appropriate.

If $D_iE^i=0$, then for arbitrary adjoint smearing $\lambda$ the invariant integration identity is
$\int_{\partial\Sigma}\langle\lambda,E^i\rangle d\Sigma_i
=\int_\Sigma\langle D_i\lambda,E^i\rangle d^3x$.
A covariantly constant $\lambda$ makes the right side zero; such smearings need not span the Lie algebra on a nonflat connection. Thus arbitrary non-Abelian flux components at separated points cannot be simply summed without parallel transport. This is aligned with the new TFT gauge-modular note: representation matching across a regulated cut is not by itself a proof of nonzero entanglement, area scaling or modular equilibrium. The continuum canonical constraint also does not specify the microscopic regional algebra. The supplied notes remain unchanged, and their conditional entanglement hypotheses remain independent.

## Scope

P1-YM.01–06 establish a classical reference interface from a specified Yang–Mills action, including structure functions and gauge terms independent of empirical coefficient fitting. The Lean declarations are local derivative, curvature-jet, algebra and finite SU(2) pairing kernels. The exact computational tests are independent concrete three-dimensional witnesses. Neither is a kernel proof of the general infinite-dimensional Poisson algebra, global bundle formalization, quantum anomalies or microscopic spectral derivation. Phase I remains open. No GCI advancement or master roadmap registration.
