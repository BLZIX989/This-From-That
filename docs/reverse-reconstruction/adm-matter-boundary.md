# Phase I supplement — Einstein–scalar ADM closure and boundary differentiability

This independent supplement extends REV.37–39, which established the vacuum ADM bracket under explicit support conditions. The labels P1-ADM.01–05 are provisional, supplemental proof identifiers, not new REV checkpoint numbers; the unpushed chart-transition, differential Bianchi, multidimensional test-separation and PyR@TE regeneration work of another session is not reconstructed or credited here. Base is merged PR 35, commit a0f79cabfaba653869f3c3dc55a714cdaf7a5b10. The attached PyR@TE archive matches the already registered SHA-256; fresh generation is deliberately not duplicated. No inference of microscopic emergence, Phase I closure or new GCI status follows.

## P1-ADM.01 — Canonical scalar matter and gravitational stress

Let a smooth time-oriented Lorentzian spacetime have signature $(-+++)$ and a spacelike foliation with positive lapse $N$, shift $X^i$, positive spatial metric $h_{ij}$ and $s=\sqrt{\det h}$. Use natural units and $\kappa=8\pi G$, the curvature conventions of REV.31–40 and the reference minimally coupled real scalar action with smooth potential $V$:

```math
S_m=-\int_M\sqrt{-g}\left(\tfrac12g^{\mu\nu}\partial_\mu\phi\partial_\nu\phi+V(\phi)\right)d^4x.
\tag{P1-ADM.01a}
```

Assume closed spatial slices or smooth compactly supported variations and smearings until P1-ADM.05, where a spatial boundary is treated explicitly. The metric block inverse follows by multiplying the block matrices, with $g^{00}=-N^{-2}$, $g^{0i}=X^i/N^2$, $g^{ij}=h^{ij}-X^iX^j/N^2$ and $\sqrt{-g}=Ns$. Consequently $u=n^\mu\partial_\mu\phi=(\dot\phi-X^i\partial_i\phi)/N$ and $g^{\mu\nu}\partial_\mu\phi\partial_\nu\phi=-u^2+h^{ij}\phi_i\phi_j$ where $\phi_i=\partial_i\phi$. The Lagrangian density becomes $Ns(u^2/2-h^{ij}\phi_i\phi_j/2-V)$. Differentiating in $\dot\phi$ yields the weight-one density $p=su$. The momentum relation is invertible for positive $s,N$. Substitute $\dot\phi=Np/s+X^i\phi_i$ into $p\dot\phi-\mathcal L_m$:

```math
\boxed{\begin{aligned}
H_m[N]&=\int_\Sigma N\left(\frac{p^2}{2s}
 +\frac{s}{2}h^{ij}\phi_i\phi_j+sV(\phi)\right)d^3x,\\
D_m[X]&=\int_\Sigma pX^i\phi_i\,d^3x.
\end{aligned}}
\tag{P1-ADM.01b}
```

Independent inverse-metric variation of the action, with $\delta\sqrt{-g}=-\sqrt{-g}g_{\mu\nu}\delta g^{\mu\nu}/2$, gives $T_{\mu\nu}=\partial_\mu\phi\partial_\nu\phi-g_{\mu\nu}(g^{\rho\sigma}\partial_\rho\phi\partial_\sigma\phi/2+V)$. Project along $n$ and spatial tangent $e_i$ to obtain $T_{nn}=u^2/2+h^{ij}\phi_i\phi_j/2+V$ and $T_{ni}=u\phi_i$. Thus $\mathcal H_m=sT_{nn}$ and $\mathcal D_{m,i}=sT_{ni}$. These relations are derived from one specified matter action, not inserted separately. With the conventions of REV.37 the total constraints yield $R^{(3)}+K^2-K_{ij}K^{ij}=2\Lambda+2\kappa T_{nn}$ and $D_jK^j{}_i-D_iK=\kappa T_{ni}$ on constraint solutions. The scalar mass and potential are reference inputs, not microscopic outputs.

## P1-ADM.02 — Functional derivatives with the boundary trace retained

Keep the lapse and canonical metric fixed for the matter variation. Write $\delta\phi=\eta$, $\delta p=r$, $\delta h_{ij}=k_{ij}$, and $k=h^{ij}k_{ij}$. Differentiate the integrand using $\delta s=sk/2$ and $\delta h^{ij}=-h^{ia}h^{jb}k_{ab}$. With $\phi^i=h^{ij}\phi_j$, integration by parts of the gradient term gives

```math
\begin{aligned}
\delta H_m[N]={}&\int_\Sigma\left[
  \frac{Np}{s}r+\{NsV'(\phi)-\partial_i(Ns\phi^i)\}\eta
  +N Q^{ij}k_{ij}\right]d^3x\\
&+\int_{\partial\Sigma}N\sqrt{\sigma}\,\nu_i\phi^i\eta\,d^2y,\\
Q^{ij}={}&-\frac{p^2}{4s}h^{ij}
 +\frac{s}{4}h^{ij}\phi^a\phi_a
 -\frac{s}{2}\phi^i\phi^j+\frac{s}{2}h^{ij}V .
\end{aligned}
\tag{P1-ADM.02}
```

Here $\nu$ is the outward spatial unit normal and $\sigma$ the determinant of the induced two-metric. For compact $\Sigma$ and smooth data, differentiation of a smooth one-parameter variation follows from uniform control on the integrands (work in sufficiently high $C^k$ norms). The equality specifies the ordinary bulk variational derivatives only if the last term vanishes or is cancelled by a differentiable surface functional. The $p$ and metric derivatives are ultralocal in the lapse; in particular the minimally coupled scalar Hamiltonian contains no spatial derivatives of the metric.

The kernel-checked companion is deliberately stated on actual interval field profiles, rather than pretending that Mathlib currently supplies the entire ADM symplectic phase space. For continuous weights $A,B,C$ and smooth fields $q,p$, define

```math
H[q,p]=\tfrac12\int_a^b(Ap^2+B(q')^2+Cq^2)\,dx.
```

For actual affine path variations $q+t\eta,p+tr$, the exact quadratic expansion gives the derivative at $t=0$. Integrating by parts with $(Bq')'=F$ proves $\delta H=\int(Apr+(Cq-F)\eta)+[Bq'\eta]_a^b$. This is the polynomial-potential, weighted interval restriction of the preceding formula; the unrestricted smooth-potential three-dimensional statement is analytical.

## P1-ADM.03 — Off-shell matter and mixed normal brackets

Use the canonical convention $\{F,G\}_m=\int(\delta F/\delta\phi\,\delta G/\delta p-\delta F/\delta p\,\delta G/\delta\phi)$. Fix the spatial metric in this matter bracket. Substitute P1-ADM.02 with the surface term absent. The potential cancels without using the equations of motion. Applying the product rule to the remaining divergence yields

```math
\begin{aligned}
\{H_m[N],H_m[M]\}_m
&=\int_\Sigma\frac{p}{s}\left[
 N\partial_i(Ms\phi^i)-M\partial_i(Ns\phi^i)\right]d^3x\\
&=\int_\Sigma p\phi_i h^{ij}(N\partial_j M-M\partial_j N)d^3x\\
&=D_m[h^{-1}(N\,dM-M\,dN)].
\end{aligned}
\tag{P1-ADM.03a}
```

In particular neither a flat metric nor a constant lapse is needed. The local and integrated one-dimensional flux cancellation is kernel-checked using the actual derivative of a product of field profiles. The exact three-dimensional certificate uses the non-diagonal positive metric $h_{11}=1+x^2,h_{12}=h_{21}=x,h_{22}=h_{33}=1$ with unit determinant, $\phi=x^2+yz+xy+z$, $p=1+x-y+z^2$, $N=x(1-x)y(1-y)z(1-z)$ and $M=N(1+x+2y+z)$ on the unit cube. Both lapses vanish on every face. Independent calculation of the two integrated sides gives the nonzero exact witness $529/3175200$, without imposing a constraint or using a fitted parameter.

The full bracket also contains a gravitational canonical part. Let $H_g$ be REV.37 and write $\delta H_g[N]/\delta\pi^{ij}=N P_{ij}$ with $P_{ij}=4\kappa(\pi_{ij}-\frac12\pi h_{ij})/s$. Since $H_m$ is independent of $\pi$, the mixed contribution to the antisymmetrized pair is

```math
\{H_g[N],H_m[M]\}_g+\{H_m[N],H_g[M]\}_g
=\int_\Sigma(-NP_{ij}MQ^{ij}+NQ^{ij}MP_{ij})d^3x=0.
\tag{P1-ADM.03b}
```

This is an off-shell cancellation and does not follow from matching light cones alone. A nonminimal curvature coupling can introduce metric derivative terms and scalar–metric kinetic mixing; the argument must not be transferred to such a theory without a new Legendre transform.

## P1-ADM.04 — Total generators and closure

With the same canonical bracket on both metric and scalar pairs, define $D[X]=D_g[X]+D_m[X]$, $H[N]=H_g[N]+H_m[N]$. The scalar shift variation is $\delta D_m[X]=\int X^i\phi_i\,\delta p-\partial_i(pX^i)\delta\phi$ up to the surface term. Hamiltonian flow yields $\{\phi,D_m[X]\}=X^i\phi_i$ and $\{p,D_m[X]\}=\partial_i(pX^i)$, the correct Lie derivative of a weight-one density.

For the scalar shift bracket, integrate by parts once, using vanishing surface terms: $\{D_m[X],D_m[Y]\}_m=\int p[X,Y]^i\phi_i$. The mixed shift–shift brackets vanish because the matter shift is independent of the metric pair and the gravitational shift independent of the matter pair. For the shift–lapse bracket, note that $\mathcal H_m$ is a scalar density under the simultaneous transformation of metric, scalar and scalar momentum. The metric portion of $D_g$ must be included: transforming the scalar fields while leaving $h$ fixed would not establish covariance. Diffeomorphism variation of the integrand at fixed lapse gives $\int N\partial_i(X^i\mathcal H_m)=-\int (\mathcal L_XN)\mathcal H_m$. With the stated Poisson order this yields $\{D[X],H_m[N]\}=H_m[\mathcal L_XN]$. Combine with REV.39 and P1-ADM.03:

```math
\boxed{\begin{aligned}
\{D[X],D[Y]\}&=D[[X,Y]],\\
\{D[X],H[N]\}&=H[\mathcal L_XN],\\
\{H[N],H[M]\}&=D[h^{-1}(N\,dM-M\,dN)] .
\end{aligned}}
\tag{P1-ADM.04}
```

This is the coupled Einstein–minimal-real-scalar classical algebra on the common differentiable domain, for fixed smooth smearings, closed slices or supported variations, and the inherited vacuum REV.39 result. The formula holds off shell; first-class closure on the constraint surface follows. The inverse metric is a field-dependent structure function rather than a constant Lie-algebra coefficient. At a regular point, adding the scalar canonical pair to REV.40 adds one physical configuration degree of freedom; three configuration degrees of freedom remain per point (two gravitational, one scalar), assuming independent first-class constraints and no other degeneracies. This is not a kernel formalization of infinite-dimensional symplectic reduction or a proof of quantum anomaly freedom.

## P1-ADM.05 — Spatial boundary differentiability obstruction

The relevant differentiability condition is possession of a bulk canonical variational derivative on the allowed phase space, not mere existence of a directional derivative. For a scalar with arbitrary trace variations and nonzero boundary flux, the surface functional in P1-ADM.02 is not generally represented by a regular $L^2$ bulk gradient. An explicit flat interval witness is $q(x)=x$, $N=B=1$, $p=0$, $V=0$ on $[0,1]$. Its bulk scalar gradient is zero, but $\delta H[\eta]=\eta(1)-\eta(0)$. Set $\eta_j=x^j$ for positive integers $j$. Then $\|\eta_j\|_{L^2}^2=1/(2j+1)\to0$ while the derivative is always one. If a bulk gradient $g\in L^2$ represented the derivative, Cauchy–Schwarz would force $|\langle g,\eta_j\rangle|\leq\|g\|_2\|\eta_j\|_2\to0$, a contradiction. This does not rule out a derivative in a stronger Sobolev space with continuous trace, or an extended phase space with boundary variables. Dirichlet scalar variations, zero normal flux, supported lapses, or correctly constructed surface functionals are different consistent boundary choices.

For the spatial Einstein Hamiltonian curvature term $H_R[N]=-(2\kappa)^{-1}\int_\Sigma NsR^{(3)}$, take a covariant metric variation $k_{ij}$ and use REV.33 for the spatial Riemannian metric. The two integrations by parts can be written as an explicit identity with no assumption of zero boundary trace:

```math
\begin{aligned}
\delta H_R[N]={}&-\frac1{2\kappa}\int_\Sigma s\big[
 -N G^{ij}_{(3)}+D^iD^jN-h^{ij}D^2N\big]k_{ij}\,d^3x
-\frac{1}{2\kappa}\int_{\partial\Sigma}\sqrt\sigma\,\mathcal B_N\,d^2y,\\
\mathcal B_N={}&N\nu_i(D_jk^{ij}-D^ik)
 -\nu_j(D_iN)k^{ij}+\nu^iD_iN\,k .
\end{aligned}
\tag{P1-ADM.05a}
```

Here $k^{ij}=h^{ia}h^{jb}k_{ab}$, not $\delta h^{ij}$. To see the signs, start from $N D_i(D_jk^{ij}-D^ik)$. Move the first derivative to the lapse, producing $N\nu_i(D_jk^{ij}-D^ik)$; integrate the remaining two terms by parts separately to produce the displayed Hessian and the two other boundary terms. The curvature and kinetic terms of the Hamiltonian not containing metric derivatives do not supply another term with normal derivatives of the variation.

Even fixing the induced spatial boundary metric does not remove those normal derivatives. On $\Sigma=[0,1]\times T^2$ with unit coordinate torus area, take $h=dx^2+a(x)^2dy^2+dz^2$, $a=1+t w(x)$, $w=x(1-x)$, $N=1+x$. The induced face metrics are unchanged because $w(0)=w(1)=0$. Direct Christoffel calculation gives $R^{(3)}=-2a''/a$, $s=a$ near $t=0$, and the outward spatial mean curvature is $k_{\partial}=\nu^x a'/a$. Hence

```math
\begin{aligned}
H_R[N]&=\kappa^{-1}\int_0^1 N a''\,dx,\\
H_{\partial}[N]&=-\kappa^{-1}[Na']_0^1,\\
\left.\frac{dH_R}{dt}\right|_0&=-3/\kappa,
\qquad
\left.\frac{dH_{\partial}}{dt}\right|_0=3/\kappa .
\end{aligned}
\tag{P1-ADM.05b}
```

The combined variation vanishes for this supported Dirichlet perturbation with linear lapse. The bulk-only Hamiltonian is not stationary even though its ordinary bulk derivative vanishes at the flat metric for this lapse. This gives an explicit spatial boundary obstruction, distinct from the spacetime FLRW boundary control of the other session. The sign corresponds to the outward spatial normal and $H_R$ as defined above. The familiar spatial surface term is $-\kappa^{-1}\int_{\partial\Sigma}N\sqrt\sigma\,k_{\partial}$, up to boundary-reference terms. The witness proves cancellation on this specified family, not a general boundary-charge algebra. The full differentiability problem depends on lapse, shift, allowed metric and momentum boundary data, corner and asymptotic conditions; these remain open.

## Verification boundary and future reconciliation

The analytical results use the specified minimally coupled action and standard smooth differential geometry, the established vacuum ADM result REV.39 and differentiability/support hypotheses. The exact SymPy certificate independently checks 55 expressions and witnesses; it is not the proof of the universal analytical identities. The Lean companion states the actual weighted interval path derivative, weak variation with endpoint flux, actual lapse-product and integrated bracket cancellation, and supporting algebraic identities. Its exact verification status and source dependencies belong to the repository verification record. It does not formalize full global Lorentz metric existence, coordinate gluing, the complete EH/GHY manifold functional or ADM symplectic reduction.

The next non-overlapping task after recovery of the other session is to reconcile its precise theorem identifiers and evidence, then extend to Yang–Mills or chiral matter, including the Gauss constraint, metric-current terms and gauge-covariant spatial generators. No measured value, graviton pole, nonminimal coupling selection or microscopic calibration is obtained here.

Reference for the canonical Einstein–scalar constraints and differentiable surface-generator condition: the Hamiltonian formalism discussion in the Max Planck repository, https://pure.mpg.de/rest/items/item_2243054/component/file_2243053/content (section 5.1); see also Giulini, Canonical General Relativity, https://saalburg.aei.mpg.de/wp-content/uploads/sites/25/2017/03/giulini.pdf (section 4). The mathematical derivations above are explicit and use REV.31–39 conventions.
