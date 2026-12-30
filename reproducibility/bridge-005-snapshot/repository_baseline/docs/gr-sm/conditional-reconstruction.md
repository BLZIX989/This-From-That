# Conditional reconstruction of GR + SM and interlocking the microscopic equations

**Scope.** We work in natural units, c = hbar = 1, mostly-plus metric, the curvature convention R146, and hypercharge Q = T3 + Y. All statements called derived below are mathematical implications of specified inputs. The open inputs are the [bridge obligations](bridge-register.csv). We do not silently identify FM.18 with the URS master action P0203 or add a geometry term to FM.18. A single low-energy functional must be derived with independent matching and quantifiable errors. This is the full local classical GR + renormalizable SM *target*, including its quantum effective interpretation in a declared regime, not a full microscopic derivation or a UV completion.

## 1. From finite dynamics to one effective functional

**Anchors:** B.1–11, FM.09–22, FM.31–36, B.17–22, P0001, P0203–10, B.42–43. For the finite physical Hilbert space let P be the gauge projector and H the self-adjoint FM.18 Hamiltonian. If gauge-invariant source insertions are defined and P commutes with the sourced Hamiltonian, one can restrict to ran P. Without the actual map from field sources to operators the following expression specifies a test, not a new term in the original action.

```math
Z_h[J]=\mathrm{Tr}_{\mathrm{phys},h}\,e^{-b H_h[J]},\qquad F_h[J]=-\log Z_h[J].
```

For real time, use the existing closed-time-path functional B.17–18 with independent forward/backward sources. An imaginary-time Gibbs trace has an independently identified inverse temperature b; the Wilson weight beta of Bridge 004 is not automatically b. Gauge fixing or projection, connected derivatives and the Legendre transform must be chosen consistently. For a Legendre effective action, sources conjugate to observables are replaced by expectation fields only where the source-to-field mapping is invertible on the relevant quotient. A classical reduced action, Wilsonian action and 1PI quantum effective action are not identical.

The implicit stationary elimination of heavy variables y, holding x fixed, has S_y(x,y*) = 0 and invertible K_yy (after constraints). Differentiating gives y*_,x = -K_yy^{-1}K_yx. Thus exactly:

```math
S_{\mathrm{red},x}=S_x,\qquad K_{\mathrm{red}}=K_{xx}-K_{xy}K_{yy}^{-1}K_{yx}.
```

This is P0208 and the algebra behind FM.34–35, not proof of convergence. An invertible positive eliminated block and controlled norm estimates are needed; integrating over it also produces determinant/measure terms (P0209–10). The fixed-size Feshbach error in B.11 is not a volume-independent continuum bound. Uniform C^1 convergence on a chart and converging stationary representatives suffice for stationarity of the limit: if x_h tends to x and D S_h(x_h)=0, then D S(x)=lim D S_h(x_h)=0. Value convergence alone fails (URS correction C10, e.g. sin(nx)/n). C^2 or C^3 control is needed for Hessians or mixed vertices; correlation functions must converge with their contact terms and appropriate renormalization. Fermionic sources require a graded generating functional and gauge correlation identities, not a classical Gibbs distribution for Grassmann variables.

### New finite theorem GRSM.T05 — third electronic source derivative

**Anchors:** SA.29, SA.12–15, Bridge 003, B.17–22; supports B15/B22. Let H(delta,theta) be a C^3 self-adjoint family on a fixed nonzero finite physical sector, with b>0 fixed. Define L(X)=log Tr exp X for Hermitian matrices and L's symmetric Fréchet derivatives at X=-bH:

```math
C_n(A_1,\ldots,A_n)=D^n L(-bH)[A_1,\ldots,A_n].
```

C1(A)=Tr(rho A). Duhamel's identity D exp(X)[A] = integral_0^1 exp((1-t)X) A exp(tX) dt gives the Kubo–Mori covariance C2, with centered insertions:

```math
C_2(A,B)=\int_0^1\mathrm{Tr}(\rho^{1-t}(A-\langle A\rangle)\rho^t(B-\langle B\rangle))\,dt.
```

Its covariance is nonnegative on A=B; C3 is the connected, imaginary-time-ordered three-insertion log-trace derivative, not in general a classical third moment. Apply the Fréchet chain rule to F=-L(-bH), with subscripts denoting ordinary source derivatives.

```math
F_\delta=b\langle H_\delta\rangle
```

```math
F_{\delta\theta}=b\langle H_{\delta\theta}\rangle-b^2 C_2(H_\delta,H_\theta).
```

```math
\boxed{F_{\delta\theta\theta}=b\langle H_{\delta\theta\theta}\rangle-b^2 C_2(H_\delta,H_{\theta\theta})-2b^2 C_2(H_{\delta\theta},H_\theta)+b^3 C_3(H_\delta,H_\theta,H_\theta)}
```

**Proof.** The third derivative of L composed with X includes DL[X_delta theta theta], D²L[X_delta,X_theta theta], twice D²L[X_delta theta,X_theta], and D³L[X_delta,X_theta,X_theta]. Each X derivative is -b times the corresponding H derivative. The overall minus sign yields the displayed expression. Duhamel and cycling under trace prove C1 and C2 directly; the definition of C3 accounts for all imaginary-time orderings and normalization. The term with H_delta theta theta and both two-contact terms cannot be dropped. If all H and insertion operators commute, this reduces to ordinary connected cumulants. If the physical projector or b depends on the sources, this formula is incomplete without their derivatives.

**Independent test.** Let h,b>0 and a,c,d,t,e be real; with Pauli matrices define a two-state noncommuting family

```math
H=(h+a\delta+t\theta^2/2)\sigma_z+(c+d\delta)\theta\sigma_x+e\delta\theta^2 I/2.
```

Its exact log-trace evaluated by the eigenvalues gives at the zero-source point

```math
F_{\delta\theta\theta}=be-b^2a\,\mathrm{sech}^2(bh)(t+c^2/h)-b\tanh(bh)(2cd/h-ac^2/h^2).
```

The symbolic certificate independently evaluates C2(zz)=sech²(bh), C2(xx)=tanh(bh)/(bh), and C3(zxx)=tanh(bh)/(bh)²-sech²(bh)/(bh); substituting gives the same expression exactly. This is an electronic response *identity*, not an electronic source map.

**Bridge 004 restriction.** SA.01–09 uses weighted projectors J, fixed norms and alpha = kappa_q kappa_l/(G r_q r_l), with h²=tau²-4 alpha delta. Its auxiliary density gives Gamma_delta = 2 alpha <R> > 0 and Gamma_delta delta = -4 alpha² Var(R) <= 0. SA.15 gives the relative SU(2) twist response, whose sign is rigorously negative in the stated symmetric orthogonal endpoint, not certified at the original aligned unequal-weight point. A common Abelian phase cancels under conjugation of M; a twist of every occurrence of an integrated link is also a Haar shift. Therefore the physical electromagnetic mixed derivative cannot be inferred by replacing theta in T05 by the auxiliary twist. To identify c_R, construct physical scalar insertions on ran P, the Abelian current phase with the Bridge 003 normalization, and compare F_delta and F_delta theta theta, including units, contact terms, state, volume, and renormalization. No extra coupling is inferred solely from SA.28.

### Joint-source consistency and a finite nonselection control

A joint smooth source functional obeys equality of its ordered mixed derivatives, such as metric–gauge and metric–scalar source derivatives on their common physical domain. Independently fitted response kernels need not satisfy these integrability identities; test them before interpreting them as coefficients of a common action. A norm bound on separate two-point functions alone is insufficient for that test.

A further exact obstruction is unitary redundancy. If for every scalar and phase source the actual physical family is merely H(delta,theta)=U(delta,theta) H(0,theta) U(delta,theta)^dagger on the same physical sector, trace cyclicity makes Z, F and all scalar mixed derivatives independent of delta. Thus a pure change of basis or gauge frame, even a source-dependent one, cannot generate the physical scalar alignment coefficient. This applies to the hypothesized unitary equivalence, not to every possible physical perturbation. It is a finite nonselection control for Bridge 005.

## 2. General relativity conditional reconstruction

### 2.1 Metric and causal dynamics

**Anchors:** R1–110, R181–183, P0010–13, C13, P0312. The archive distinguishes kinetic configuration geometry, propagation geometry and dynamical gravitational geometry. Variational stationarity does not select their common metric, Lorentzian signature, dimension, or scale (R24, R101). The holonomy condition H^T g_0 H=g_0 (R33–34) gives parallel metrics only for that connection. The three independent boost generators in R49–53 would uniquely fix a Lorentzian form up to positive scale if derived on the actual four-dimensional tangent space. Do not equate finite internal spin holonomy to spacetime holonomy.

**GRSM.T01 — common-symbol factorization.** At a point, consider a retained physical second-order field block with symmetric coefficient matrices K^{mu nu}_{AB} after removal of gauge/null directions, in a local frame. Assume K^{00} is negative definite; put Z=-K^{00}. Then a factorization K^{mu nu}=Z f^{mu nu}, with scalar f^{00}=-1, exists if and only if

```math
Z^{-1}K^{\mu\nu}=\frac{\mathrm{Tr}(Z^{-1}K^{\mu\nu})}{n}I_n\quad\text{for every }\mu,\nu.
```

**Proof.** Necessity follows by multiplication by Z^{-1}; sufficiency follows by taking the trace to define f and multiplying back. Test nondegeneracy and Lorentzian signature of the resulting f independently. If the original field kinetic factor is not normalized, the relative positive rescaling between f and Z remains a physical scale ambiguity; this normalized frame choice is only a diagnostic. Gauge potentials and constrained tensors must first be reduced to their propagating block; applying this test to a gauge-singular matrix is invalid. Equal characteristic determinants alone are not this factorization.

When f is a nondegenerate densitized inverse metric of weight one, f^{mu nu}=sqrt(|g|)g^{mu nu}, the determinant relation is |det f|=|det g|^{(D-2)/2}. Thus for D=4 the archive's R80 follows:

```math
g_{\mu\nu}=\sqrt{|\det f|}(f^{-1})_{\mu\nu}.
```

The equality of conformal cones and compatible projective free-fall connections implies equality of metrics up to constant scale on a connected patch (R88–99, D>1); tracing the difference of connections yields (D-1)(D+2) d phi=0. This is conditional on the actual common conformal/projective data. A heat trace window of a finite graph does not prove a continuum dimension: for a positive finite Laplacian with zero modes the endpoint spectral dimensions tend to 0 (R106). Demonstrate a genuine controlled scaling window and an independently identified massless spin-2 little-group representation before using R108–110, D(D-3)/2=2, to infer D=4.

### 2.2 Nonlinear gravity, not just a tensor dispersion

The nonlinear gauge test in R174–180 is mandatory: if S_,I R_alpha^I =0 near a stationary point, differentiation gives K_ IJ r_alpha^J=0 and K A_alpha+A_alpha^T K=-B_alpha, with B_alpha,JK=V_IJK r_alpha^I. These are Hessian and cubic Ward identities, not consequences of simply finding a small eigenvalue. The target ADM constraints P0312 must satisfy the spatial diffeomorphism and hypersurface deformation brackets, including matter. Write D[v] for spatial diffeomorphisms, H[N] for normal deformations, and gamma^{ij} for the common inverse spatial metric:

```math
\{D[v],D[w]\}=D[[v,w]],\qquad \{D[v],H[N]\}=H[v^i\partial_iN].
```

```math
\{H[N],H[M]\}=D[\gamma^{ij}(N\partial_j M-M\partial_jN)].
```

Up to convention for constraints, this is the Lorentzian target; boundary contributions/other gauge constraints need treatment. Three facts must be independent: precisely the physical tensor degrees of freedom, the nonlinear transformation algebra, and universal stress coupling. Finding the two transverse polarizations of *assumed* EH (R169–173) checks the target but does not derive any one of them.

### 2.3 Einstein equations (all components)

Assume a four-dimensional Lorentzian metric, a local generally covariant leading gravitational action depending only on the metric with symmetric, divergence-free natural field equation of at most second differential order, and universal coupling. The four-dimensional Lovelock classification gives a linear combination of the metric and Einstein tensor, with the Gauss–Bonnet density affecting only a boundary/topological term under fixed conditions. This does not rule out higher derivatives or other fields in the microscopic effective theory. The effective coefficient a1 must be positive and independently computed; define M_P²=1/(8 pi G)=2 a1. Set a0=-M_P² Lambda. For an appropriate boundary term (e.g. the Gibbons–Hawking–York term for fixed induced boundary metric) or compactly supported variations, the action becomes

```math
S_g=\frac{M_P^2}{2}\int d^4x\sqrt{-g}(R-2\Lambda).
```

With inverse metric variation, R122–128 give delta sqrt(-g)=-sqrt(-g)g_mu nu delta g^{mu nu}/2 and delta R=R_mu nu delta g^{mu nu}+divergence. Hence

```math
\delta S_g=\frac{M_P^2}{2}\int d^4x\sqrt{-g}(G_{\mu\nu}+\Lambda g_{\mu\nu})\delta g^{\mu\nu}.
```

Define T_mu nu=-2/sqrt(-g) delta S_m/delta g^{mu nu} using the full matter and gauge action, not an external stress ansatz. Stationarity for all compactly supported metric variations yields

```math
\boxed{G_{\mu\nu}+\Lambda g_{\mu\nu}=M_P^{-2}T_{\mu\nu}}.
```

Restoring SI units with x0=ct gives R137,

```math
R_{\mu\nu}-\tfrac12 Rg_{\mu\nu}+\Lambda g_{\mu\nu}=\frac{8\pi G}{c^4}T_{\mu\nu}.
```

The contracted Bianchi identity and metric compatibility imply conservation of total stress, consistent with the matter equations below. The weak static nonrelativistic limit yields Laplacian Phi=4 pi G rho (for negligible Lambda in that regime) if g00=-(1+2 Phi/c²). This is an independent way to calibrate G against the physical metric-source response; using measured G to fix a1 and then reporting it as a prediction would be circular.

In flat vacuum (Lambda=0), harmonic gauge with trace-reversed perturbation bar h gives G^(1)=-Box bar h/2. On transverse physical vacuum perturbations the quadratic action is R172:

```math
S_{\mathrm{TT}}^{(2)}=\frac{M_P^2}{8}\int d^4x\left[(\partial_t h_{ij}^{\mathrm{TT}})^2-(\nabla h_{ij}^{\mathrm{TT}})^2\right].
```

This predicts luminal propagation and positive physical kinetic residue for M_P²>0. Microscopic validation needs the independent tensor pole, cubic Ward identity, positive residue, and the same M_P in the matter coupling. A sign mismatch along the CAL curvature deformation rules out the specified scalar-curvature-only fit there, not GR under every possible effective reconstruction. Do not cure it by adding a new term to FM.18.

On the FLRW ansatz, variation of the lapse in P0318 and stress conservation gives P0319:

```math
H_{\mathrm{cos}}^2=\frac{\rho}{3M_P^2}+\frac{\Lambda}{3}-\frac{k}{a^2},\qquad \dot\rho+3H_{\mathrm{cos}}(\rho+p)=0.
```

```math
\frac{\ddot a}{a}=-\frac{\rho+3p}{6M_P^2}+\frac{\Lambda}{3}.
```

This establishes the conditional cosmological equations, not a derived cosmic state, vacuum-energy normalization, initial perturbation spectrum or dark sector.

## 3. The Standard Model conditional reconstruction

### 3.1 From gauge constraints to a connected gauge algebra

**Anchors:** FM.05–13, C36.05–13, P0199–0202, P0205, C20. FM's finite V4 and C36's finite Z4 have distinct abelian microscopic gauge rules. Every complex unitary representation of finite abelian V4 splits into simultaneous one-dimensional characters; the generators commute. Any continuous map that is a homomorphism from a connected Lie group to a discrete finite group is trivial. Consequently neither a V4 character label nor a finite cyclic clock alone proves emergent SU(3) or SU(2). This is an obstruction to direct identification, not a no-go for an emergent low-energy gauge group. Construct the collective operator algebra, a nonabelian connection, group generators and Ward identities in a controlled limit.

Take as independent *target inputs* a compact algebra su(3)+su(2)+u(1), a spacetime spin structure (or appropriate combined spin/gauge structure), three copies of a chiral family, and one effective light complex Higgs doublet. Each of these has a microscopic selection obligation. A finite flag-spin Fock carrier is not yet a chiral color and weak Weyl spectrum; the lattice chirality/doubling problem requires an explicit mechanism and anomaly-compatible fermion measure.

Use left-handed Weyl fields, including charge-conjugates of right-handed fields:

| field | SU(3) | SU(2) | Y | integer n=6Y |
| --- | --- | --- | ---: | ---: |
| Q | 3 | 2 | 1/6 | 1 |
| u^c | 3bar | 1 | -2/3 | -4 |
| d^c | 3bar | 1 | 1/3 | 2 |
| L | 1 | 2 | -1/2 | -3 |
| e^c | 1 | 1 | 1 | 6 |
| H (scalar) | 1 | 2 | 1/2 | 3 |

The fields and family content are not derived in this table; GRSM.T02 determines their charge ratios under the stated representation and interaction assumptions.

### 3.2 GRSM.T02 — hypercharge ratios and anomalies

Let q,u,d,l,e,h be real charges for the displayed representations, without a right-handed neutrino or additional chiral matter. Gauge-invariant up/down/charged-lepton Yukawa operators require q+h+u=0, q-h+d=0, l-h+e=0. Vanishing SU(2)² U(1) and mixed gravitational-U(1) perturbative anomalies requires 3q+l=0 and 6q+3u+3d+2l+e=0. Eliminate u,d,e; the last equation becomes l+h=0, so

```math
(q,u,d,l,e,h)=q(1,-4,2,-3,6,3).
```

The five independent linear constraints on six variables have rank five. Choose nonzero q=1/6 by setting h=1/2 as the hypercharge convention. This does not fix the physical hypercharge coupling. SU(3)³ cancels because 2 fundamentals and 2 antifundamentals give 2-1-1=0. Up to a common Dynkin-index factor, SU(3)² U(1) is 2q+u+d=0; SU(2)² U(1) is 3q+l=0. Cubic and mixed gravitational sums are respectively

```math
6q^3+3(-4q)^3+3(2q)^3+2(-3q)^3+(6q)^3=0
```

```math
6q-12q+6q-6q+6q=0.
```

SU(2) has no perturbative cubic fundamental anomaly; its global doublet parity test counts 3+1=4 doublets per family, hence even. These statements extend to any number of identical families; neither anomalies nor this calculation explains three families. Right-handed neutrinos or an enlarged representation class change the linear/charge-selection question. General global anomalies on other spacetime structures require additional analysis. The exact certificate evaluates the rank and rational sums.

### 3.3 GRSM.T03 — global quotient

Let the product group be SU(3) x SU(2) x U(1) where exp(i theta) acts with integer charges n=6Y. Trivial action on e^c gives exp(i6 theta)=1. Trivial action on the scalar doublet H gives the weak center (-1)^k when theta=k pi/3. Trivial action on d^c gives the color center omega_3^k, using its anti-fundamental representation and n=2. These necessary elements also act trivially on Q,u^c,L. Therefore the exact kernel of the specified action is generated by

```math
(\omega_3 I_3,-I_2,e^{i\pi/3}),\qquad \omega_3=e^{2\pi i/3}.
```

It is Z6. The maximal faithful quotient on this local matter content is the product divided by Z6; smaller central quotients can share the same local representations but differ in line operators and global bundles. The microscopic theory must identify its global sectors. This is not proof that nature chooses the maximal quotient. This is the central-quotient correction C08 in the URS correction ledger, with the full conditional kernel calculation.

### 3.4 Gauge dynamics and matter functional

Use canonical gauge kinetic normalization (URS correction C04), Hermitian generators with fundamental trace normalization tr(T^a T^b)=delta^{ab}/2, and

```math
D_\mu=\nabla_\mu-i g_3 G_\mu^a T_c^a-i g_2 W_\mu^I T_w^I-i g_Y Y B_\mu .
```

On spinors nabla includes the spin connection. Each connection acts in its representation. For a nonabelian factor F^a_{mu nu}=partial_mu A^a_nu-partial_nu A^a_mu+g f^{abc} A^b_mu A^c_nu, and B curvature has no commutator. The action's gauge kinetic density is -1/4 sum F^a F^a. If a coupling is absorbed into the connection, its kinetic coefficient is instead proportional to 1/g²; using both canonical and absorbed normalizations double counts. The bilinear invariant form on a compact simple Lie algebra is proportional to its Killing form; invariance forbids constant bilinear cross terms between different simple ideals and between a simple ideal and a U(1) center, since each simple ideal is its own commutator. The three positive kinetic coefficients remain independent. Higher-dimension Higgs-dependent mixing can be allowed. Derive those coefficients by matching transverse two-point residues and higher nonabelian Ward vertices, not by identifying gauge groups with arbitrary finite energy differences.

The Higgs potential and Yukawa terms are P0202. With mu²>0, lambda>0,

```math
V(H)=-\mu^2 H^\dagger H+\lambda(H^\dagger H)^2,\qquad v^2=\mu^2/\lambda .
```

```math
\mathcal L_Y=-\bar Q_L Y_d H d_R-\bar Q_L Y_u \widetilde H u_R-\bar L_L Y_e H e_R+\mathrm{h.c.}
```

Here tilde H=i sigma_2 H*, and Y_f are three-by-three complex flavor matrices, not hypercharges. Because each Q_L, L_L and right-handed conjugate has the required representations, these are gauge invariant. Fermion kinetic terms are the usual chiral covariant Dirac kinetic terms on the chosen spin background, with Hermitian conjugation conventions as appropriate; in mostly-plus signature one may use Clifford matrices with anticommutator -2 g^{mu nu} and the corresponding spin connection and adjoint.

### 3.5 Electroweak spectrum

Assume a single canonically normalized light doublet, choose H=(0,(v+h_phys)/sqrt 2)^T in unitary gauge for v>0. If two doublets are retained in the source model, this choice requires independent decoupling/alignment and scalar spectrum control; positive alignment is insufficient to prove absence of a second light scalar. The positive mass quadratic from the gauge covariant derivative is

```math
\frac{v^2}{8}\left[g_2^2\left((W^1)^2+(W^2)^2\right)+(g_2W^3-g_YB)^2\right].
```

The Lorentzian Lagrangian has the associated mostly-plus negative vector mass contractions. Define W^±=(W^1∓iW^2)/sqrt 2. In the (W³,B) real neutral basis the mass-squared matrix is

```math
\frac{v^2}{4}\begin{pmatrix}g_2^2&-g_2g_Y\\-g_2g_Y&g_Y^2\end{pmatrix}.
```

Its determinant is zero and its trace gives the other eigenvalue. With tan theta_W=g_Y/g_2 and canonical kinetic terms,

```math
A=\sin\theta_W W^3+\cos\theta_W B,\qquad Z=\cos\theta_W W^3-\sin\theta_W B.
```

```math
m_W^2=\frac{g_2^2 v^2}{4},\quad m_Z^2=\frac{(g_2^2+g_Y^2)v^2}{4},\quad m_\gamma=0,\quad m_h^2=2\lambda v^2.
```

The unbroken generator is Q=T3+Y since it annihilates the lower Higgs component; e=g_2 sin theta_W=g_Y cos theta_W. Thus Q gives quark charges 2/3,-1/3 and lepton charges 0,-1. The Higgs curvature follows from the second derivative of V at the minimum, not the full physical pole mass without radiative corrections. Eight gluons remain unbroken in the Lagrangian; massless gauge fields in the Lagrangian are not physical colored asymptotic states in confined QCD. Tree-level muon-decay matching gives v=(sqrt 2 G_F)^(-1/2) only as an observable normalization with scheme/loop correction.

Fermion matrices M_f=vY_f/sqrt 2. Biunitary diagonalizations U_{fL}^dagger M_f U_{fR}=diag(m_fi) give singular values and charged-current V_CKM=U_{uL}^dagger U_{dL}. Quark mixing and its physical CP invariant must be reproduced, not obtained from arbitrary fitted matrices. The minimal renormalizable SM has no neutrino mass; observed neutrino oscillations require an extension, e.g. the dimension-five Weinberg operator or gauge-singlet right-handed neutrinos. Given Dirac m_D and large invertible symmetric M_R, stationary block elimination yields m_nu≈-m_D M_R^{-1}m_D^T, with regime ||m_D M_R^{-1}|| small. It does not derive M_R.

### 3.6 Renormalization and strong dynamics

For the assumed three families and one complex Higgs doublet, the universal one-loop coefficient in canonical normalization in a mass-independent scheme, away from thresholds, is

```math
b=-\frac{11}{3}C_2(G)+\frac{2}{3}\sum_{\mathrm{Weyl}}T(R_f)+\frac{1}{3}\sum_{\mathrm{complex\ scalar}}T(R_s).
```

For U(1) take C2(G)=0, T(R)=Y² times multiplicity; for SU(N) fundamental T=1/2. For color the Weyl-index sum is 6; for weak it is 6 and scalar 1/2; for hypercharge the three-family squared-charge sum is 10 and Higgs 1/2. Therefore

```math
(b_Y,b_2,b_3)=(41/6,-19/6,-7).
```

With g1=sqrt(5/3) gY, b1=41/10 (URS correction C17; the two-loop matrix P0316 is in this normalization). Integrating dg/d ln mu=b g³/(16 pi²) gives

```math
\alpha_i^{-1}(\mu)=\alpha_i^{-1}(\mu_0)-\frac{b_i}{2\pi}\log\frac{\mu}{\mu_0}.
```

These coefficients are exact for the hypothesized perturbative low-energy field content, not evidence it emerges from FM.18. The RG dispersion-floor C06 is conditional on fixed content, slopes, scale interval and normalization. For QCD one-loop dimensional transmutation yields a scale Lambda_QCD~mu exp(-8 pi²/(|b3| g3²(mu))) for fixed active content and scheme, but does not prove confinement, the continuum quantum Yang–Mills mass gap, or the numerical hadron spectrum. Thresholds, multi-loop effects, renormalization and strong coupling matter. A finite gauge gap (FM.25 or C36) is not a uniform physical continuum gap.

## 4. A single coupled GR + SM target and its variations

Combine the above into the target P0313, written as an action in a regime where higher operators are controlled:

```math
S_{\mathrm{target}}=\int d^4x\sqrt{-g}\,(\mathcal L_g+\mathcal L_{\mathrm{gauge}}+\mathcal L_H+\mathcal L_{\mathrm{fermion}}+\mathcal L_Y+\mathcal L_\theta+\Delta\mathcal L).
```

```math
\mathcal L_g=\frac{M_P^2}{2}(R-2\Lambda),\qquad \mathcal L_{\mathrm{gauge}}=-\frac14\sum_{r,a}F^a_{r,\mu\nu}F_r^{a,\mu\nu}.
```

```math
\mathcal L_H=-(D_\mu H)^\dagger D^\mu H-V(H),\qquad \mathcal L_{\mathrm{fermion}}=\sum_f i\bar\psi_f\gamma^\mu D_\mu\psi_f
```

Use a Hermitian kinetic form modulo boundary terms. L_theta includes the allowed strong CP topological theta term, with global periodicities fixed by bundle conventions. Delta L includes the permitted curved-background coupling xi R H†H, R² and Weyl-curvature squared, higher-dimension SM and mixed operators, and nonlocal quantum contributions where appropriate. Neither diffeomorphism nor gauge symmetry forces xi or these coefficients to vanish. GR plus minimal SM is a leading classical/low-energy regime, not an exact closed all-energy quantum Lagrangian. The SM is a renormalizable matter theory in flat spacetime; gravity is a low-energy EFT when quantized. Renormalization must include all needed allowed counterterms. A joint derivation must establish the validity range and error, not manually drop corrections.

Independent variations give:
- metric: G_mu nu + Lambda g_mu nu = M_P^{-2} T_mu nu, including all retained field contributions and corrections;
- each connection: covariant divergence of curvature = variational matter current (plus corrections);
- scalar H†: D_mu D^mu H - (-mu²+2 lambda H†H)H + delta L_Y/delta H† = 0, with higher corrections included;
- fermions: the covariant chiral Dirac equations, including the corresponding Yukawa source, and their adjoint equations;
- Bianchi/gauge identities hold for the chosen connections, with physical constraints, local Lorentz and diffeomorphism Ward identities on shell. For example the up-quark equation is i slash D u_R - Y_u† tilde H† Q_L =0 in the stated convention; the Q_L equation has the sum of Y_u tilde H u_R and Y_d H d_R sources. The lepton equations follow by the same independent variations.

For all gauge sectors, define J^{a,nu}=-(1/sqrt(-g)) delta S_m/delta A^a_nu relative to our choice of D and current. Varying F gives delta F^a_mu nu=(D_mu delta A_nu-D_nu delta A_mu)^a. Integration by parts yields

```math
(D_\mu F^{\mu\nu})^a=J^{a,\nu},\qquad (D_{[\lambda}F_{\mu\nu]})^a=0 .
```

The Abelian case reduces to R148–151; the gauge kinetic stress is

```math
T_{\mu\nu}^{\mathrm{gauge}}=\sum_a(F^a_{\mu\rho}F_\nu^{a,\rho}-\tfrac14 g_{\mu\nu}F^a_{\rho\sigma}F^{a,\rho\sigma}).
```

The scalar/matter stress follows by metric (or tetrad) variation of its own gauge-covariant kinetic, potential and Yukawa action; no separate force coefficient may be fitted independently of the same action.

### GRSM.T04 — the interlocking Ward identity

Assume a common diffeomorphism-, internal-gauge- and local-Lorentz-invariant matter functional S_m[g,A,H,psi] and no anomalous Ward remainder. Define E_A^{a,mu}=(1/sqrt(-g)) delta S_m/delta A^a_mu=-J^{a,mu}; treat matter field equations as satisfied. Under a diffeomorphism generated by compactly supported xi, combined with a compensating internal gauge transformation, delta g^{mu nu}=-2 nabla^{(mu}xi^{nu)} and delta A_mu^a=xi^rho F^a_rho mu. Scalar and spin variations vanish on the matter equations (local Lorentz terms require their own Ward identity). The variational identity is

```math
0=\int d^4x\sqrt{-g}\,[ -\nabla^\mu T_{\mu\nu}^{m}+\sum_a E_A^{a,\mu}F^a_{\nu\mu}]\xi^\nu .
```

Since xi is arbitrary,

```math
\nabla^\mu T_{\mu\nu}^{m}=-\sum_a F^a_{\nu\mu}J^{a,\mu}.
```

The gauge Bianchi identity cancels the derivatives of the two F factors other than the divergence D_mu F^{mu nu}; substituting the gauge equation yields

```math
\nabla^\mu T_{\mu\nu}^{\mathrm{gauge}}=\sum_a F^a_{\nu\mu}J^{a,\mu}.
```

Thus total T is conserved, exactly as required by Bianchi and Einstein equations. Internal gauge invariance also implies covariant current conservation on the matter equations, through integration by parts of infinitesimal gauge transformations. This is the interlock, including its sign convention: the sector divergences are opposite, not two separately conserved tensors in an interacting theory. With additional gauge/curvature terms the split changes, while the total Ward identity must still hold. Off shell, the matter Euler derivatives multiply their diffeomorphism/gauge variations, and quantum anomalies or regulator artifacts must be controlled. Equality of independently obtained response coefficients is not equivalent to this joint Ward identity.

## 5. What remains to call the result a derivation

If all upstream B01–08, B11–20 and joint B21–24 hypotheses hold in a common regime, with error controlled under refinement, the conditional derivations above supply the low-order field equations of GR and the renormalizable SM target. The registry P0313 is then a consequence of the matched one-functional action, not an input renamed as output. The actual numerical G, Lambda, three gauge couplings, Higgs parameters, nine charged fermion masses, four quark mixing parameters and strong CP angle are independent parameters of the ordinary minimal SM + GR functional until microscopic matching fixes them. The observed neutrino sector needs additional input (B26). The classification/formula for the equations does not derive the parameter values or the microscopic origin of the representations.

A mathematical claim of full, unregulated, nonperturbative continuum QFT must also bound the limit, prove the reconstructed state/measure, unitarity/locality, anomaly cancellation in the actual microscopic representation and quantum gauge identities. Pure continuum Yang–Mills existence plus a positive mass gap for general compact simple group is an independent open standard benchmark; finite exact energies do not solve it. Quantum gravity at arbitrarily high energy is beyond a low-energy GR+SM reconstruction.

## Reference anchors (external mathematical benchmarks)

- Navarro & Navarro, *Lovelock's theorem revisited*, [arXiv:1005.2386](https://arxiv.org/abs/1005.2386): classification under the natural tensor assumptions.
- Hojman, Kuchar & Teitelboim, *Geometrodynamics regained*, [Annals of Physics 96 (1976), 88–135](https://doi.org/10.1016/0003-4916(76)90112-3): target constraint algebra.
- Particle Data Group, [Electroweak model and constraints on new physics (2025 review update)](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-standard-model.pdf): electroweak representation and observable normalization.
- Tong, [Line Operators in the Standard Model, arXiv:1705.01853](https://arxiv.org/abs/1705.01853): global gauge-group ambiguity.
- Luscher, [Exact chiral symmetry on the lattice, hep-lat/9802011](https://arxiv.org/abs/hep-lat/9802011), and [Abelian chiral gauge theories on the lattice, hep-lat/9811032](https://arxiv.org/abs/hep-lat/9811032): modified lattice chirality and anomaly-free chiral gauge construction, not a derivation from TFT.
- Donoghue, [General relativity as an effective field theory, gr-qc/9405057](https://arxiv.org/abs/gr-qc/9405057): quantum gravitational EFT and low-energy corrections.
- Jaffe & Witten, [Yang–Mills existence and mass gap problem](https://www.claymath.org/millennium/yang-mills-the-maths-gap/): distinction from finite-model gaps.

All external references specify recognized mathematical targets or constraints; they are not evidence that TFT has already met those targets.
