# Phase I supplement — tetrads, chiral spinors and fermionic canonical constraints

P1-CH.01–06 extend P1-YM.01–06 on the verified PR 37 branch. These are provisional results, not new roadmap checkpoints. Assume an oriented, time-oriented smooth four-dimensional Lorentzian spin manifold with signature $\eta=(-+++)$, an invertible tetrad in a spin trivialization and a compact internal gauge group with unitary representation. Existence and choice of spin structure are independent global inputs. Use natural units. The spinor representation, chirality, matter action and couplings are reference data; no microscopic identification or quantum anomaly claim is inferred. Use the torsion-free metric connection first, then distinguish the independent-connection variational problem. Assume smooth compactly supported variations or a closed spatial slice; fermionic and gravitational surface conditions otherwise require their own analysis.

## P1-CH.01 — Tetrads and spin lift

Write $g_{\mu\nu}=\eta_{ab}e^a{}_\mu e^b{}_\nu$ and $e_a{}^\mu$ for its inverse. Vary $e^a{}_\mu$; product differentiation gives $\delta g_{\mu\nu}=\eta_{ab}(\delta e^a{}_\mu e^b{}_\nu+e^a{}_\mu\delta e^b{}_\nu)$. The kernel consists of infinitesimal Lorentz rotations: writing $\delta e^a{}_\mu=M^a{}_b e^b{}_\mu$, $\delta g=0$ iff $M^T\eta+\eta M=0$. Thus 16 coframe components describe ten metric components plus six local Lorentz frame directions. The determinant variation is $\delta e=e\,e_a{}^\mu\delta e^a{}_\mu$ with $e=\sqrt{-g}$ in the oriented patch.

The torsion-free spin connection is fixed by the tetrad postulate,
$\omega_\mu{}^a{}_b=e^a{}_\nu(\partial_\mu e_b{}^\nu+\Gamma^\nu_{\mu\rho}e_b{}^\rho)$.
Differentiate the orthonormality relation and use metric compatibility to get $\omega_{\mu ab}=-\omega_{\mu ba}$. Its curvature is $\mathcal R_{\mu\nu}=\partial_\mu\omega_\nu-\partial_\nu\omega_\mu+[\omega_\mu,\omega_\nu]$. This is the local expression on the given spin bundle, not a proof a global spin bundle exists.

For a positive time kinetic term choose the standard complex gamma representation with $\{\gamma^a,\gamma^b\}=-2\eta^{ab}$ (opposite Clifford sign to the spacetime metric). Define

```math
S^{ab}=-\tfrac14[\gamma^a,\gamma^b],\qquad
\Omega_\mu=\tfrac12\omega_{\mu ab}S^{ab}.
\tag{P1-CH.01a}
```

Expand $[\gamma^a\gamma^b,\gamma^c]=\gamma^a\{\gamma^b,\gamma^c\}-\{\gamma^a,\gamma^c\}\gamma^b$. Anticommutation yields $[S^{ab},\gamma^c]=\eta^{bc}\gamma^a-\eta^{ac}\gamma^b$. Contract with $\omega_{\mu ab}/2$ to obtain $[\Omega_\mu,\gamma^c]=-\omega_\mu{}^c{}_a\gamma^a$. The lift preserves the Lorentz Lie bracket: applying the preceding commutator to $[\gamma^c,\gamma^d]$ gives the defining bivector action on both indices; equivalently the product-rule commutator gives the four metric contractions of the Lorentz algebra. Therefore the curved Clifford field and lifted curvature obey

```math
\begin{aligned}
\gamma^\mu&=e_a{}^\mu\gamma^a,\\
\partial_\mu\gamma^\nu+\Gamma^\nu_{\mu\rho}\gamma^\rho
 +[\Omega_\mu,\gamma^\nu]&=0,\\
\partial_\mu\Omega_\nu-\partial_\nu\Omega_\mu+[\Omega_\mu,\Omega_\nu]
 &=\tfrac12\mathcal R_{\mu\nu ab}S^{ab}.
\end{aligned}
\tag{P1-CH.01b}
```

The exact certificate constructs both connections independently for $e^a{}_{\mu}=\mathrm{diag}(1+x,1,1+x^2,1)$ on $x>-1$, with nonzero curvature. It checks all 16 curved Clifford compatibility equations, six spin-curvature matrices and all 36 independent Lorentz-bivector bracket pairs, not only a constant tetrad.

## P1-CH.02 — Chirality and reference matter action

For $\gamma_5=i\gamma^0\gamma^1\gamma^2\gamma^3$, direct Clifford anticommutation gives $\gamma_5^2=1$ and $\{\gamma_5,\gamma^a\}=0$. Thus $P_L=(1-\gamma_5)/2$, $P_R=(1+\gamma_5)/2$ are complementary orthogonal projectors. Because $\gamma_5$ anticommutes with each gamma, it commutes with every bivector and hence with $\Omega_\mu$. Internal actions $\rho(A_\mu)$ act on a separate representation factor. Therefore $[D_\mu,P_L]=[D_\mu,P_R]=0$ on the chosen spinor bundle with $D_\mu=\partial_\mu+\Omega_\mu+\rho(A_\mu)$, while $\gamma^\mu P_L=P_R\gamma^\mu$. The local derivative step for a fixed continuous projector is kernel-checked, alongside abstract ring identities for chirality.

For a Dirac pair in compatible representations use the symmetrized action with independent odd fields $\psi,\bar\psi$ and $\overline{D_\mu\psi}=D_\mu\bar\psi=\partial_\mu\bar\psi-\bar\psi(\Omega_\mu+\rho(A_\mu))$:

```math
S_f=\int_M e\left[
\frac i2\{\bar\psi\gamma^\mu D_\mu\psi-(D_\mu\bar\psi)\gamma^\mu\psi\}
-m\bar\psi\psi\right]d^4x .
\tag{P1-CH.02}
```

For a chiral multiplet restrict to its Weyl representation, with massless kinetic action and the corresponding barred field of opposite projector; do not identify distinct left and right internal representations. An invariant mass requires an appropriate intertwiner or a Yukawa multiplet with the proper representation, as in REV.11 and REV.27. Vary the independent barred field and integrate the derivative term by parts, using $D_\mu\gamma^\mu=0$ in the covariant sense: $i\gamma^\mu D_\mu\psi-m\psi=0$; the independent field equation is the adjoint. The Weyl principal symbol in a local orthonormal frame is $p_0\mathbf1\pm p_i\sigma^i$ with determinant $p_0^2-\sum_i p_i^2$. The common characteristic cone does not identify the two inequivalent chiral spin representations. Neither the Standard Model representations nor their anomaly-free quantum measure follow from the cone.

## P1-CH.03 — First-order symplectic term and second-class constraints

Use a spacelike foliation with time gauge $e^0=Ndt$, $e^a=e^a{}_i(dx^i+X^i dt)$ for spatial frame indices. With $s=\sqrt{h}$ and $\bar\psi=\psi^\dagger\gamma^0$, the fermion velocity part of the first-order kinetic density is $i s(\psi^\dagger\dot\psi-\dot\psi^\dagger\psi)/2$. Connection and shift terms must be retained in the remainder. Define half densities $\chi=s^{1/2}\psi$, $\bar\chi=\psi^\dagger s^{1/2}$ (here the bar means an independent canonical odd partner, not the covariant Dirac adjoint). The terms containing $\dot s$ cancel exactly in the symmetrized kinetic expression. Thus the fermionic kinetic term at fixed geometry is

```math
\mathcal L_{\mathrm{vel}}=\tfrac i2(\bar\chi\dot\chi-\dot{\bar\chi}\chi)
=\tfrac i2(\bar\chi\dot\chi+\chi\dot{\bar\chi}).
\tag{P1-CH.03a}
```

The second equality uses odd anticommutation, not commuting complex spinor coordinates. Define momenta by coefficients to the left of the odd velocities. With the even graded Poisson bracket convention $\{\chi_r,\pi_s\}=\{\pi_s,\chi_r\}=\delta_{rs}$ and similarly for the barred pair, the primary constraints are $\Phi_r=\pi_r-i\bar\chi_r/2$, $\bar\Phi_r=\bar\pi_r-i\chi_r/2$. Their constraint matrix (per component, with spatial delta distribution understood) is

```math
\mathsf C=\begin{pmatrix}0&-i\\-i&0\end{pmatrix},\quad
\mathsf C^{-1}=\begin{pmatrix}0&i\\i&0\end{pmatrix}.
\tag{P1-CH.03b}
```

It is invertible, so the fermion constraints are second class, not new gauge generators. Substitution into the graded Dirac bracket with correction $-\{U,\Phi_A\}(\mathsf C^{-1})^{AB}\{\Phi_B,V\}$ yields

```math
\boxed{\{\chi_r(x),\bar\chi_s(y)\}_D=-i\delta_{rs}\delta(x-y),\quad
\{\chi,\chi\}_D=\{\bar\chi,\bar\chi\}_D=0.}
\tag{P1-CH.03c}
```

This is the reduction of the odd block in a canonical local chart with the gravitational variables fixed, or with a split canonical symplectic form. In the full tetrad theory the spin connection can contain frame velocities, and frame momenta/constraints may have fermionic terms. Half-density cancellation alone does not prove a globally split symplectic form. The ordinary classical Poisson bracket cannot replace the graded Dirac bracket; canonical quantization would require the corresponding anticommutator, not a bosonic commutator.

## P1-CH.04 — Charged Gauss generator and spatial frame rotations

For anti-Hermitian representation matrices $T_\lambda=\rho(\lambda)$ with $[T_\lambda,T_\mu]=T_{[\lambda,\mu]}$, the temporal gauge term in P1-CH.02 is $i\bar\chi T_{A_0}\chi$. Thus the canonical Hamiltonian contains $-G_f[A_0]$, where $G_f[\lambda]=\int i\bar\chi T_\lambda\chi$. With P1-YM's sign convention the total Gauss constraint on the split reduced chart is

```math
\boxed{
G_{\rm tot}[\lambda]=\int\langle\lambda,D_iE^i\rangle
+i\bar\chi T_\lambda\chi\,d^3x .
}
\tag{P1-CH.04a}
```

The odd bracket yields $\{\chi,G_f[\lambda]\}_D=T_\lambda\chi$ and $\{\bar\chi,G_f[\lambda]\}_D=-\bar\chi T_\lambda$. Indeed the left derivative of $i\bar\chi T\chi$ in the barred component is $iT\chi$, while in the unbarred component it is $-i\bar\chi T$ because the odd variable must be moved past its partner. Under $G_f[\mu]$, the charge variation is $i\bar\chi(T_\lambda T_\mu-T_\mu T_\lambda)\chi$. Consequently

```math
\boxed{\{G_{\rm tot}[\lambda],G_{\rm tot}[\mu]\}_D
=G_{\rm tot}[[\lambda,\mu]] .}
\tag{P1-CH.04b}
```

The bosonic and odd contributions commute in the chosen split canonical chart. This is classical closure of the internal Gauss subalgebra only. The explicit certificate uses a finite exterior algebra with two odd components and their independent partners; it verifies their velocity coefficients, charge flows and nonzero SU(2) bracket. No replacement by commuting spinors or quantum anomaly calculation is made.

On a cotangent triad chart the frame-rotation moment map has geometric part $J_g[\theta]=\int p_a{}^i\theta^a{}_b e^b{}_i$. Its Hamiltonian variation is the cotangent lift of $\delta e_i=\theta e_i$ and $\delta p^i=-p^i\theta$. Add $J_f[\theta]=\int i\bar\chi S(\theta)\chi$ with $S(\theta)=\theta_{ab}S^{ab}/2$, spatial rotations only. The same graded computation and invariant cotangent lift yield $\{J[\theta],J[\zeta]\}_D=J[[\theta,\zeta]]$ in the split chart and $\{J,G_{\rm tot}\}_D=0$ for fixed independent smearings. An explicit finite cotangent-triad bracket and an independent four-component exterior-algebra test of spinning and internal charges verify their bracket and mutual commutation. This conditional moment-map statement is not the derivation of all Lorentz primary/secondary constraints: time gauge has fixed the boosts, and gravitational frame momenta must be obtained from the complete action before asserting a specific canonical chart.

## P1-CH.05 — Stress and distinction between torsion-free and independent connection

With the torsion-free spin connection inserted, use a symmetric tetrad variation $\delta e^a{}_\mu=\frac12 e^{a\nu}k_{\nu\mu}$, $k=\delta g$. Then $\delta\gamma^\mu=-k^\mu{}_\nu\gamma^\nu/2$ and $\delta e=e\,g^{\mu\nu}k_{\mu\nu}/2$. Variation of the spin connection is proportional to the antisymmetric covariant derivative of the symmetric metric perturbation in its frame indices. Its coupling in the symmetrized action is proportional to $\bar\psi\{\gamma^c,[\gamma^a,\gamma^b]\}\psi$. This tensor is totally antisymmetric in $a,b,c$: expanding the Clifford product, terms involving a repeated pair cancel because the Clifford square is central, and transpositions negate the antisymmetrized triple product. Hence contraction with the derivative of the symmetric $k_{\mu\nu}$ vanishes. The metric derivative gives the symmetric stress tensor with the present opposite-Clifford-sign convention:

```math
T^{\mu\nu}_f=g^{\mu\nu}\mathcal L_f
-\frac i4\left(\bar\psi\gamma^\mu\overleftrightarrow D^{\nu}\psi
+\bar\psi\gamma^\nu\overleftrightarrow D^{\mu}\psi\right).
\tag{P1-CH.05a}
```

Here $\mathcal L_f$ excludes $e$ and vanishes on the two Dirac equations. This sign yields positive $T^{00}$ for a positive-frequency plane wave at a flat orthonormal frame. Independent internal connection variation gives $\delta S_f=\int ei\bar\psi\gamma^\mu\rho(\delta A_\mu)\psi$, the same temporal charge as P1-CH.04. The reference torsion-free Einstein equation is $G_{\mu\nu}+\Lambda g_{\mu\nu}=\kappa(T^{\rm YM}_{\mu\nu}+T^f_{\mu\nu})$. Its derivation is by the specified reference actions and REV.34, not by the Gauss subalgebra alone.

In a different variational problem, Einstein–Cartan gravity takes $e$ and the Lorentz connection $\omega$ independently in the Palatini gravitational action proportional to $\int\epsilon_{abcd}e^a\wedge e^b\wedge\mathcal R^{cd}$. Vary $\omega$ at fixed tetrad: $\delta\mathcal R=D_\omega\delta\omega$, so integration by parts yields a term proportional to $D_\omega(e^a\wedge e^b)=T^a\wedge e^b-e^a\wedge T^b$, where $T^a=D_\omega e^a$. The independent fermion connection variation is

```math
\delta_\omega S_f=-\frac{i}{16}\int e\,\delta\omega_{\mu ab}
 \bar\psi\{\gamma^\mu,[\gamma^a,\gamma^b]\}\psi\,d^4x .
\tag{P1-CH.05b}
```

The exact Clifford witness verifies that the triple current is not identically zero. Thus setting torsion to zero before varying is not generally equivalent to imposing the independent-connection equations with spinning matter. The Cartan equation is sourced by spin, not just by the symmetric stress tensor. Solving all gravitational second-class constraints or eliminating contorsion to obtain the induced interaction with a fixed coefficient is not attempted here. The two reference variational problems must not be conflated. Compare Duque, *Hamiltonian gravity with fermions*, https://arxiv.org/abs/2512.00932, for a complete canonical Einstein–Cartan treatment with additional choices.

## P1-CH.06 — Remaining coupled closure gate

The resulting requirements are sharper than a common light cone: a spin bundle, chiral gauge representations, the odd symplectic reduction, charged Gauss and rotational moment maps, and covariant stress and current obtained from one action. Classical internal Gauss closure does not prove the full mixed gravity–spin–gauge deformation algebra. In particular the normal constraint must incorporate spin-connection dependence on frame variables, the reduced gravitational momentum, graded brackets with field-dependent gauge and frame parameters, consistent boundary terms and (if chosen) the independent Cartan torsion constraints. Chiral quantum anomalies, fermion measure, regularization and representation selection are independent obligations.

The certificate checks 279 exact matrix, curved-chart and exterior-polynomial identities/witnesses. The Lean module verifies specified Clifford and finite second-class kernels and local differentiability, not the global spin bundle or unrestricted functional graded Poisson algebra. This checkpoint does not close Phase I, change the GCI milestone, register the master roadmap or establish microscopic physical emergence.
