# P1-SR.01–05 — Torsion-free spin/triad symplectic reduction

Continuation of [P1-CM.06](charged-matter-sources.md) and [P1-CH](chiral-tetrad-adm.md). The independent [EW.07–10](rtr-ew-002.md) forward scalar obstruction is preserved, not conflated with the reference chiral field. This is a local oriented time-gauge reduction of the **torsion-free reference action**, with an invertible spatial coframe, chosen spin lift and supported variations. The independent Einstein–Cartan connection/boost reduction is not being solved by this calculation. For canonical half-densities and different independent-connection conventions see [Thiemann (1997)](https://arxiv.org/abs/gr-qc/9705021), [Bojowald and Das (2007)](https://arxiv.org/abs/0710.5722), and [Lagraa and Lagraa (2017)](https://arxiv.org/abs/1706.06471). The derivation below uses the P1-CM mostly-plus, anti-Hermitian rotation convention.

## P1-SR.01 — Actual velocity connection

Write the coframe matrix as $E^a{}_i$, $h=E^{\mathsf T}E$, $\det E>0$. With a synchronous local coframe $e^0=dt$, $e^a=E^a{}_i(t)dx^i$, let $M=\dot E E^{-1}=S+A$ with $S$ symmetric and $A$ skew. Cartan torsion-free equations and metric compatibility give

$$
\omega^a{}_0=S^a{}_b e^b,\qquad
\omega^a{}_b=-A^a{}_b\,dt.
$$

Indeed $de^a=M^a{}_b dt\wedge e^b$ and the two connection terms subtract $S$ and $A$; $de^0+\omega^0{}_a\wedge e^a=0$ by symmetry of $S$. For the general time-gauge coefficient of coframe velocities at a point, the normal derivative replaces $\dot E$ by its lapse/shift version; lapse cancels against the volume factor in the kinetic term, and spatial/lapse/shift terms without coframe velocities belong to the Hamiltonian. This local coefficient follows also from the spatial frame postulate in a zero-shift chart at the point; the synchronous example is an explicit nonzero exact witness. No unrestricted boundary or boost gauge fixing is inferred.

For a Weyl field let $\chi=h^{1/4}\psi$, where $h$ in this density power denotes $\det(h_{ij})$, and use the independent Grassmann conjugate $\bar\chi$. In the symmetric time kinetic term the even density derivatives cancel. Spatial rotations act by an anti-Hermitian spin generator $\rho(A)$, and boost generators are Hermitian in this time pairing, so only the rotational velocity connection contributes to the symmetric normal kinetic term. The velocity one-form (suppressing the spatial integral) is

$$
\Theta=P^{ij}\delta h_{ij}
+\frac i2(\bar\chi\delta\chi-\delta\bar\chi\,\chi)
-i\bar\chi\rho(\operatorname{skew}(\delta E E^{-1}))\chi.
$$

Here $P$ is the symmetric mechanical ADM momentum from the gravitational action; sum the spin term over all Weyl fields. Yang–Mills and Higgs canonical terms are added independently. Define a skew, even spin density $J$ by $\langle J,A\rangle=-i\bar\chi\rho(A)\chi$, with $\langle X,Y\rangle=\mathrm{tr}(X^{\mathsf T}Y)$. This is a dual definition, not an inserted interaction.

## P1-SR.02 — Frame moment map and momentum shift

Because $\delta h=\delta E^{\mathsf T}E+E^{\mathsf T}\delta E$, the coframe momentum is

$$
\boxed{\Pi=2EP+JE^{-\mathsf T},\qquad
\operatorname{skew}(\Pi E^{\mathsf T})=J.}
$$

Under an infinitesimal frame rotation $\delta E=A E$, $\delta\chi=\rho(A)\chi$, the metric term vanishes and the fermion kinetic moment is $+i\bar\chi\rho(A)\chi=-\langle J,A\rangle$. Thus the total pulled-back one-form annihilates the vertical frame directions. This identifies the shifted rotational constraint, rather than imposing $\operatorname{skew}(\Pi E^{\mathsf T})=0$ on matter.

Choose the local positive symmetric section $E=\sqrt h$ relative to a coordinate frame. Then $\delta E$ is symmetric and $\delta h=E\delta E+\delta E E$. The shift $Z$ is the unique symmetric solution of

$$
\boxed{EZ+ZE=\operatorname{sym}(JE^{-1}).}
$$

In an eigenbasis $E=\operatorname{diag}(e_1,e_2,e_3)$ with $e_i>0$,

$$
Z_{ij}=\frac{J_{ij}(e_j^{-1}-e_i^{-1})}{2(e_i+e_j)}.
$$

The positive denominators prove uniqueness pointwise. The canonical metric momentum in this chosen section is $P_{\rm can}=P+Z$. The canonical half-density bracket is $\{\chi_\alpha,\bar\chi_\beta\}_D=-i\delta_{\alpha\beta}$ (with spatial delta in fields), as in P1-CH. The one-form has the canonical split in $(h,P_{\rm can},\chi,\bar\chi)$, **not** generally in $(h,P,\chi,\bar\chi)$. Example with $E=\operatorname{diag}(2,3,5)$ and $J_{12}=1$ as an exact coefficient witness: $Z_{12}=-1/60$; isotropic $E$ gives $Z=0$ at that point but does not force the curvature below to vanish.

## P1-SR.03 — Nonflat metric-space rotation connection

On coframe space let $M=dE E^{-1}$, $A=\operatorname{skew}M$, $S=\operatorname{sym}M$ and $B=-A$. Here $d$ is the exterior derivative on the **space of coframes**, not spacetime. Right Maurer–Cartan gives $dM=M\wedge M$. For two variations, transpose shows the commutators of two symmetric or two skew matrices are skew, while mixed pairs are symmetric. Hence

$$
dA=A\wedge A+S\wedge S,\qquad
\boxed{\mathcal F_B=dB+B\wedge B=-S\wedge S.}
$$

Under $E'=R E$, $B'=RBR^{-1}-dR\,R^{-1}$, so this is precisely the local rotation connection with the inherited derivative convention. The curvature is generally nonzero even though the torsion-free spacetime connection was used. Explicit exact witness: $E=\operatorname{diag}(2,3,5)$ with symmetric section variations $X,Y$ in the computational certificate gives

$$
\mathcal F_B(X,Y)=
\begin{pmatrix}
0&133/1800&-47/300\\
-133/1800&0&-19/60\\
47/300&19/60&0
\end{pmatrix}.
$$

The spin lift preserves commutators and the curvature is not an independent Yang–Mills field.

## P1-SR.04 — Mechanical gravitational bracket and Hamiltonian correction

Let $q^I$ be independent metric coordinates (with the corresponding symmetric-index pairing) in the section, $B=B_I dq^I$. Write $\alpha_I=i\bar\chi\rho(B_I)\chi$, so $P_I=P_{\mathrm{can},I}-\alpha_I$. For even fermionic bilinears the reduced odd bracket gives

$$
\{\bar\chi M\chi,\bar\chi N\chi\}_D=-i\bar\chi[M,N]\chi.
$$

It follows by expanding the two odd left derivatives; the finite certificate implements the exterior algebra rather than replacing spinors by commuting variables. Consequently,

$$
\boxed{
\{P_I,P_J\}_D=
\partial_I\alpha_J-\partial_J\alpha_I+\{\alpha_I,\alpha_J\}_D
=i\bar\chi\rho(\mathcal F_{B,IJ})\chi.
}
$$

The companion mixed brackets are $\{P_I,\chi\}_D=\rho(B_I)\chi$ and $\{P_I,\bar\chi\}_D=-\bar\chi\rho(B_I)$ from the same bilinear moment identity. For field variables the pointwise bracket has the spatial delta (the section depends only on the local metric); the finite witness proves its coefficient can be nonzero. Internal gauge transformations commute with this spin lift, so the spin shift is an internal singlet. This does not compute the whole deformation bracket with spatial derivatives.

In the canonical metric chart the gravitational kinetic term of REV.004 must use $P=P_{\rm can}-Z$:

$$
\mathcal H_{\mathrm{ADM,kin}}=
\frac{2\kappa}{\sqrt{\det h}}
\left[(P_{\rm can}-Z)_{ij}(P_{\rm can}-Z)^{ij}
-\frac12(\operatorname{tr}_h(P_{\rm can}-Z))^2\right].
$$

The bilinear cross term and the quadratic-in-$Z$ term are dictated by the chart change; they are not new phenomenological interactions. In the mechanical chart one must instead keep the noncanonical bracket (and mixed spin bracket). Both descriptions are equivalent at the level of this local kinetic symplectic reduction.

## P1-SR.05 — Remaining acceptance gates

The split chart assumption is now refined, not discarded: a Darboux chart exists locally after momentum shift. The complete $\{H_{\rm tot}[N],H_{\rm tot}[M]\}_D$ still requires the spatial Weyl kinetic term, its functional metric/spin-connection variation, mixed gravitational terms in this corrected chart, internal and frame moment generators, supported smearing/boundary differentiability and global gluing. Independent connection, full boost reduction, anomalies and microscopic emergence are separate. No Phase I or GCI advancement.

Replay:
```sh
cd computational/rev-p1-symplectic
python certificate.py --check results.json
cd ../..
(cd formal/lean-4.19 && lake env lean rev-p1-symplectic/SpinReduction.lean)
sha256sum -c docs/reverse-reconstruction/SHA256SUMS
```

[Exact certificate](../../computational/rev-p1-symplectic/results.json), [Lean](../../formal/lean-4.19/rev-p1-symplectic/SpinReduction.lean), [kernel log](../../formal/logs/rev-p1-symplectic.log), [LaTeX](../../manuscripts/reverse-reconstruction/TFT_P1_Spin_Symplectic_Reduction.tex), [PDF](../../manuscripts/reverse-reconstruction/TFT_P1_Spin_Symplectic_Reduction.pdf). Lean covers local algebraic, matrix and derivative kernels, not the unrestricted symplectic/functional theorem.
