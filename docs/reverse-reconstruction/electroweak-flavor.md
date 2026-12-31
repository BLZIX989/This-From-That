# TFT-REV-003 — Electroweak breaking, mass matrices and flavor

The reference action is a physical input, not the TFT microscopic action. Use natural units, signature \((-+++)\), \(Q=T_3+Y\), \(T_a=\sigma_a/2\), \(Y_H=1/2\), positive \(g,g'\), three observed families, and the minimal renormalizable Higgs doublet. We use the convention \(V=-\mu^2 H^\dagger H+\lambda(H^\dagger H)^2\), with \(\lambda>0\); in discussing branches the signed coefficient \(\mu^2\) may be nonpositive. The scalar kinetic term is \(-(D_\mu H)^\dagger D^\mu H\). All mass formulas are tree-level, in a fixed field normalization. Quantum renormalization, pole-mass conversion, calibrated values, vacuum expectation values in other schemes and microscopic selection are not proved here.

## REV.21 — Potential and vacuum theorem

Local gauge invariance permits the scalar invariant \(X=H^\dagger H\geq0\). With only one commuting doublet the antisymmetric invariant \(H^T i\sigma_2H\) is zero. A gauge-invariant, nonderivative, renormalizable potential (up to an additive constant) is \(V(X)=-\mu^2 X+\lambda X^2\). This is a classification in the stated field/degree class, not a derivation of its coefficients. For \(\lambda>0\), complete the square:

\[
V(X)=\lambda\left(X-\frac{\mu^2}{2\lambda}\right)^2-\frac{\mu^4}{4\lambda}.
\tag{REV.21}
\]

For \(\mu^2>0\) the unique minimum in \(X\) is \(X_0=\mu^2/(2\lambda)=v^2/2\), with \(v^2=\mu^2/\lambda\). For \(\mu^2\leq0\) both terms of the uncompleted potential are nonnegative at \(X\geq0\), and equality requires \(X=0\); the origin is the unique minimum. For \(\lambda=0\) boundedness and flat directions must be treated separately, and \(\lambda<0\) gives an unbounded potential in this class. Thus symmetry allowance does not imply the broken phase. The two allowed positive-quartic branches are a first dynamical nonselection example.

## REV.22 — Scalar Hessian and radial vertices

Write \(H=(\pi_1+i\pi_2,\,v+h+i\pi_3)^T/\sqrt2\). The kinetic term gives four real canonical scalar coordinates. Then \(X=(v^2+2vh+h^2+\sum_a\pi_a^2)/2\), and using REV.21,

\[
V=-\frac{\lambda v^4}{4}
+\lambda\left(vh+\frac{h^2+\pi_1^2+\pi_2^2+\pi_3^2}{2}\right)^2 .
\tag{REV.22a}
\]

The first derivatives at the origin vanish. The Hessian is \(\operatorname{diag}(0,0,0,2\lambda v^2)\) in \((\pi_1,\pi_2,\pi_3,h)\). Restricting to the radial direction gives \(V=V_0+\lambda v^2 h^2+\lambda v h^3+\lambda h^4/4\). Therefore \(m_h^2=2\lambda v^2\), \(V'''(0)=6\lambda v\) and \(V''''(0)=6\lambda\); action interaction signs are the negatives of the potential terms. The three zero eigenvectors are tangent to the reference gauge orbit. In the gauged theory they are gauge-dependent coordinates of massive vectors, not three physical massless Goldstone particles.

## REV.23 — Stabilizer and orbit

For every doublet \(H\ne0\), construct the special-unitary matrix with second column \(H/\sqrt{H^\dagger H}\) and first column \((\overline H_2,-\overline H_1)^T/\sqrt{H^\dagger H}\). Its columns are orthonormal with determinant one; its adjoint rotates \(H\) to \((0,\sqrt X)^T\). For \(H_0=(0,v/\sqrt2)^T\), a Hermitian infinitesimal generator \(a_1T_1+a_2T_2+a_3T_3+bY_H\) annihilates \(H_0\) exactly when \(a_1=a_2=0\) and \(a_3=b\). Thus its Lie-algebra stabilizer is

\[
\mathfrak h_{\rm vac}=\mathbb R(T_3+Y_H),\qquad
\dim_{\mathbb R}\mathcal O_{H_0}=4-1=3 .
\tag{REV.23}
\]

This is a local stabilizer statement; the allowed global quotients remain those of REV.13.

## REV.24 — Full gauge mass Hessian

In the reference covariant derivative \(D_\mu=\partial_\mu-i(gT_aW_\mu^a+g'Y_H B_\mu)\), apply the connection to the constant \(H_0\):

\[
(gT_aW_\mu^a+g'Y_HB_\mu)H_0
=\frac{v}{2\sqrt2}
\begin{pmatrix}g(W_\mu^1-iW_\mu^2)\\-gW_\mu^3+g'B_\mu\end{pmatrix}.
\]

The mass term in the Lagrangian is the negative of its Lorentz-contracted squared norm. Writing it as \(-A_\mu^TM^2 A^\mu/2\) for real \(A=(W^1,W^2,W^3,B)\) yields

\[
M^2=\frac{v^2}{4}
\begin{pmatrix}
g^2&0&0&0\\0&g^2&0&0\\
0&0&g^2&-gg'\\0&0&-gg'&g'^2
\end{pmatrix}.
\tag{REV.24}
\]

The neutral block is the outer product of \((g,-g')\) with itself times \(v^2/4\); its rank is one. The independent null direction is \((g',g)\), with orthogonal massive direction \((g,-g')\). With \(W^\pm=(W^1\mp iW^2)/\sqrt2\), \(m_W^2=g^2v^2/4\); \(m_Z^2=(g^2+g'^2)v^2/4\) and \(m_A^2=0\). For positive couplings and \(v>0\), the full real block has rank three. These are mass parameters in the classical quadratic reference action, not a measured microscopic spectrum.

## REV.25 — Neutral rotation, electric coupling and tree rho

Let \(d=\sqrt{g^2+g'^2}\), \(c_W=g/d\), \(s_W=g'/d\). Normalize the orthogonal eigenvectors by defining \(Z=c_W W^3-s_WB\), \(A=s_WW^3+c_WB\). Substitution into \(gT_3W^3+g'YB\) gives

\[
gT_3W^3+g'YB=eQA+d(T_3-s_W^2Q)Z,\qquad e=\frac{gg'}{d}.
\tag{REV.25a}
\]

Electric coupling is vectorlike for the reconstructed charges of REV.11; the axial neutral coupling remains distinct. With \(m_Z^2 c_W^2=g^2v^2/4\),

\[
\rho_{\rm tree}=\frac{m_W^2}{m_Z^2 c_W^2}=1 .
\tag{REV.25b}
\]

The equality belongs to the one-doublet tree reference. Extra scalar representations or loop corrections can change it. Neither \(e\) nor the weak angle is fixed by charge ratios.

## REV.26 — Higgs-vector interactions

In unitary gauge replace \(v\) by \(v+h\) in the vector mass term. Hence

\[
\mathcal L_{\rm mass+int}
=-m_W^2(1+h/v)^2 W_\mu^+W^{-\mu}
-\tfrac12m_Z^2(1+h/v)^2 Z_\mu Z^\mu .
\tag{REV.26}
\]

Expanding gives coefficient \(2m_W^2/v\) in the \(hW^+W^-\) interaction and \(m_Z^2/v\) in \(hZZ\), with negative Lagrangian signs; functional differentiation of the two identical Z fields produces \(2m_Z^2/v\). The corresponding two-Higgs coefficients are \(m_W^2/v^2\) and \(m_Z^2/(2v^2)\) before factorials. This mass-vertex relation is an additional fourth-derivative source test, not simply the common-cone relation.

## REV.27 — Yukawa masses and diagonalization

Under the representation conditions of REV.11, the three-generation Yukawa Lagrangian is

\[
{\cal L}_Y=-\bar Q_L\widetilde H Y_u u_R-\bar Q_L H Y_d d_R
-\bar L_L H Y_e e_R+\mathrm{h.c.},\qquad
\widetilde H=i\sigma_2H^* .
\tag{REV.27a}
\]

Choose \(H=(0,(v+h)/\sqrt2)^T\). Then \(M_f=vY_f/\sqrt2\) and the radial Higgs coupling is \(M_f/v\). For a complex square matrix \(Y\), diagonalize the positive Hermitian \(Y^\dagger Y\) by an orthonormal eigenbasis \(V\) with eigenvalues \(s_i^2\ge0\) (finite-dimensional spectral theorem). For \(s_i>0\), define \(u_i=Yv_i/s_i\): the inner product of two such vectors is \(\delta_{ij}\). Complete their span by an orthonormal basis of the orthogonal complement of the image; the zero singular eigenvectors are precisely the kernel of \(Y\). The resulting unitary \(U\) satisfies \(U^\dagger YV=\operatorname{diag}(s_i)\), including rank-deficient cases. With \(f_L=U f_L^{m}\), \(f_R=V f_R^{m}\),

\[
U^\dagger M_fV=\operatorname{diag}(m_i),\qquad
m_i=\frac{vs_i}{\sqrt2}\ge0,\qquad
U^\dagger(M_f/v)V=\frac{\operatorname{diag}(m_i)}{v}.
\tag{REV.27b}
\]

The finite spectral theorem and orthonormal completion are imported mathematics; the factorization implications are proved in Lean. A complex exact three-by-three example is independently constructed and checked. No Yukawa singular value is thereby predicted.

## REV.28 — Flavor mixing and absence of tree-level neutral flavor change

The charged current contains \(\bar u_L\gamma^\mu d_LW^+_\mu\) (overall \(g/\sqrt2\)). In mass coordinates it becomes \(\bar u_L^m\gamma^\mu V_{\rm CKM}d_L^m W^+_\mu\), where

\[
V_{\rm CKM}=U_u^\dagger U_d,\qquad
V_{\rm CKM}V_{\rm CKM}^\dagger=V_{\rm CKM}^\dagger V_{\rm CKM}=\mathbf1.
\tag{REV.28}
\]

The identities follow by inserting \(U_dU_d^\dagger=\mathbf1\) or \(U_uU_u^\dagger=\mathbf1\). Neutral gauge generators are proportional to the identity in each fixed flavor/charge sector, so \(U_f^\dagger(q\mathbf1)U_f=q\mathbf1\), and REV.27 simultaneously diagonalizes the Higgs coupling. This proves absence of tree-level neutral flavor-changing couplings in this reference class, not absence of loop-induced transitions. The minimal renormalizable model has no right-handed neutrino mass term; a neutrino extension is a separate reference input, not an inferred fourth Yukawa sector.

## REV.29 — Invariant phase and nonselection

A generic \(n\times n\) unitary matrix has \(n^2\) real parameters: \(n(n-1)/2\) angles and \(n(n+1)/2\) phases. With nondegenerate quark masses, independent up/down mass-state rephasings remove \(2n-1\) phases because simultaneous common phase is inert. This leaves \(n(n-1)/2\) angles and \((n-1)(n-2)/2\) physical phases; for \(n=3\), three angles and one phase. Degeneracies permit further rotations so this count is generic, not global. Invariance follows directly for the quartet

\[
J=\operatorname{Im}(V_{11}V_{22}V_{12}^*V_{21}^*).
\tag{REV.29}
\]

The row and column phases cancel in pairs. A product of three unitary plane rotations with \((c_{12},s_{12})=(3/5,4/5)\), \((c_{23},s_{23})=(5/13,12/13)\), \((c_{13},s_{13})=(12/13,5/13)\) and phase \(\delta=\pi/2\) gives the exact nonzero witness \(J=20736/371293\). This is not an empirical fit. Choosing identity flavor rotation gives \(J=0\) with the same gauge and scalar terms. Likewise arbitrary distinct positive Yukawa singular values can be rescaled without changing gauge symmetry or hypercharge ratios. These are explicit nonselection countermodels: symmetry, anomaly cancellation and a common cone do not determine flavor parameters.

## REV.30 — Low-energy matching and independent inputs

At external momenta small relative to \(m_W\), neglect the W kinetic operator to leading order. In mostly-plus convention its mass and current terms are \(-m_W^2W^+_\mu W^{-\mu}-(g/\sqrt2)(W^+_\mu J^{-\mu}+W^-_\mu J^{+\mu})\) up to current sign convention. Stationarity gives \(W^\pm=-gJ^\pm/(\sqrt2m_W^2)\). Substitution gives \(+g^2 J^+_\mu J^{-\mu}/(2m_W^2)\) in this signature; equivalently the sign flips with metric convention. With chiral currents defined using \(P_L=(1-\gamma_5)/2\), converting each current to the conventional \((1-\gamma_5)\) current divides the coefficient by four:

\[
\frac{G_F}{\sqrt2}=\frac{g^2}{8m_W^2}=\frac{1}{2v^2},
\qquad v=(\sqrt2G_F)^{-1/2}.
\tag{REV.30}
\]

The physical Fermi constant is an independently measured input and its equality to this expression receives electroweak radiative corrections in a specified scheme. No numerical calibration or precision rule is invented. A future TFT source calculation must independently recover the scalar potential, projected mass matrices, normalized current and Higgs vertices, flavor invariants and the dimensionful conversion. Matching only the quadratic reference kernel is insufficient.

Reference: Particle Data Group, Electroweak Model and Constraints on New Physics (2024), https://pdg.lbl.gov/2024/reviews/rpp2024-rev-standard-model.pdf. Convention differences (including the quartic normalization) are explicitly fixed above.
