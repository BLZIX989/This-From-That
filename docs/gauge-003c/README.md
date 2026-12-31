# TFT-GAUGE-003C — Pair-insertion spectral sum rules and excitation-selection obligations

Working checkpoint, Dec. 30, 2026. Original FM.34/MS.09 covariant exchange, GAU.026–029 neutral matched characters and GAU2.009–012 hopping retained. Both independently merged GAUGE-003B proofs are authoritative at their respective scopes: PR27 (qualified references **PR27:G3B.001–013**) gives the strict pair gap \(r=1/20724481\) in units \(J_{\rm ex}\) and the microscopic ground-state Feshbach bound; PR28 (**PR28:G3B.001–020**) gives strict ordering against every nonmaximal pattern, full-graph star/matching bounds and pair spectral equivalences. The two G3B namespaces must be qualified by PR number; historical identifiers are not renumbered. See [PR27](../gauge-003b/README.md) and [PR28](../gauge-003b-maximal/README.md). This checkpoint establishes spectral measure identities for the complete H2 spin-inclusive Hilbert space, not the full microscopic H response or an isolated color dispersion.

## 1. Exact physical pair-insertion frame (G3C.001–004)

Let \(K=\sum_{\{i,j\}}\mathbf S_j\cdot R_{ji}\mathbf S_i\) so that \(H_2=J_{\rm ex}(K-28800I)\). Let \(\rho_0\) be any density operator supported on its actual ground eigenspace at dimensionless energy \(e_0=\inf\sigma K\), which is all-spin-two by GAUGE-003B. No coherent spin assumption. Let \(U_2:V_2\to(\mathbb C^2)^{\otimes4}\) and \(U_{1,c}:V_1\to(\mathbb C^2)^{\otimes4}\) for \(c=1,2,3\) be the exact local representation embeddings from the original character decomposition. The latter carry distinct nontrivial V4 characters. Each spin-one highest weight is the normalized four-term one-down character sum; subsequent weights are obtained by spin lowering.

Choose the isometry \(W:V_2\to V_1\otimes V_1\) into the highest total spin-two summand (the second factor is an auxiliary mathematical index, not a new microscopic degree of freedom). With spin-one generators \(L,R\) on the first and second factors respectively,

$$ W^\dagger W=I_5,\qquad (L^a+R^a)W=WS^a,\qquad
W^\dagger L^a W=W^\dagger R^a W=\tfrac12 S^a. $$

Choose an orthonormal auxiliary spin basis \(|m\rangle\), \(m=-1,0,1\), and set \(A_m=(I\otimes\langle m|)W:V_2\to V_1\). Then \(\sum_m A_m^\dagger A_m=I_5\). On the original four-spin orbit define \(D_{c,m}=U_{1,c}A_m U_2^\dagger\). These are fully supported on the original orbit Hilbert spaces. For a same-tetrahedron distinct orbit pair \(p=(i,j)\) define

$$O_{p,c,mn}=D_{c,m}^{(i)}D_{c,n}^{(j)}.$$

Each product is gauge neutral: the two identical V4 character factors square to one. This is an observable insertion, not a modification to the Hamiltonian. Charge neutrality here is the original finite gauge neutrality, not an identification of a physical QCD fundamental gauge charge. The source family has nine spin components per label. Treating the auxiliary indices as an orthonormal frame (sum, not arbitrary ninefold multiplication of weights), one has

$$\sum_{mn}O_{p,c,mn}^\dagger O_{p,d,mn}
=\delta_{cd}P_{2,i}P_{2,j}.$$

Exact checks use the original 16-dimensional spin spaces: each local character is verified by all four V4 translations; spin-isometry columns and their orthogonality are verified exactly.

## 2. Spectral measures, exact internal triplication and nonzero visibility (G3C.005–007)

On each fixed pair block, H2 acts as \(H_{\rm spin,p}\otimes I_3\). At H2 define the dimensionless resolved matrix spectral measure

$$\mu_{p,cd}(I)=\sum_{mn}\operatorname{Tr}\big[\rho_0 O_{p,c,mn}^\dagger
 {\bf1}_I(K-e_0) O_{p,d,mn}\big].$$

Here \(I\) is a Borel energy interval and \({\bf1}_I\) is a spectral projector; the source maps act on the original atomic Hilbert space. The spin maps for each label are identical, and distinct multiplicity sectors are orthogonal and invariant. Thus

$$\mu_{p,cd}=\delta_{cd}\mu_p,\qquad
\mu_p\geq0,\quad \mu_p(\mathbb R)=1.$$

Equivalently the Stieltjes resolvent of the nine-component source frame is diagonal and has identical diagonal entries for all three labels. Different fixed pair locations have zero cross-response at this order (the local spin assignments differ and H2 preserves them); this is precisely why there is no derived spatial dispersion at H2. Because the source lands in the exact spin-one paired block, PR27:G3B.007 proves

$$\operatorname{supp}\mu_p\subset [r,\infty),\qquad r=1/20724481.$$

Physical excitation energies, relative to the actual atomic ground, are \(J_{\rm ex}\omega\). In particular the response has nonzero weight and a positive threshold without constructing a coherent state or asserting that a single component couples to the lowest eigenstate. There may be spectral weight only above the actual pair-sector minimum.

## 3. First moment is class-blind in a symmetric ground ensemble (G3C.008–009)

Write \(V_i=\sum_{k\sim i}\mathbf S_k\cdot R_{ki}\mathbf S_i\). Depolarization gives \(\langle V_i\rangle_0\leq0\) since \(\rho_0\) minimizes K (same spin-two sector). The lowering channel obtained from W multiplies spin expectations and correlations involving the selected site by one half. The paired vertices are nonadjacent, so each incident term is changed once. By taking the energy expectation of the normalized inserted state,

$$m_{1,p}=\int\omega\,d\mu_p(\omega)=-\tfrac12\langle V_i+V_j\rangle_0.$$

The exact star minimum for four spin-two neighbors and spin-two center is -18 (rotate the four leaf frames independently for the star only; maximum neighbor total spin 8). Consequently \(r\leq m_{1,p}\leq18\) for **any** actual ground density and pair. The normalized finite ground projector is invariant under the verified geometric/deck symmetries, which act transitively on the 3600 orbit vertices, even if individual ground states break such symmetries. For this ensemble, \(\langle V_i\rangle_0=2e_0/3600\), since \(\sum_i V_i=2K\). Using PR28:G3B.014 coarse full-spin lower and upper bounds after removing the constant shift, \(-32400\le e_0\le-10800\). Therefore

$$6\leq m_{1,T}=m_{1,C}=-2e_0/3600\leq18.$$

The excitation classes (distance 5 among 5400 positions and distance 8 among 3600 positions) cannot be selected by this mean-energy sum rule. Equality of means is not equality of the lowest spin excitation energies, full spectra or resolvents. A nonsymmetric ground vector need not give the class equality; the equality refers explicitly to the invariant ensemble.

## 4. Exact second moment locates the missing correlation (G3C.010–012)

Temporarily keep the auxiliary spin factors of W as a bookkeeping device, and write \(W_p=W_iW_j\) (spectators untouched). Let \(K_p\) be the original K with selected spins one, tensored with identity on auxiliaries; \(B_i^a=\sum_{k\sim i}(R_{ki}^T\mathbf S_k)^a\) in the original local frame. On this enlarged output space define \(\widetilde V_i=\sum_a R_i^a B_i^a\), with \(R_i^a\) the auxiliary spin-one generator, not the bond transporter; likewise for j. The exact intertwining relations on each incident edge give

$$ K_p W_p-W_p K=-(\widetilde V_i+\widetilde V_j)W_p.$$

As \((K-e_0)\rho_0=0\), applying the identity to each ground vector and taking squared norms yields

$$m_{2,p}=\int\omega^2\,d\mu_p
=\left\langle W_p^\dagger(\widetilde V_i+\widetilde V_j)^2W_p\right\rangle_0.$$

The isometry obeys a second exact identity (verified on all nine Cartesian components):

$$W^\dagger R^aR^bW
=\frac{\delta_{ab}}3 I+\frac{\{S^a,S^b\}}{12}
+\frac{i}{4}\sum_c\epsilon_{abc}S^c.$$

This follows independently by rotation covariance, the spin-one Casimir and the maximal-spin Clebsch-Gordan weights; no square-root approximation. Define \(D_i=\sum_{ab} [W_i^\dagger R_i^aR_i^bW_i] B_i^a B_i^b\). Distances 5 and 8 imply disjoint closed one-neighborhoods, so the two auxiliary star operators commute and the other local isometry is irrelevant to each self term. Their cross term pulls back to \(V_iV_j/4\). Hence

$$m_{2,p}=\langle D_i+D_j+\tfrac12V_iV_j\rangle_0.$$

Each auxiliary-spin star has spectrum contained in [-9,8] by the same recoupling argument (spin-one center, at most spin-eight leaves). Thus \(\|\widetilde V_i+\widetilde V_j\|\le18\) and \(m_{2,p}\le324\). For the invariant ground ensemble all local self terms are equal, so

$$m_{2,T}-m_{2,C}
=\tfrac12\left(\langle V_iV_j\rangle_{0,T}-\langle V_iV_j\rangle_{0,C}\right).$$

In that ensemble the means are the same, so this is also half the difference of the connected exchange-energy correlations. The right side is not evaluated here; nonzero difference is sufficient to distinguish the two creation-response measures, but cannot alone order the two ground excitation energies.

## 5. Quantitative visible excitation weight (G3C.013–014)

From positivity, normalization, \(m_2\le324\), and the strict threshold, Markov's inequality gives the following rigorous weight bound for any pair/label and any actual ground density:

$$\mu_p([r,L])\ge1-324/L^2\qquad (L\ge18).$$

Thus at least \(3/4\) of the normalized spectral weight is at or below \(36J_{\rm ex}\) and at least \(7/16\) is at or below \(24J_{\rm ex}\), with no weight below \(rJ_{\rm ex}\). Also a nonempty accessible spectral support exists in \([r,18]\) in dimensionless units since the first moment is at most 18. These are certified bounds, not actual pole positions, widths, residues of individual eigenstates or a derived color mass. At U=kappa=1, J/a^2=5/8; threshold/a^2 is at least 5/165795848, and the two weight-window cutoffs are 22.5 and 15 in units of a^2. No thermodynamic or continuum bound is asserted.

The exact computational certificate checks the W intertwiner, the physical local source frames, the second-moment identity, and the single-bond defect operator equation, and reproduces an illustrative spin-two dimer singlet whose spin-one-lowered edge response has all weight at 3 in units of J. Two independent such dimers yield first and second moments 6 and 36. These checks validate the algebra on a small exact example, not the 3600-spin eigenvalues.

## 6. Ordered next proof obligations (G3C.015–018)

**First, relative excitation energies and visibility.** The two symmetry classes are fully spin-inclusive Hamiltonians \(K_T,K_C\). Derive certified enclosures of \(E_T-e_0,E_C-e_0\) with error smaller than their separation, using bounds that cancel the common vacuum background rather than subtracting coarse extensive energy intervals. A possible controlled starting point is a hierarchy of finite-region density matrices with consistency constraints and the original nonflat transports, or variational tensor-network trial bounds paired with rigorous lower bounds. The hierarchy must explicitly bound truncation/error and must not assume the sign of \(E_T-E_C\). Determine whether the lowest candidate energy is visible to the original insertion operators by computing its spectral projector weight \(\sum_{mn}\operatorname{Tr}(\rho_0 O^\dagger P_{\rm low}O)\); the first/second moment constraints above cannot establish that particular pole's residue. As an intermediate diagnostic, calculate the invariant ground star-star correlations at distances 5 and 8 and use the exact second-moment difference formula. Equality of a finite number of moments is not equality of spectra. For bounds on support, a moment hierarchy must use positive Hankel and localizing matrices; actual ground expectations remain an input to be bounded.

**Second, spectral isolation.** A class separation alone is insufficient. Define the candidate full H2 spectral cluster independently of its multiplicities, verify positive separation from *all* other physical atomic sectors, including spin-two excitations, multipair and spin-zero states, and determine its rank, symmetry representation and source residues. PR27's gap only separates pairs from the absolute ground energy; neither it nor the PR28 sector theorem establishes an isolated excited cluster. If no isolated cluster exists, test a stable pole/resonance by a retarded response rather than asserting a band projector.

**Third, spin-resolved fourth order.** Use the original normalized energy-independent fourth-order expression (GAUGE-003A/GAUGE-002), including folded-energy terms, on the actual selected H2 projectors. The 4800 connected base-edge support sets remain. Compute the full four-hop spin-weight matrices plus leakage to all competing configurations, not just the spin-suppressed transfer. Local spectral estimates and finite-volume projection/remainder bounds must justify perturbation before extrapolation. Quantify nontrivial propagation, splitting and leakage; distinguish source response at H2 from the full microscopic retarded resolvent. Derive uniform control under refinement separately.

**Fourth, gauge dynamics and physical identification.** Only after those checks, seek a nontrivial local generator/Gauss constraint algebra, collective link dynamics and Ward identities. Establish transformations of physical excitations, not just a gauge-neutral multiplicity algebra; an exact neutral triplet in an H2 block is not by itself the fundamental representation of a dynamical non-Abelian gauge field. The Yang–Mills action, coupling, locality, continuum limit, chirality/anomalies and QCD quantitative matching remain open.

No higher GCI milestone, no GRSM.B11 closure, no Lean kernel verification, no full many-body spectrum or fourth-order cluster matrix execution. Preserve the two original GAUGE-003B proof namespaces separately; exact scripts/results are restored by matching their registered source hashes. The historic PR28 archived computational README retains its original invocation; its restored replay is `python computational/gauge-003b-maximal/certificate.py --check computational/gauge-003b-maximal/results.json`. PR27 keeps the original path and dedicated workflow. All new identifiers G3C.001–018 are separate from both historic namespaces.
