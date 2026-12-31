> **Register scope:** this is the independent PR #28 checkpoint (G3B.001–020). The original PR #27 checkpoint and its different G3B.001–013 identifiers are preserved at [gauge-003b-pair-bound](../gauge-003b-pair-bound/README.md). Refer to the PR number when citing overlapping identifiers.

# TFT-GAUGE-003B — Spin-inclusive microscopic selection and paired-vacuum obstruction

Working checkpoint, Dec. 30, 2026. The original FM.34/EX.03 Hamiltonian, CAL.524 transporter and GAU.026–029 local representation decomposition are unchanged. GAU2.009–012 and both GAUGE-003A investigations remain valid at their stated scopes. This is a finite-volume ground-sector theorem for the **complete spin-inclusive second-order atomic Hamiltonian**, not a diagonalization of its all-spin-two interacting ground multiplet, a theorem of continuum selection, or an exclusion of color as a collective excitation.

## 1. Exact physical block structure (G3B.001–003)

Let \(G\) be the original 3600-node orbit lift, with 7200 undirected bonds. Write \(H_2=J_{\rm ex}(K-4|E|I)\), \(J_{\rm ex}>0\) including the factor \(a^2\), where

$$K=\sum_{\{i,j\}}\mathbf S_j\cdot R_{ji}\mathbf S_i,\qquad [K,\mathbf S_i^2]=0.$$

Here \(R_{ji}\in SO(3)\) is exactly the original nonflat spin transporter, not reset to identity. Each local four-spin block decomposes as \(V_2\otimes {\bf 1}\oplus V_1\otimes(\chi_1\oplus\chi_2\oplus\chi_3)\oplus V_0\otimes{\bf 1}^{\oplus2}\), with the three nontrivial \(V_4\) characters as in GAUGE-001. In the atomic electric-uniform band, diagonal local gauge neutrality is the product-character constraint per tetrahedron. For a spin pattern \({\bf s}\), define \(r_x\) as its number of spin-one orbits at tetrahedron \(x\) and \(n_0\) its total spin-zero count. The neutral multiplicity is

$$ M({\bf s})=2^{n_0}\prod_x\frac{3^{r_x}+3(-1)^{r_x}}4.$$

This follows by Fourier character averaging, including \(r=0\). The sequence for \(r=0,\ldots,6\) is 1,0,3,6,21,60,183. Nonphysical patterns have \(M=0\); the spin-only operator can nevertheless be compared mathematically on every pattern (intermediate comparison patterns need not be physical). On each physical block

$$ K|_{\bf s}=K_{\bf s}\otimes I_{M({\bf s})},\qquad
K_{\bf s}\in{\rm End}\left(\bigotimes_i V_{s_i}\right). $$

Thus spin multiplicities do not split within a fixed spin assignment at second order. Each one-pair fixed location/character block has spin dimension \(9\,5^{3598}\), and all spin-two has dimension \(5^{3600}\), multiplicity one. The all-spin-two spin block is physical. All statements below use the entire spin Hilbert spaces, including arbitrary entanglement. Only the constant energy offset is dropped in comparing \(K_{\bf s}\).

## 2. Exact variational spin-increase principle (G3B.004–006)

Let \(E({\bf s})=\lambda_{\min}(K_{\bf s})\) and let \(\rho\) be any ground density operator in its spin block. Let \(e_i=\operatorname{Tr}(\rho K_i)\), where \(K_i\) is the sum of bonds incident on \(i\). Depolarizing site \(i\), that is replacing it by the normalized identity tensor its rest marginal, changes the energy to \(E({\bf s})-e_i\), since each spin generator is traceless. The variational principle gives \(e_i\leq0\).

For \(s_i=1\) embed \(V_1\) by the unique spin-one Clebsch–Gordan isometry \(W:V_1\to V_2\otimes V_1\). Write \(T^a=S_2^a\otimes I+I\otimes S_1^a\). On the selected subrepresentation, \(T^2=2I\); scalar contraction gives \(T\cdot (S_2\otimes I)=(2+6-2)/2=3I\). By spin-equivariance and uniqueness of the rank-one tensor-operator space on \(V_1\), the projected \(S_2^a\) is \(3/2\) times \(S_1^a\). Equivalently, this identity is verified directly for all three spin generators using the exact \(15\times3\) isometry in the executable certificate:

$$W^\dagger W=I_3,\qquad W^\dagger(S_2^a\otimes I)W=\tfrac32 S_1^a.$$

The trace-preserving map \(\Phi(\rho_i)=\operatorname{Tr}_{V_1}(W\rho_i W^\dagger)\) acts on the selected site and by identity on the remaining tensor factors. It leaves the rest marginal unchanged and multiplies the original incident-bond expectation by \(3/2\), irrespective of \(R_{ji}\) or the entanglement of \(\rho\). Therefore

$$ E({\bf s}^{i=2})\leq E({\bf s})+\tfrac12 e_i\leq E({\bf s}). $$

For \(s_i=0\), insert a spin-two maximally mixed state: incident energy is zero before and after the replacement, so the same weak inequality holds. These are comparisons of spectra, not physical transitions or newly inserted terms. Iterating proves \(E({\bf 2})\leq E({\bf s})\) for every \({\bf s}\).

## 3. Strictness on a connected triangle-free graph (G3B.007–009)

**Star nonvanishing lemma.** On a finite connected triangle-free graph with at least one edge, all local spins positive and arbitrary proper unitary-adjoint spin transports, every ground density operator for \(K\) has strictly negative incident-bond sum at every vertex.

Proof: suppose \(e_i=0\). Depolarizing \(i\) gives another ground state \(\sigma=I_i/d_i\otimes\tau\). Write

$$ K=I_i\otimes K_{\bar i}+\sum_{a=1}^3 S_i^a\otimes B_a,\qquad
B_a=\sum_{j\sim i}(R_{ji}^{T}\mathbf S_j)_a. $$

Since \(\sigma\) is supported at the ground energy \(E\), \((K-E)\sigma=0\). Taking the partial trace on \(i\) and then the trace against \(S_i^a\), whose trace Gram is invertible for positive spin, yields \((K_{\bar i}-E)\tau=0\) and \(B_a\tau=0\) for every \(a\). Consequently \(\tau\) is invariant under simultaneous rotations of all neighbors, in the separate transported frames. Indeed the \(B_a\) generate this diagonal rotation action; no assumption about spins on edges among other vertices is made. Haar averaging one vector operator on any neighbor \(j\), with the rest of an external edge untouched, makes its exchange expectation zero. There are no edges between neighbors of \(i\), by triangle-freeness; the edge to \(i\) already has zero expectation in the product state. Every incident edge of every neighbor therefore has zero expectation. Depolarize those neighbors, retaining ground status (each removed bond had zero expectation). Iterate by distance layers, using the same argument at each already depolarized parent. Previously depolarized factors remain maximally mixed and independent. Connectedness eventually gives the full product maximally mixed ground state with energy 0. But an antialigned two-site coherent trial state on any single bond, all other spins maximally mixed, has energy \(-s_i s_j<0\) in its adapted frame. Contradiction. This proves the lemma; triangle-freeness is essential to this argument.

For strict ordering, compare an arbitrary nonmaximal \({\bf s}\) with a pattern \({\bf p}\) containing a single nonmaximal site \(i\) and all other spins two, by applying the weak comparisons at all other sites. If \(s_i=1\) and \(E({\bf p})=E({\bf 2})\), the spin-increase inequality forces \(e_i=0\), and the upgraded channel state is an all-spin-two ground state with incident expectation \(3e_i/2=0\), contrary to the lemma. If \(s_i=0\), the inserted maximally mixed spin-two state would also be a ground state with incident expectation zero, again impossible. Hence

$$ \boxed{E({\bf 2})<E({\bf s})\quad({\bf s}\ne{\bf 2}).} $$

The reconstructed orbit lift is connected, four-regular and triangle-free. The proof works for its original spin rotations without flatness, time-reversal, Marshall signs or numerical eigenvalues. In particular, all absolute ground states of the physical second-order Hamiltonian are in the all-spin-two block. Define

$$ \delta_{\rm spin}=\min_{{\bf s}\ne{\bf 2},\,M({\bf s})>0}
\big[E({\bf s})-E({\bf 2})\big]>0. $$

This is a gap to competing local-spin sectors, not the full first excited spectral gap or a statement about the multiplicity of the all-spin-two ground eigenspace.

## 4. Explicit finite-volume lower bound (G3B.010–012)

The following extremely conservative bound avoids any claim of a numerically resolved full-system gap. For \(K_{\bf 2}\), each bond norm is 6, by spin addition. Therefore \(B=6|E|=43200\), \(W_0=2B=86400\) and \(0\preceq K_{\bf 2}-E\preceq W_0 I\), with \(E=E({\bf 2})\). The graph is connected bipartite with both parts of size 1800. A perfect matching exists (also constructed in the certificate); product spin-two singlets in edge-adapted frames give \(E\leq -10800\). Every unmatched edge joins separate dimers and has zero expectation. Thus a fully maximally mixed state has excess at least \(1/8\) in units \(W_0\).

Suppose an arbitrary density operator \(\sigma=I_i/5\otimes\tau\) has energy \(E+\epsilon\). Positivity and the norm bound give

$$\operatorname{Tr}[(K-E)^2\sigma]\leq W_0\epsilon.$$

The spin-two trace Gram is \(\operatorname{Tr}(S^a S^b)/5=2\delta_{ab}\). Expanding the square yields

$$2\sum_a\operatorname{Tr}(B_a^2\tau)\leq W_0\epsilon.$$

For a rotation \(U=\exp(-i\theta\,{\bf u}\cdot{\bf B})\) with \(\|{\bf u}\|=1\), choose \(|\theta|\leq\pi\) because these are integer-spin representations of \(SO(3)\). The spectral inequality \(|e^{-i\theta t}-1|\leq|\theta t|\) and Hilbert–Schmidt Cauchy–Schwarz yield

$$\|(U-I)\sqrt\tau\|_2\leq\pi\sqrt{W_0\epsilon/2},
\qquad \|U\tau U^\dagger-\tau\|_1\leq2\pi\sqrt{W_0\epsilon/2}.$$

As in the lemma, the rotation average makes every edge leaving the neighbor set traceless in one endpoint, and triangle-freeness excludes internal neighbor edges. The bond to \(i\) has expectation zero already. Hence every edge incident on a neighbor of \(i\) has absolute exchange expectation at most \(6(2\pi)\sqrt{W_0\epsilon/2}\). This also holds for mixed \(\tau\).

Start from a state product maximally mixed at root \(i\). Simultaneously depolarize all vertices in the next distance layer. At least one already-depolarized parent exists for every newly depolarized vertex, and previous parents remain product with the rest. All removed edges have the preceding expectation bound; count each at most once. For \(t=\epsilon/W_0\in[0,1]\) the next excess satisfies

$$t'\leq t+2\pi B\sqrt{t/2}\leq C\sqrt t,\qquad C=1+6B=259201.$$

The exact calculation finds all 3600 roots have eccentricity 16, so \(D=16\) rounds suffice. The final state is fully maximally mixed, so \(1/8\leq t_D\leq C^2 t_0^{1/2^D}\). Thus any initial state product maximally mixed at a root satisfies \(\epsilon_0\geq W_0(8C^2)^{-2^D}\).

For any single spin-one defect, let \(\delta=E({\bf p})-E({\bf 2})\). The amplification inequality gives \(-e_i\leq2\delta\); inserting a fully mixed spin-two site instead of that spin-one site, keeping its rest marginal, produces excess \(\epsilon_0=\delta-e_i\leq3\delta\). For a spin-zero defect the excess is simply \(\delta\). Weak ordering reduces every nonmaximal pattern to one such single defect, even if this intermediate spin-only block has zero physical multiplicity. Consequently

$$\boxed{\delta_{\rm spin}\ \geq\
\frac{28800}{537481267208^{65536}}>0.}$$

This dimensionless rational lower bound is intentionally very small; the physical second-order bound is obtained by multiplying by \(J_{\rm ex}\). It certifies strictness quantitatively without claiming a useful numerical estimate of the true many-body gap. The qualitative strict theorem is independent of the quantitative estimates, and neither is a uniform thermodynamic lower bound.

## 5. Exact coarse spectral intervals and replay (G3B.013–015)

On the star centered at \(i\), independent rotations of its neighbors put all of its edge terms in a common frame; this does not flatten the full graph. Set \(t_i=\sum_{j\sim i}s_j\). The neighbor total spin cannot exceed \(t_i\), and the maximum is attained. The minimum of the star operator is

$$-\min(s_i,t_i)\,[\max(s_i,t_i)+1].$$

Apply the lower bound to each star and sum (each edge is counted twice). A matching product of minimal-total-spin two-site **mixed** multiplet states is an upper trial bound for every pattern; rotation invariance in the edge-adapted frames ensures both reduced one-site states are maximally mixed in their respective representations. Including the common shift \(-4|E|\), the all-spin-two ground energy in units \(J_{\rm ex}\) lies in \([-61200,-39600]\). For any two spin-one orbits in a single tetrahedron and all other spins two, the exact star lower bound increases by 17 and the matching upper bound increases by 6, giving \([-61183,-39594]\). This includes all 9000 pair positions, with every matching character; all such sectors obey the separate strict comparison above. These coarse intervals overlap; they do **not** alone imply ordering or give the actual energy difference. There is no numerical diagonalization of the 3600-spin Hamiltonian here.

The independent certificate verifies all 243 local star representation cases, the exact isometry, all seven neutral multiplicities, the reconstructed graph, a perfect matching, all 3600 root eccentricities, and all 9000 pair intervals. It also independently diagonalizes four small spin patterns on an illustrative twisted square (one closing bond carrying \(R_z(\pi)\)); this graph is explicitly not a 600-cell subgraph. Integer nonorthonormal spin bases and exact characteristic factors with rational root isolation give dimensionless \(K\)-ground energies near -18.4474336304 (2,2,2,2); -14.1506552661 (1,2,2,2); exactly -10 (0,2,2,2); -9.5831686498 (1,2,1,2). The exact rational intervals are in the results. These are checks of finite spin comparisons in a nonflat model, not calibration or full-graph spectra. The two merged independent GAUGE-003A characteristic factor lists are also compared exactly, including all 38 factors and multiplicities.

## 6. Failure of ground-projected color generators (G3B.016–018)

Let \(P_0\) be the actual ground spectral projector of the full physical second-order operator. Its rank and spin-wave spectrum are not determined by this theorem, but its spin assignment is now determined: \(P_0\leq P_{\bf2}\). The original matched spin-one matrix units \(Q_{ab}^{(x)}\) have both domain and range in the complement \(Q_{\rm def}=I-P_{\bf2}\). Consequently

$$P_0 Q_{ab}^{(x)}P_0=0,\qquad
P_0 T^a P_0=0.$$

Likewise the GAUGE-002 **specified pair-to-pair transfer** cannot act within the all-spin-two ground sector. The projected Lie generators close only trivially there; they do not furnish a nontrivial fundamental color representation or a ground-band color dispersion. This does not assert that all of the fourth-order Hamiltonian vanishes there. Virtual defects, spin-sector-changing processes and other possible collective degrees of freedom remain open.

For any fixed-volume Hermitian normalized effective Hamiltonian \(H_{\rm eff}=H_2+V\) with \(\|V\|\leq\eta<J_{\rm ex}\delta_{\rm spin}\), its ground energy \(E_*\) is at most the second-order minimum plus \(\eta\). For any normalized ground vector \(\psi\), project its eigenvalue equation onto \(Q_{\rm def}\), which reduces \(H_2\). Spectral inversion gives

$$\|Q_{\rm def}\psi\|\leq
\eta/(J_{\rm ex}\delta_{\rm spin}-\eta).$$

Thus for controlled fixed-volume perturbation \(V=O(a^4)\), \(J_{\rm ex}=O(a^2)\) with positive coefficient, the defect amplitude is \(O(a^2)\) as \(a\to0\). Any matrix element of a bounded original pair generator between such ground vectors is bounded by its norm times the square of the displayed bound. This is a conditional small-hopping stability statement, not a finite-hopping phase diagram or a uniform-in-refinement estimate. No actual fourth-order coefficients have been inferred from the bound.

The appropriate constructive continuation is to investigate **excitation-sector selection**: compute spin-inclusive one-pair defect energies and spin gaps by pair-cover holonomy class, determine whether a separate band/quasiparticle exists, and derive the connected fourth-order kernels on those eigenspaces (all 4800 support sets from GAU3.014–017 remain relevant). Test whether pair labels survive as an approximate internal symmetry and whether competing sectors mix or decay. The absolute vacuum-color selection using the original spin-one pairs is obstructed at leading order; the possibility of color emerging in matter excitations is unresolved.

## 7. Exact reduction of the one-pair excitation problem (G3B.019–020)

At second order there are at most two distinct spin-inclusive one-pair spectra, not 9000 independent spectral problems. This is a unitary equivalence of entire spin operators, not just equality of variational upper bounds. The six orbit labels are the regular group \(S_4/V_4\simeq S_3\). Flag projectivity acts by left multiplication on the quotient; every global right translation is therefore a deck transformation. It maps bonds over a base bond to bonds over the same base bond, preserving the *actual* spin rotation, which depends only on the two base tetrahedron centers. A geometric isometry \(O\in SO(4)\) permutes base tetrahedra and induces the natural left projectivity-compatible permutations of their flags. For the archived quaternionic centers \(c_x\), the unnormalized spin transport is \(q_{yx}=\bar c_y(c_x-c_y)\), with real rescalings/signs immaterial in its adjoint action. Write the orientation-preserving isometry in quaternion form \(Oc=u c v\), where \(u,v\) are unit quaternions. Then

$$q_{O(y),O(x)}=\bar v q_{yx}v,$$

up to normalization/sign, so every bond rotation transforms by one common spin conjugation. This maps all spin generators by a common unitary rotation and permutes spin factors; hence the entire \(K_{\bf s}\) is unitarily equivalent to the transformed pattern operator. The quaternion form follows by first moving \(O(1)\) to 1 by left multiplication; the remaining proper rotation fixes the real axis and acts as a usual \(SO(3)\) rotation of the imaginary quaternions, represented by unit-quaternion conjugation.

The certificate reconstructs six orientation-preserving geometric generators (four images of the root across faces, two root even permutations), verifies their global \(SO(4)\) matrices over \(\mathbb Q(\sqrt5)\) on all 120 vertices, and checks their induced lifted graph automorphisms. It also verifies all six right deck translations. Their generated orbits on the 9000 unordered same-tetrahedron orbit pairs have sizes 5400 (relative transpositions) and 3600 (relative three-cycles). For left/right maps the relative quotient element changes only by conjugation or inversion, so these two orbits cannot merge under the verified transformations. Each fixed pattern has the same three neutral labels. Thus write \(E_T\) and \(E_C\) for the two respective one-pair spin ground energies, with representatives (orbit nodes 0,1) and (0,3). They both satisfy \(E_T,E_C>E({\bf2})\) and the exact bounds above. No comparison of \(E_T\) and \(E_C\) is established; an accidental extra spectral equality is not excluded. Calculation of \(E_T-E_C\), excitation spectral isolation and full connected fourth-order projection onto their actual eigenstates is the narrowed remaining problem.

GUT-GCI-001: exact structural restriction, no new higher milestone or physical QCD identification; GRSM.B11 and continuum/refinement remain open. No Lean kernel verification or full many-body eigenspectrum is claimed. The separate PR25 and PR26 GAUGE-003A results are preserved; their aggregate spectra coincide. The current merged workflow has one stranded name-only step and duplicate replay/provenance rows; repair only that syntax, the byte-identical duplicate gauge provenance rows and a concatenated GAU2/G2 CSV register (the GAU2 block already exists byte-equivalently at transfer-equation-register.csv), retaining all independent paths, identifiers and scientific content.

Standalone LaTeX source is supplied. PDF compilation could not complete using the locally available cached TeX resources (missing LaTeX format); no compiled PDF is asserted. Local gauge-area exact replays are separate from full-repository CI.
