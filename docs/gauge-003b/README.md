> **Register scope:** this is the independent PR #28 checkpoint (G3B.001–020). The original PR #27 checkpoint and its different G3B.001–013 identifiers are preserved at [gauge-003b-pair-bound](../gauge-003b-pair-bound/README.md). Refer to the PR number when citing overlapping identifiers.

2026-12-30. Local G3B.001–013. Canonical anchors: FM.32–35, EX.06, MS.09, GAU.026–029 (merged PR #21); GAU2.009–012 / G2.014–016 (merged PRs #23/24); G3A.009–012 (merged PR #26) and GAU3.001–017 (merged parallel PR #25). The concurrent GAUGE-003A checkpoints are not overwritten. This new proof uses only original archived geometry and FM.34. No new interaction, spin-alignment assumption, physical identification, full spin-spectrum diagonalization, or Lean kernel check.

## 1. Exact spin-inclusive blocks (G3B.001)

On the atomic gauge-invariant subspace the spin exchange is
```
H2 = J (K - 4 |E| I),  K = sum_{ij} h_ij,
h_ij = S_j . R_ji S_i,
J = a^2 (1/U + 3/(U+kappa))/4 > 0.
```
Here E denotes the edges of the 3600-node orbit graph (7200 edges). We use dimensionless spin operators with hbar=1. At each four-flag site the spin and character simultaneously decompose as V2 (trivial character), V1 times the three distinct nontrivial characters, and V0 times two trivial copies. H2 depends only on the spin matrices, so each fixed spin assignment and each admissible character block are invariant, and H2 acts identically on their multiplicities. In particular a matched pair p at one tetrahedron, all other spins two, has an exact spin-inclusive block K_p tensor I_3; K_p acts on 3^2 * 5^3598 dimensions. For any Borel set I its exact spectral projector is 1_I(K_p) tensor I_3. This is an identity of spectral projectors, not the numerical determination of the eigenvalues. The all-spin-two sector has dimension 5^3600 and is physical because every orbit is gauge neutral.

## 2. Exact spin-raising channel and global energy ordering (G3B.002–003)

Embed V1 into V2 tensor V1 through total spin one with isometry W. The certificate builds W by solving the total raising-operator kernel in weight +1, normalizing, and twice applying the total lowering operator. It checks W†W=I, all three spin intertwining relations, and exactly W†(S_2^alpha tensor I)W=(3/2) S_1^alpha. Hence the channel rho -> Tr_aux(W rho W†) sends any spin-one density matrix to spin two and scales the three spin expectation values, including all correlations with untouched sites, by 3/2. This is a comparison of variational trial states, not a new microscopic channel in the Hamiltonian.

For a ground state in any fixed spin assignment let V_i=sum_{j~i} h_ij. Local complete depolarization of spin i leaves all nonincident terms fixed and sets <V_i> to zero. As the depolarized state is a legitimate density matrix in the same spin-representation space, the variational principle gives <V_i> <= 0. Raising a single spin 1 to 2 therefore changes the trial expectation by (1/2)<V_i> <= 0. Replacing a spin-zero factor by a maximally mixed spin-two factor leaves the expectation unchanged. Applying these comparisons to the successive sector minima proves E2(all 2) <= E2(any assignment). Intermediate representation sectors can be treated purely as tensor-product comparison spaces without imposing the original character labels; the all-spin-two endpoint is gauge neutral. Thus a global ground energy of H2 is attained in the all-spin-two sector, independent of any frustration in R. Equality and possible additional minimizing sectors are not excluded by this comparison alone.

## 3. Strict bound for the original paired sector (G3B.004–007)

Work with K (the constant -4 per edge cancels). Fix a matched pair at one tetrahedron, all other spins two, and any ground density (it suffices to use a pure ground vector psi). Let E0=min spec K in this fixed sector. Choose one of the spin-one sites i and define epsilon=-<V_i> >=0. Set B_a=sum_{j~i} (R_ji^T S_j)_a so that V_i=sum_a S_i^a B_a; b=sum_a ||B_a psi||^2 >=0. The four neighbors of i each have spin 2. Put sigma=I_i/3 tensor Tr_i |psi><psi|, and Z=K-E0 I. By depolarization Tr(sigma Z)=epsilon and Tr(sigma V_i)=0. The spin trace identity Tr(S_i^a S_i^b)/3=(2/3)delta_ab gives Tr(sigma V_i^2)=(2/3)b. Since K-V_i does not act on i, Tr(sigma Z V_i)=Tr(sigma V_i^2). By Cauchy-Schwarz in the positive form Tr(sigma A† Z B),
```
((2/3)b)^2 <= epsilon * Tr(sigma V_i Z V_i)
                <= epsilon * D * (2/3)b.
```
Here D bounds the spectral width of K. The spin-2/spin-2 bond spectrum is {-6,-5,-3,0,4}, the spin-1/spin-2 spectrum is {-3,-1,2}, independently of R because each single bond is unitarily equivalent to the ordinary dot product. There are 7192 bonds of the first kind and 8 of the second, so D=7192*10+8*5=71960 works by the variational bounds on sums. Thus b <= (3/2) D epsilon, including b=0.

Now choose any neighbor j of i; it has spin 2. The exact orbit graph is triangle-free, with no intratetrahedron bond; both spin-one sites are nonadjacent and have disjoint neighbor sets. Let X=sum_{k~j,k!=i} h_jk. Replace the joint i,j density matrix by the maximally mixed total-spin-one lowest bond subspace in an adapted spin frame and tensor it with the previous density on all other sites. This two-spin state has h_ij expectation -3 and maximally mixed single-site marginals (rotational covariance of its spectral projector). All boundary expectations vanish. This is a valid trial density in the same fixed spin sector, so its expectation minus E0 is epsilon - <X> - 3 >=0. In particular 3 <= epsilon+|<X>|.

In the i-adapted frame write J_j^b=(R_ji^T S_j)^b and X=sum_c J_j^c C_c. C_c is a sum of three spin components on neighbors of j other than i, each of norm at most 2; ||C_c||<=6. Since the graph has no triangles those sites are outside the neighbor set of i, and [B_a,C_c]=0. Direct spin commutation gives [B_a,J_j^b]=i epsilon_abc J_j^c, with the repeated c here summed. Hence
```
2 i X = sum_{abc} epsilon_abc [B_a, J_j^b C_c].
```
Since |< [B_a, O] >| <= 2 ||O|| ||B_a psi|| for Hermitian O (each J_j^b C_c is Hermitian), and ||J_j^b C_c|| <= 12, there are two nonzero epsilon_abc terms per a. It follows that |<X>| <= 24 sum_a ||B_a psi|| <= 24 sqrt(3b). Thus
```
3 <= epsilon + 24 sqrt(3b)
  <= epsilon + sqrt(2592 D epsilon).
```
The right-hand side is increasing. For r=1/(288D+1)=1/20724481, direct rational arithmetic gives (3-r)^2 -2592D r = 62173444/429504112719361 > 0. Therefore epsilon>r, uniformly for either spin-one site, any ground state, any positive U,kappa, and any rotations R (given this graph/sector). This proves strict local energetic response; it is a deliberately conservative lower bound.

Raise both spin-one sites simultaneously by the channel in section 2. Since there is no edge between them, each incident exchange expectation is multiplied by exactly 3/2 once; other terms are unchanged. The resulting state is all-spin-two and hence physical. The energy decreases by (J/2)(epsilon_i+epsilon_l)>J r. By the variational principle,
```
E2(pair) - E2(all 2) >= J/20724481 > 0.
```
This bound applies to all 9000 possible isolated paired positions and every matched character, including arbitrary spin entanglement. At U=kappa=1 in model units the gap/a^2 is at least 5/165795848 = 3.0157570652794634e-8. This is not a numerical estimate of the true gap. The selection inequality defined in GAUGE-003A with all-spin-two as competitor has the opposite sign, <= -J r. The pair may still be an excited-sector candidate.

## 4. Spin-inclusive spectral reduction and additional checks (G3B.008–010)

The certificate reconstructs the original geometry with integer arithmetic in Z[phi]: 600 base tetrahedra, 1200 base edges, 3600 orbit vertices, 7200 edges; base and orbit graphs triangle-free. There are four pair-cover components with sizes 1800,1800,3600,1800. Four simplicial automorphisms constructed by propagating root label maps are checked to be bijective and preserve all 7140 pairwise vertex dot products each. They act transitively on each component. Six right deck actions of the quotient S4/V4 commute with the left projectivity and preserve the spin-dependent base edge maps. Together they combine the three 1800 components into a single 5400-element orbit; the 3600 component remains separate. The same-tetrahedron orbit distances from representative 0 are [0,5,5,8,8,5]. Thus the two symmetry classes are distance 5 and distance 8.

For the archived transporter q_yx proportional to conj(c_y)(c_x-c_y), with unit tetrahedral centers c, every orientation-preserving O(4) isometry has form c->l c r^{-1} for unit quaternions l,r: left-multiply by the conjugate of the image of 1 and use the SO(3) action on the imaginary subspace. In this case q' = r q r^{-1}. For orientation reversal write c->l conj(c) r^{-1}; the transformed transporter is q'=-r c_y q c_x^{-1} r^{-1}, using unit c. The sign is immaterial in SO(3), so this is a local spin-frame change. Thus these exact geometric isometries, combined with orbit relabeling, unitarily conjugate the spin-only K operators. Deck actions preserve each original base transporter directly. The 9000 spin-inclusive blocks are therefore unitarily equivalent to at most two independent spin Hamiltonians, one per distance class. This proves reduction, not spectral equality or inequality between those two classes. The neutral character multiplicity is still exactly three in each block.

A verified perfect matching of 1800 bonds on the orbit graph yields product singlet (or lowest-total-spin mixed) upper bounds; sums of bond minima yield lower bounds. Including the -4 per bond constant:
| sector | rigorous lower E2/J | rigorous upper E2/J |
|---|---:|---:|
| all spin two | -72000 | -39600 |
| isolated pair | -71976 | -39594 |

The intervals overlap; the strict ordering comes from the comparison theorem, not these separate bounds. Normalized second and third centered trace moments of K follow from the bond spectra: all-spin-two (86400,-43200), pair (86336,-43168). Cross terms in second/third moments vanish by tracelessness at an untouched endpoint and absence of triangles. No pair-type splitting follows from these moments.

## 5. Exact small-hopping ground-state weight bound (G3B.011–012)

Use the original H=H0+aT on the finite physical half-filled space; P atomic projector, Q complement, PH0=0, PTP=0, QH0Q>=gQ where g=min(U,kappa)>0, B>=||T|| (FM.33 allows 96N with N=600). Let x=|a|B/g<1. The microscopic ground E<=0 and QHQ>=g(1-x)Q>0. The Schur complement F(E)-E P of H-E is positive semidefinite with nontrivial kernel, so E=min spec F(E), and the normalized atomic projection psi_P of any ground vector belongs to that kernel. Also |E|<=a^2 B^2/[g(1-x)].

On the full base graph there are zero triangles, so the exact third-order Feshbach coefficient C3(E)=0: three directed nearest-neighbor hops returning all base-site occupations must be a directed triangle (no loops, no other balanced directed three-edge graph). Atomic resolvents and Q preserve these site occupations. For R_E=(QH0Q-E Q)^(-1), ||R_E||<=1/g. The resolvent identity gives ||a^2(C2(E)-C2(0))||<=a^2 B^2 |E|/g^2 <= g x^4/(1-x). The Neumann series beginning with its n=2 term after the vanished C3 bounds the higher tail by g x^4/(1-x). Therefore
```
||F(E)-H2|| <= 2 g x^4/(1-x).
```
Define P_pair to project onto the direct sum of all isolated neutral spin-one pair blocks (spectator spins two). H2 preserves this projector and H2>=E2(all 2) I+J r P_pair by sections 2–3. The variational principle for F(E) then yields
```
||P_pair psi_P||^2 <= 2 ||F(E)-H2||/(J r)
                   <= 4 g x^4/[(1-x) J r].
```
For fixed finite graph, U,kappa>0, J proportional to a^2, this tends to zero as a->0. With x<=1/2, U=kappa=1 and B=57600, an independently checked upper bound is 2920004809228214599680000000 a^2, dimensionless model units. For a=10^-14 it is approximately 0.292. The very conservative interval is not a physical estimate, an asymptotic refinement claim, or a proof of a full many-body spectral gap. The exact microscopic ground need not belong entirely to any H2 sector. This theorem concerns the normalized atomic component; since ||P psi||<=1, it also bounds the total overlap with the atomic paired subspace.

## 6. Research conclusion (G3B.013)

At sufficiently small hopping the isolated pair cannot supply the microscopic ground sector; the kinetic 27k-band projection from GAUGE-003A is therefore not an independently selected physical vacuum sector. Gauge theory need not identify color with ground-state degeneracy, so the nonselection theorem does NOT rule out excited collective color, another excitation sector of the all-spin-two ground band, or finite-coupling phases. The next obligation is to locate true spin-inclusive excited projectors relative to the microscopic ground and only then evaluate connected fourth-order terms, including the 4800 supports enumerated in parallel GAUGE-003A (PR #25). Computing their spin-resolved spectra and matrix elements remains open. GRSM.B11, SEL-001/BRIDGE-014 and GCI milestone statuses unchanged. Analytical proof plus exact finite computational inputs and arithmetic replay; no Lean kernel verification or full many-body spectrum.

The two parallel GAUGE-003A PRs #25/#26 were merged during this investigation. Central provenance and index include both variants plus this checkpoint; identical duplicate provenance rows, the re-concatenated G2/GAU2 equation register and malformed duplicate CI steps have been reconciled. The separate certificate versions and equation numbering are preserved. The scoped evidence ledger and independent CI workflow also make this checkpoint replayable without the full archival workflow.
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
