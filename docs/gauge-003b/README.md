> **Register scope:** PR #27 G3B.001–013. The independently verified PR #28 G3B.001–020 checkpoint is at [gauge-003b-maximal](../gauge-003b-maximal/README.md). PR #30's independent PR #27 alias remains at [gauge-003b-pair-bound](../gauge-003b-pair-bound/README.md). Cite PR number to disambiguate historical identifiers.

# TFT-GAUGE-003B — Spin-inclusive spectral selection and maximal-spin comparison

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
