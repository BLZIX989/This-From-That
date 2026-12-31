# TFT-GAUGE-002 — Fourth-order neutral multiplicity transfer and pair-cover selection

2026-12-30. Extends merged GAUGE-001 (GAU.026–029, PR #21) without changing FM.18, FM.34–35, CAL.524, MS.09, or GRSM statuses. New identifiers G2.001–016. Companion GAH register reconciles the independent joint holonomy work originally proposed in PR #22. Exact finite symbolic coefficient and geometric tests, no Lean proof or physical identification.

## 1. Canonical model and reduction

Take H=H0+aT, H0=H_U+H_E, U,κ>0, two adjacent tetrahedra and their six flag-orbit matches. Use target flag and spin frames to make the fixed projectivity and quaternion spin transporter identity on this one edge; the dynamical h∈V4 remains. This is a frame change, not a new magnetic or spin action. Put four spectator orbits at both endpoints in fully spin-polarized half-filled states. Hopping on those spectator flags is Pauli-blocked in the one-edge calculation. In each of two active orbits, use seven up electrons and one down electron among eight flag positions (4 on x, 4 on y). Per orbit the basis has 64 states |r,d>=c†_(d↓)c_(r↑)|F_up>, with r the up hole, d the down electron. T acts as minus the hole hopping plus the down hopping. Direct CAR with 16 modes per orbit confirms all 64 basis columns. H_U=U if r≠d and zero otherwise. Consequently on the two active orbits the electronic dimension is 64²=4096, and adding the four electric coordinates h gives 16384 (G2.001).

With h expressed in target coordinates, the gauge action is h→h+g_x+g_y and simultaneous translations of each site's flags. In the gauge-fixed h=0 frame the residual condition is diagonal invariance under g_x=g_y. For such v the map v→(1/2)Σ_h |h>⊗U_y(h)v is an isometry onto the physical subspace in this sector: gauge invariance of the image and inverse restriction to h=0 follow directly. There are 1024 diagonal invariant states (the simultaneous V4 action on the four position entries is free). Under the isometry H_U is unchanged, T is the h=0 hopping, H_E becomes κ(I-P_x), with P_x=1/4 Σ_g U_x(g)=P_y on diagonal invariants. In fact electric averaging in the h coordinate is mapped to P_y. This is not setting h to zero in the Hamiltonian; the original link dynamics is retained (G2.002).

Let n∈{0,1,2} count orbit hole-doublon defects. H_U=nU and commutes with P_x. Let P project onto n=0 and P_x=1, Q=I-P. The reduced positive inverse R=Q(H0|_Q)^(-1)Q has channels

$$ R_{n,e}=\frac{P_{n,e}}{nU+e\kappa},\qquad(n,e)\ne(0,0),\quad e\in\{0,1\}. $$

Here e=0 projects with P_x, e=1 with I-P_x (G2.003). In the atomic sector each orbit has r=d, one down spin at a flag. Write chi_c(f)=(-1)^{c·f}, c,f∈F2², and use normalized Fourier vectors. The neutral two-orbit states are:

- both down spins at x, or both at y: four matched characters c=0,1,2,3 for each position;
- one down spin at each distinct site: each individual character must be trivial, two ordered choices.

There are ten orthonormal atomic states. Explicit enumeration of all 64 singly occupied spin-position configurations under independent translations gives ten gauge-neutral orbit sums. The c≠0 matched states at x and y form the six-dimensional highest-weight pair sector. A state |x,c> means two spin-one highest-weight orbits at x with matched c, remaining four orbits and all y orbits spin-two highest weights in edge frames. Similarly |y,c>. Each state is neutral at every site and has fixed total particle number (G2.004).

## 2. Higher-order normalized effective Hamiltonian

In the original Feshbach equation F(E)ψ=Eψ, PTP=0 and

$$ F(E)=-a^2 PTQ(QH_0Q+aQTQ-EQ)^{-1}QTP. $$

Expand the inverse, extending R by zero on P. Put A=PTRTP, B=PTR²TP, C=PTRTRTRTP. At even orders F(E)=-a²A-a²EB-a⁴C+..., since E=O(a²). On a single edge all odd-order P-to-P terms vanish by occupation parity (each hop changes site parity); this evenness also follows from the unitary sign change on one endpoint, which is scalar on P. Rearranging and normalizing the induced metric I+a²B yields the Hermitian energy-independent effective Hamiltonian to fourth order:

$$ H_{\rm eff}=-a^2 A+a^4\left[-C+\tfrac12(AB+BA)\right]+O(a^6). $$

This is a specific normalized Feshbach perturbation convention (G2.005–006). On the full graph the same fourth coefficient holds because E=O(a²) and no PTP; any third-order term would not affect the fourth metric correction. One must not drop the folded anticommutator term for diagonal energies. General higher-order effective Hamiltonians depend on within-band basis choice; the witness and dressed-generator obstruction below specify the convention. The isolated-link finite analytical expansion is valid near a=0 with gap g=min(U,κ), since the four hole/down flips give ||T||≤4 and |a|<g/8 suffices to isolate the atomic cluster. No uniform graph-size remainder estimate is asserted. Method references: MacDonald, Girvin, Yoshioka, Phys. Rev. B 37, 9753 (1988), doi:10.1103/PhysRevB.37.9753; Bravyi, DiVincenzo, Loss, Ann. Phys. 326, 2793 (2011), doi:10.1016/j.aop.2011.06.004. The formula here follows from FM.35, not from substituting an ordinary ungauged Hubbard model.

## 3. Exact fourth coefficient

In the six-state color block, exact contractions give A=αI and B=βI with

$$ \alpha=\frac{4U+\kappa}{U(U+\kappa)},\qquad \beta=U^{-2}+3(U+\kappa)^{-2}. $$

The energy -a²α=-4J_ex agrees with FM.34 / EX.03 on this spin-weight sector. The six-dimensional fourth-order block has no leakage into the four other atomic basis states, and

$$ H_4=\begin{pmatrix}d_4 I_3&t_4 I_3\\t_4 I_3&d_4 I_3\end{pmatrix}, $$

$$ d_4=\frac{-32U^4-32U^3\kappa-14U^2\kappa^2+6U\kappa^3+3\kappa^4}
 {2U^2\kappa(U+\kappa)^3(2U+\kappa)}, $$

$$ t_4=-\frac{(4U+\kappa)(4U^2+7U\kappa+2\kappa^2)}
 {U^2\kappa(U+\kappa)^2(2U+\kappa)}<0. $$

(G2.007–009). The offdiagonal folded term vanishes since A,B are scalar in the block, so -C is the transfer. All denominators are positive; in particular no positive U,κ removes this transfer. Units: α energy^-1, β energy^-2, d4,t4 energy^-3; multiply by a² and a⁴ for energies.

A compact reproducible proof of the transfer fraction: let b,c∈{0,1} label the first and last link electric channel (one defect), and (n,e) the middle channel. For each atomic vector p form w_b=P_(1,b)Tp and z_(b,n,e)=P_(n,e)T w_b. Then C_ij is the sum of inner products <z_(i,b,n,e),z_(j,c,n,e)> divided by (U+bκ)(nU+eκ)(U+cκ). For i=y, j=x and matching nonzero character the nonzero Gram matrices, rows b and columns c, are

| Middle n,e | Gram matrix |
|---|---|
| 0,1 | [[1/2,3/2],[3/2,9/2]] |
| 2,0 | [[0,1],[1,2]] |
| 2,1 | [[1/2,5/2],[5/2,13/2]] |

All omitted channels give zero for this transfer, including n=0,e=0 (excluded atomic intermediate). The contractions are simple signed sums over four flags with initial coefficients chi_c(f)chi_c(g)/4, application of four hole/down flips, and averaging over four translations. The certificate computes these rational Gram matrices and the entire 10×10 normalized operator symbolically; reducing the rational sum gives the boxed t4. Independent original-link representation calculations verify all 100 entries of each of A,B,C,H4 at U,κ=(1,1),(2,3),(3/2,2/3). For U=κ=1, α=5/2, d4=-23/16, t4=-65/12. This is model arithmetic, not physical calibration.

## 4. Local conservation obstruction and surviving diagonal symmetry

Let Q^x_ab, Q^y_ab be the original same-site paired matrix units of GAU.029 transported into the chosen local frames (zero when the pair sector is absent). On the six basis vectors Q^x acts as |x><x|⊗E_ab, Q^y analogously. Therefore

$$ \langle y,a|[H_4,Q^x_{ab}]|x,b\rangle=t_4\ne0. $$

The Lie generators given by Hermitian/skew combinations of matrix units are also not all conserved. In contrast [H4,Q^x_ab+Q^y_ab]=0 for all nine matrix units in this restricted one-edge block (G2.010). More strongly, on the isolated physical edge, independent simultaneous flag translations at x and y for each of the two active orbits commute with all hopping, Hubbard and link electric terms, and the diagonal automorphism group GL(2,2) on flags permutes the three nonzero matched joint character sectors. It leaves the common electric average invariant (or relabels h in the original representation). Thus the three complete joint-character blocks (c,c), c≠0, are unitarily equivalent at all orders. Choosing these unitary identifications gives an exact global M3 commutant on their direct sum, but not an independent local color algebra. It is an algebra of equivalent sectors on a single edge, not a local gauge redundancy (G2.011).

For the two site-location bands, eigenvectors at fourth order are the even/odd combinations. The exact leading splitting is

$$ E_{\pm}=-a^2\alpha+a^4(d_4\pm t_4)+O(a^6),\qquad
E_--E_+=-2a^4t_4+O(a^6). $$

For U=κ=1, their fourth coefficients are -329/48 and 191/48, splitting 65a⁴/6. Each has multiplicity three. In this isolated block, no analytic deformation of the original local generator Q0=Q^x_ab to a conserved operator with that limit can succeed: the order-four equation is [H4,Q0]+[H2,Q2]=0 in the even expansion; restrict to the degenerate six-state H2 eigenspace, where the second term is zero but the first has the nonzero witness. Even an order-a correction cannot fix this since H3=0. The proof also applies if the degeneracy of H2 includes additional states: projection onto the entire eigenvalue still annihilates [H2,Q2], and the displayed entries survive. It does not exclude different generators, nonanalytic changes of low-energy representation, or a collective gauge algebra on other sectors (G2.012).

**Full-graph matrix-element theorem.** Embed the source and target states of this witness on any edge of a simple graph with the original FM.16 transport, choosing the target spin-frame aligned by S_yx, and all other orbits spectator gauge-neutral spin-two states, identical in initial and final vectors. In each weight-basis term the two distinct source orbit flags at x change down→up, and two target flags at y change up→down. Each changed flag requires both annihilation and creation, i.e. eight matter-operator incidences. Four hopping operators provide exactly eight incidences, so every hop must connect two of these four changed flags. As each hopping term is intersite, they all lie on the chosen edge. This applies to the unfolded and folded terms alike. In the original h-coordinate calculation H0, its inverse on Q, and the zero-energy P insertions preserve occupations; the physical calculation may use the full kinematic zero-energy P (singly occupied and electric uniform), since it commutes with the gauge projector and all inputs are physical. On untouched electric links the uniform state stays uniform, so the chosen matrix elements reduce exactly to the one-edge coefficient. Therefore the nonzero local-generator commutator survives even at equal hopping on the full graph: no other four-hop support can cancel this matrix element. This is not a proof that the six-state band is an invariant ground sector of the full graph, or that every dressed generator is excluded there (G2.013). That step requires the actual second-order eigenspaces and additional fourth-order coefficients.

## 5. Geometric transport of the three multiplicity labels

Pair labels are unordered pairs of distinct left V4 flag orbits (six orbits → 15 pairs). An oriented flag projectivity p maps representative f_i to k_i f_j with k_i∈V4 and permutes orbits. Conjugation A_p acts on V4. A Fourier multiplicity label c at i is transported to c'=A_p^{-T}c at j, with sign chi_c'(k_i). A matched pair gives sign chi_c'(k_i+k_l) and sends c→c'. The dynamical h translates both k's equally and cancels from this paired sign. Swapping the two four-fermion orbits adds no fermion sign. This is the signed monomial transport on the color factor of the just-derived edge matrix element in transported spin frames; it is not a separately assumed gauge connection. The code verifies the cocycle/composition law for all 24²×15=8640 flag/pair products and every inverse edge (G2.014).

Applying this map to the regular geometry yields a 15-sheet pair cover with 9,000 nodes and 18,000 edges, four connected components. Base projectivity holonomy S4 (also GAH.022) projects to the regular S3 action on six orbit labels. The unordered pair orbits have sizes 3,3,3,6, explaining the four components: pairs with relative transposition have C2 stabilizer in S3 (three such types), relative 3-cycle has trivial stabilizer (one type). Exact based holonomy on the color factor counts:

| Root pair (zero-based orbit labels) | Nodes | Edges | Fundamental cycles | Color holonomy | Parallel traceless color Lie algebra |
|---|---:|---:|---:|---|---|
| (0,1) | 1800 | 3600 | 1801 | C2, swaps 1↔3 | s(u(2)⊕u(1)) |
| (0,2) | 1800 | 3600 | 1801 | C2, swaps 1↔2 | s(u(2)⊕u(1)) |
| (0,3) | 3600 | 7200 | 3601 | identity | su(3) |
| (0,5) | 1800 | 3600 | 1801 | C2, swaps 2↔3 | s(u(2)⊕u(1)) |

Every one of 9004 fundamental cycles is evaluated for the actual base projectivities and signed transfer law. The residual signs cancel on all based cycle generators in the chosen frames. The tree argument: a parallel color endomorphism is determined by its root value and must commute with every loop transport; conversely any such value extends via the tree. A transposition has eigenvalue multiplicities 2 and 1; its unitary centralizer is U(2)×U(1), traceless Lie dimension 4. Trivial holonomy gives U(3), traceless dimension 8 (G2.015–016). This identifies one **pair-cover component type** permitting the whole parallel color algebra for these coefficients, while three types do not. It does not establish an isolated dynamical color triplet: additional fourth-order processes may connect these components, mix spin sectors, or couple to the 183-dimensional neutral multiplicity space. The pair cover classifies the transport of specified matrix elements, not the entire fourth-order effective H, nor a proof of a physical local SU3 gauge field.

## 6. Next acceptance criteria

The immediate next calculation is the full fourth-order kernel projected onto actual second-order eigenprojectors of the nonflat exchange, including cross-edge paths, pair interactions, spin recouplings and virtual electric sectors. Test leakage of the candidate pair type out of that band, energetic separation from other neutral multiplicities, and the existence of dressed local generators and Ward identities. A genuine low-energy gauge reconstruction requires independently normalized physical source insertions, not just three degenerate labels. The 3600-node component is a natural candidate, not selected by declaring its existence.

| Canonical dependency | This checkpoint | Open |
|---|---|---|
| FM.15–19, FM.31–35 | Exact charge/electric channels, original four-hop transfer | Full microscopic spectrum |
| GAU.026–029, MS.09 | Local matrix units fail higher-order conservation while labels propagate | Dressed many-body generators |
| GAH.019–023, GRSM.B11 | Pair-cover transport holonomy and centralizers | Local gauge algebra, Ward identities, phase/continuum |
| SEL-001 / BRIDGE-014 | Exact normalized finite perturbative benchmark | Certified connected ground-state response remains controlling frontier |

GUT-GCI-001: advances microscopic conditional selection and transport; no physical calibration, higher milestone or verified SM prediction. V1–V2 analytic, V4 exact execution; no new Lean V3. No GRSM status change. Original canonical equations preserved.

Reproduce from repository root: python computational/gauge-002-holonomy/certificate.py --check computational/gauge-002-holonomy/results.json (Python 3.11, SymPy 1.14.0). The small-sector calculations use exact rational and symbolic operations, not full 600-cell Fock diagonalization. Pair-cover calculation uses archived exact projectivities.
