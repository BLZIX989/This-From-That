> **Post-merge reconciliation:** Both original checkpoints are preserved below. The first uses G2.001–016 ([register](equation-register.csv), [normalized replay](../../computational/gauge-002-normalized/README.md)); the second uses GAU2.001–012 ([register](transfer-equation-register.csv), [transfer replay](../../computational/gauge-002/README.md)). Their source files were separated after overlapping merges concatenated the executable certificates. Historic statuses in each text are as of its checkpoint.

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

Reproduce from repository root: python computational/gauge-002-normalized/certificate.py --check computational/gauge-002-normalized/results.json (Python 3.11, SymPy 1.14.0). The small-sector calculations use exact rational and symbolic operations, not full 600-cell Fock diagonalization. Pair-cover calculation uses archived exact projectivities.

---

# TFT-GAUGE-002 — Fourth-order collective transfer and the fixed-sector obstruction

Research checkpoint, December 30, 2026. Baseline: the merged TFT-GAUGE-001 collective-symmetry checkpoint, main commit `ea6b172e5e3fdb71cea39b50af9c20340eba4241`. The [GAUGE-001 paired matrix units](../gauge-001/README.md), FM.05–19, FM.34–35 and MS.09 remain unchanged. The additional supplied projectivity/holonomy report (SHA-256 `7b5ef03ba613a240ba4b7abcf8f30846ab3b0c6d26f74ef422b9a3019665c749`) corresponds to separate open PR #22 at the time of this checkpoint; it is comparative evidence, not merged or superseded here. Its provisional GAU labels conflict with the merged GAU.001–029 namespace. We use new local identifiers GAU2.001–012 and do not equate the two numbering schemes. No new interaction, spin frame rule, particle representation or fitted parameter enters this calculation.

## The controlled Feshbach expansion

Let $H=H_0+aT$, $H_0=H_U+H_E$, on the canonical fixed half-filled physical space. Set $P=P_{\mathrm{at}}$ and $Q=I-P$. On that space $PH_0=0$, $PTP=0$, and $D=QH_0Q\ge gQ$ for $g=\min(U,\kappa)>0$ (FM.32); all inverse operators below are reduced to $Q$. Define $R_E=(D-EQ)^{-1}$, $V=QTQ$ and $B=\|T\|$ or any upper bound (FM.33 gives $96N$ on the degree-four half-filled graph). The exact Feshbach operator is

$$F(E)=-a^2 PTQ(D-EQ+aV)^{-1}QTP.\tag{GAU2.001}$$

For real $|E|<g$ and $|a|B/(g-|E|)<1$, its norm-convergent Neumann expansion has coefficients

$$F(E)=a^2 C_2(E)+a^3 C_3(E)+a^4 C_4(E)+\mathcal R_5(E),\tag{GAU2.002}$$

$$C_2=-PT R_E TP,\quad C_3=PT R_E T R_E TP,\quad C_4=-PT R_E T R_E T R_E TP.\tag{GAU2.003}$$

The reduced inverse ensures $Q$ at every virtual intermediate position; this is not the unprojected fourth power of hopping. The estimate follows from the geometric series and $\|R_E\|\le1/(g-|E|)$:

$$\|\mathcal R_5(E)\|\le\frac{|a|^5 B^5}{(g-|E|)^4[1-|a|B/(g-|E|)]}.\tag{GAU2.004}$$

If $E=a^2 e+O(a^3)$, expansion of $R_E$ gives the additional fourth-order energy-dependent term $-a^4e PT R_0^2 TP$. It cannot be dropped in a fourth-order eigenvalue calculation. Here both the second-order coefficient and this energy-derivative matrix element vanish between the source and destination sectors below, by support, so the transfer coefficient at fourth order is unaffected. We compute the energy-dependent Feshbach operator rather than claim the entire fourth-order Hermitian effective Hamiltonian on a chosen dressed low-energy eigenspace.

## Exact local carrier and physical states

Choose an actual oriented edge $x\to y$ and two distinct flag orbits at $x$, with their two images at $y$ under the canonical projectivity. A single edge admits adapted flag coordinates and spin frames in which the projectivity and the spin transporter are absorbed into the target coordinates. This is a change of basis on one edge, not a flatness assumption about the original full graph. The residual hopping on either orbit pair is the same $f\mapsto f\oplus h$ for $f,h\in V_4$. The four remaining orbit pairs are fully spin-polarized in these adapted frames; for hopping supported on this edge they are Pauli-blocked. All 16 active flags are at half filling, with each eight-flag pair having seven up electrons and one down electron. These two separate occupation counts are conserved by the single-link Hamiltonian. The four-dimensional link Fourier register is retained; the intermediate matter states have all possible holes and doublons in that fixed occupation block, not just the atomic states. Its kinematic dimension is exactly

$$4\binom87^2\binom81^2=16384.\tag{GAU2.005}$$

The zero-energy atomic slice within the block has 64 spin configurations before the Gauss constraint. Define normalized Fourier one-down-spin vectors $u_b=(1/2)\sum_{f\in V_4}\chi_b(f)|f\downarrow\rangle$, for three nontrivial characters $b$. They are highest-weight spin-one vectors in their four-spin orbits, while the remaining fully up quartet is highest-weight spin two. Source vector $v_b$ has the two spin-one Fourier vectors with matching character $b$ at $x$, their partner orbits at $y$ all up, and zero link electric flux. Destination vector $w_b$ has this same pair of characters at $y$ and spin-two highest weights at $x$. Each is gauge neutral at both sites since $\chi_b^2=1$. All other flag orbits are neutral spin two; they may be tensored into both vectors also on the original graph, with zero electric flux on all other edges. Both sets are orthonormal and mutually orthogonal (GAU2.006). These are selected test states in $P_{\rm at}$, not certified low-energy eigenstates of the interacting Hamiltonian.

Exact signed CAR is evaluated in an interleaved up/down occupation basis. For a hop associated with $h$, Fourier transition $\lambda\to\mu$ carries $4^{-1}\chi_{\lambda+\mu}(h)$; the certificate uses the integer-scaled $4T$ and restores every factor of four. An active configuration with $d$ doublons and electric indicator $l=1_{\lambda\ne0}$ has atomic energy $dU+l\kappa$. Each virtual first and last state has $d=1$, and the middle state can have $d=0,1,2$; its zero-energy part is excluded. Signed matter gauge transforms and link phases are tested on the source, first hop and projected coefficient outputs. No numerical eigenvectors, floating-point approximations or inserted color generators are used.

## Fourth-order transfer for all positive couplings

For fixed first/last virtual electric indicators $i,j$, and middle doublon/electric indicators $d,l$, define the exact path coefficient $W_{ij;dl}$ by resolving the two-hop vector on both sides of the middle inverse. More explicitly, let $B_{v,i}=Q T Q_{1,i}T v$ and $B_{w,j}=Q T Q_{1,j}T w$, where $Q_{1,i}$ projects to one doublon and electric indicator $i$. Then the weight for $\langle w_c,C_4(E)v_b\rangle$ is $\langle B_{w_c,j},Q_{d,l}B_{v_b,i}\rangle$. This is independent of $U,\kappa$; the finite certificate groups the signed integer paths before any denominator is applied. For $b\ne c$ all grouped weights vanish; for $b=c$ they are independent of $b$ and the 11 nonzero weights are stored in `results.json`. Their exact rational values are $W_{00;01}=W_{00;21}=1/2$, $W_{01;01}=W_{10;01}=3/2$, $W_{01;20}=W_{10;20}=1$, $W_{01;21}=W_{10;21}=5/2$, and $W_{11;01}=9/2$, $W_{11;20}=2$, $W_{11;21}=13/2$ (GAU2.007). All are positive. The normalization divisor for these integer inner products is $4^4\cdot16=4096$ from four scaled hops and two unnormalized source/target vectors each of norm four.

Consequently

$$\langle w_c,C_4(E)v_b\rangle=-\delta_{cb}\Gamma_E(U,\kappa),\qquad\Gamma_E=\sum_{i,j,d,l}\frac{W_{ij;dl}}{(U+i\kappa-E)(dU+l\kappa-E)(U+j\kappa-E)}.\tag{GAU2.008}$$

Every denominator is strictly positive for $E<g$, every listed weight is positive, and at least one weight is nonzero. Thus $\Gamma_E>0$ for all $U,\kappa>0$ and $E<g$. At $E=0$, write $s=1/U$, $t=1/(U+\kappa)$. Summing the weights gives the simpler exact expression

$$\Gamma_0=\frac{(s+3t)^2}{2\kappa}+\frac{s^2+10st+13t^2}{2(2U+\kappa)}+\frac{st+t^2}{U}.\tag{GAU2.009}$$

The first term arises from intermediate singly occupied, nonzero electric-flux states; excluding those states would change the result. The expression scales as energy$^{-3}$ under common rescaling of $U,\kappa$. It is not a fitted scalar. At $(U,\kappa)=(1,1),(2,1),(1,2)$ the exact amplitudes $-\Gamma_0$ are respectively $-65/12,-8/5,-13/6$. An independent direct four-hop recursion verifies them and the full projected output vector, whose support is exactly the source plus the transferred vector in these three benchmarks. At $(1,1)$ the source-sector Feshbach second-order, fourth-order and $E$-derivative coefficients are respectively $-5I_3/2,-93I_3/16,-7I_3/4$, and fourth-order squared leakage for each normalized source is $4225/144$. The second-order value agrees with $-4J_{\rm ex}/a^2$ on the two orbit bonds. This equality of diagonal coefficients is not a full-graph degeneracy or a physical mass prediction.

## Why the transfer witness holds on the full original graph

The one-link matrix element is an exact full-graph coefficient for the specified tensor-product atomic vectors, not just a truncation extrapolation. Source and destination differ in local spin representation at precisely four orbit-site blocks: the spin-one pair at $x$ becomes spin two, and the spin-two partners at $y$ become spin one. Those subspaces are orthogonal by local Casimir. A hopping monomial that never touches one of these blocks has zero matrix element between these vectors, because the reduced atomic resolvent is diagonal in flag occupations and electric Fourier states and does not act on its untouched, singly occupied spin factor. At every changed block initial and final total occupation equals four; each incident hop changes it by one, so every changed block must receive at least one incoming and one outgoing hop. Thus at least eight endpoints, or four hops, are necessary. At fourth order every endpoint must lie in the four specified blocks; the simple graph contains only the original edge between $x$ and $y$, and its flag-orbit map connects exactly the two selected orbit pairs. No cross-edge term contributes. The other four orbit pairs at this link are spectators. The full $Q$ restriction removes precisely the same zero-energy intermediate configurations as the reduced computation (all outside factors remain atomic and gauge neutral). This reasoning also excludes lower-order and energy-derivative contributions to this matrix element. This is a support theorem, not a full fourth-order diagonalization (GAU2.010).

In particular, let $P_x^{\rm pair}$ be the projector to the matched spin-one pair at $x$ in the original atomic space, without imposing anything on other sites. Then $v_b\in\mathrm{im}P_x^{\rm pair}$, $w_b\perp\mathrm{im}P_x^{\rm pair}$ and

$$\|(I-P_x^{\rm pair})C_4(E)P_x^{\rm pair}\|\ge\Gamma_E>0.\tag{GAU2.011}$$

The matrix units $Q_{ab}^{(x)}$ of GAU.029 annihilate $w_c$ and send $v_b$ to $v_a$. Therefore the corresponding commutator $\langle w_a,[C_4(E),Q_{ab}^{(x)}]v_b\rangle=-\Gamma_E$ (also for diagonal projectors). The original fixed-location local algebra is not conserved beyond second order. This does not rule out a transported sum of multiplicity generators. In adapted two-endpoint frames the transfer is proportional to $I_3$; in archived frames the character identification is transported by projectivity, up to representation basis phases. This is label-preserving mobility, not a proof of an exact global $SU(3)$ or of a dynamical Yang–Mills gauge connection. The full orbit holonomy acts transitively on the six orbit labels (GAUGE-001); a single unordered pair cannot be chosen to be invariant under the full regular action, so a transport model must keep track of the pair bundle rather than freeze an arbitrarily chosen pair.

For example, a uniform small-hopping consequence of GAU2.004 is obtained for real $|E|\le g/2$. Positivity of the weights gives $\Gamma_E\ge(8/27)\Gamma_0$ because each of the three denominators is at most $3/2$ times its value at zero. If $0<|a|<\min(g/(4B),\Gamma_0g^4/(216B^5))$, the tail is bounded by $32|a|^5 B^5/g^4<(4/27)|a|^4\Gamma_0$. Therefore

$$|\langle w_b,F(E)v_b\rangle|>(4/27)|a|^4\Gamma_0.\tag{GAU2.012}$$

This is an analytic finite-volume nonzero transfer statement for the exact Feshbach family in a conservative explicitly shrinking coupling interval; it is not a scale-uniform bound and does not show that either selected atomic state is an eigenvector near the true ground energy. In particular, the original FM.35 energy-dependent Schur equation must be solved before a physical dispersion or isolated propagating band can be assigned.

## Status and next obligation

GAUGE-001 identified a neutral paired $M_3(\mathbb C)$ at second order, and GAUGE-002 has shown that the strict fixed-pair invariant sector fails at order four, while deriving a strictly nonzero same-label transfer with the original microscopic hopping for all positive $U,\kappa$. The paired multiplicity is mobile in the restricted matrix-element sense. This is not a proof of a globally conserved color operator, nor does it resolve the much larger locally neutral 183-state multiplicity or show a ground-sector selection. The next calculation must construct the projected many-body algebra on all admissible transported pairs and competing multiplicity sectors, derive the remaining crossed-bond and pentagon terms (including processes that create or annihilate such pairs), find independent spectral projectors and test leakage and Lie closure there. A physical gauge redundancy, dynamical kinetic term, chirality, anomaly cancellation, coupling determination and controlled refinement remain separate obligations. GRSM.B11 and subsequent physical bridge statuses stay OPEN/unchanged; no GCI milestone is advanced. Local exact deterministic replay passed, no new Lean kernel proof is claimed, and remote CI status is to be checked separately.
