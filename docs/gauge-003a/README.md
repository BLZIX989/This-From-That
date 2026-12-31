# TFT-GAUGE-003A — Exact covariant pair-cover spectrum and microscopic embedding obstruction

2026-12-30. Local G3A.001–012; FM.18, FM.34–35, GAU.026–029, GAU2.009–012, G2.014–016, GAH.019–030 retained. This is the finite kinetic benchmark and a separate exact obstruction to a fixed coherent spin embedding, not the entire fourth-order Hamiltonian or a selected color band.

## 1. Construct the carrier and distinguish two operators

Let six flag orbits per tetrahedron be indexed by the left V4 cosets, with 15 unordered pairs. For each pair use the three nontrivial matched characters from GAU.028–029. This gives the abstract one-pair space of dimension 9000×3=27000. Using the original projectivity p, its conjugation A_p on V4 and representatives f_i, write p f_i=k_i f_j. The two-orbit multiplicity transfer sends c→A_p^{-T}c with sign chi_(A_p^{-T}c)(k_i+k_l) (G2.014). This is the coefficient transport in edge-adapted spin frames; the dynamical residual translation contributes twice and cancels. The certificate reconstructs it from archived geometry. All 8640 group/pair products, inverse edges and 108000 nonzero matrix entries of the Hermitian 27000×27000 signed adjacency A_W are verified exactly (G3A.001).

Put h=a⁴Γ0(U,κ)>0 for a≠0 and U,κ>0, with Γ0=-t4 from GAU2.009/G2.009. The **kinetic benchmark** is Hkin=-h A_W. Suppress spin factors and all other processes. This is not an assertion that there is a full invariant physical one-pair subspace with every edge simultaneously in its adapted spin frame. That premise is tested separately below.

## 2. Exact holonomy reduction and ground modes

For arbitrary finite d-regular graph and unitary reverse edge transport, define L_W=dI-A_W. In the usual sum-of-fiber inner product its quadratic form is Σ_{unordered edges} ||ψ_v-W_vu ψ_u||². Proof: expand norms; each vertex contributes d||ψ_v||² and the cross terms are -2 Re <ψ_v,W_vu ψ_u>. Thus L_W≥0, and kernel iff all edge defects vanish. A value at a chosen root extends along tree paths to all vertices; consistency on non-tree edges iff it is fixed by every based holonomy. Therefore on each component dim ker L_W=dim Fix(Hol). In particular no gap between invariant vectors of different components follows from the size of their holonomy groups. (G3A.002)

The four exact components have 3600,1800,1800,1800 vertices. Transporting local bases to the root along a spanning tree conjugates each edge to a fundamental-loop holonomy. On 3600 vertices all are identity, so A_W is three copies of ordinary adjacency B6. On each 1800 component the loop image is {I,P}, P a transposition of the three colors; its + eigenspace has dimension 2 and - eigenspace dimension 1. Thus A_W is two copies of ordinary adjacency B3 and one copy of a signed adjacency S. An exact breadth-first sign assignment d_v∈±1 verifies S=-D B3 D in each 1800 component (D=diag d). This is a verified switching equivalence; it is not inferred merely from bipartiteness or group size. The 3 ordinary B3 components have equal spectral polynomials, and B6 has the combined spectrum of B3 and -B3 (exact certification below). Therefore

$$ \chi_{A_W}(z)=\chi_{B_3}(z)^9\,\chi_{-B_3}(z)^6. $$

This polynomial has degree 27000, 38 distinct irreducible rational factors and 83 distinct real roots, with algebraic multiplicities recorded in the deterministic certificate (G3A.003–004).

Every connected ordinary four-regular graph has largest adjacency eigenvalue 4 of multiplicity one (quadratic form of ordinary Laplacian and connectivity). The signed sectors have maximum <4, verified below. The total minimum kinetic energy is -4h, with multiplicity 9=3+2+2+2. The distinguished 3600 triplet shares this minimum with six competitor modes. Hence the selection gap is exactly zero (G3A.005). No parameter choice h>0 changes that conclusion for this kinetic term.

## 3. Exact complete-spectrum method (no floating-point eigensolver)

For each scalar component B, exact vertex transitivity is verified using four simplicial automorphisms, constructed by mapping the ordered root tetrahedron to itself under three adjacent label swaps or to a neighboring tetrahedron via its flag projectivity. Propagation across faces uniquely determines the neighbor image; every vertex image, tetrahedron image and edge is checked for consistency and bijectivity. Verify the induced pair graph permutations preserve adjacency and generate the entire component orbit (1800 or 3600). Thus every diagonal entry of B^k equals the root return-walk count m_k, and tr B^k=n m_k. (G3A.006)

From exact integer moments m_0,...,m_204, a rational linear recurrence supplies a candidate monic p of degree 64 or 83. This discovery is not itself the proof: evaluate exactly

$$ \|p(B)e_0\|^2=\sum_{i,j}p_i p_j m_{i+j}=0. $$

By self-adjointness this implies p(B)e_0=0; all checked component automorphisms commute with B, so every basis vector is killed and p(B)=0. The polynomial factors into distinct monic irreducible rational factors f. For each f write g=p/f and obtain CRT idempotent r_f=g(g^{-1} mod f) mod p. On an eigenvalue of f it is identity; on the other factors it is zero. Its trace is n Σ r_i m_i. Each root of f has multiplicity tr r_f(B)/deg f because the characteristic polynomial is rational and f irreducible. Certificate verifies all multiplicities positive integers, sum=n and squarefree annihilators, hence every eigenvalue and multiplicity is certified. The factor sets of B6 and the union of ±B3 agree exactly, including multiplicities. (G3A.007)

The full factorization is in results.json with monic coefficient arrays, per-root multiplicities and disjoint rational intervals for every distinct eigenvalue. No dense diagonalization, rounding-based multiplicity assignment or approximation to the factorization is used. Trace A_W²=108000 independently follows from graph matrix entries and is checked from the factors.

## 4. Exact kinetic gaps, not physical masses

Disjoint rational root isolations certify:
- Maximum adjacency eigenvalue 4, multiplicity 9.
- Second-largest adjacency eigenvalue (1+3√5)/2, larger root of x²-x-11, multiplicity 36.
- Maximum of an antisymmetric signed block 1+√5, larger root of x²-2x-4.

Thus the gap **above the ninefold kinetic ground space** is

$$ \Delta_{\rm kin}=\frac{7-3\sqrt5}{2}\,h. $$

The signed branch lies at least (3-√5)h above the shared kinetic minimum. The gap to the competing invariant-color modes is zero, not Δ_kin. At U=κ=1, Γ0=65/12 in model units, and Δ_kin/a⁴≈0.790281016147541. No measured mass or kinetic residue is assigned. (G3A.008)

## 5. Embedded microscopic Gram and an independent second-order leakage theorem

Choose at every orbit i=(x,alpha) a fixed unit spin axis n_i, with spin coherent bases rotated from a reference z-axis by its own unitary. The spin-one highest weight states |1,1;c> in the three nontrivial V4 sectors are the Fourier vectors 1/2 Σ_f chi_c(f)|one down at f>, c≠0. Their Gram is I and the total raising operator kills each (sum chi_c=0). The all-up state is spin-two highest weight and trivial character. Both use the original four spin-half flags at half filling. Pair two same-site spin-one states of equal character and put every other orbit in its fixed spin-two highest weight state. Fermionic permutation signs for V4 on four singly occupied flags are even, and the equal characters cancel under diagonal local gauge action. The electric links are in their normalized uniform atomic states. The resulting 27000 product states are normalized physical atomic states. Distinct pair locations or orbit pairs are orthogonal by spin Casimirs; distinct color labels at a fixed pair are orthogonal by character projectors. Hence for this chosen embedding J the Gram G=J†J=I_27000 and P=JJ† has rank 27000 exactly. This is not a uniqueness claim for all spectator spin choices. (G3A.009)

**No coherent highest-weight embedding of this form is an invariant subspace of the original transported second-order exchange.** The proof uses the archived BRIDGE-008 two length-ten closed walks on the 3600-node spin-orbit cover with orthogonal half-turn axes, independently rerun in the certificate. Write

δ_e=||n_j-R_ji n_i||²,\quad M=max_e δ_e.

For a based loop of length ten, telescoping transported vectors and Cauchy-Schwarz give ||(I-H)n_root||²≤100 M. For two orthogonal half-turns the sum of these two errors is at least 4 on every unit root vector (their axes are orthogonal; write the root vector in their orthonormal basis). Hence 200 M≥4, so some edge has δ_e≥1/50. Equivalently 1-n_j·R_ji n_i≥1/100. This holds regardless of the chosen axes; no global aligned frame was assumed. (G3A.010)

Take a paired state at a tetrahedron different from both ends of that bad edge (there are 600 tetrahedra). The two orbit endpoints of the bad edge are then spectators of spin 2, highest weight in their chosen local frames. Let the target vector lower each of these two spin-2 weights from m=2 to m=1, leaving the pair, all other orbits and electric states unchanged. The target is normalized and orthogonal to the entire fixed-highest-weight embedding (Casimir labels fix the pair, and the spectator weights differ). It remains gauge neutral. In the local frames of that bond, write its proper rotation R' with R'zz=n_j·R_ji n_i. Spin-2 matrix elements <2,1|S_x|2,2>=1, <2,1|S_y|2,2>=i, <2,1|S_z|2,2>=0. Up to conjugation convention the exchange double-lowering matrix element is J_ex(R'xx-R'yy+i(R'xy+R'yx)), whose modulus is exactly J_ex(1-R'zz): the sum of squares equals 1+R'zz²-2 det R'_{xy,xy}=(1-R'zz)² by proper orthogonality. No other edge can connect these two specific spin-weight changes; a different two-orbit operator misses at least one endpoint. The constant -4I gives no such transition.

Therefore

$$ \|(I-P)H_2P\|\ge J_{\rm ex}/100>0. $$

Here J_ex contains a² and is positive for a≠0. This is an order-a² obstruction to interpreting the scalar pair kinetic graph (order a⁴) as the full invariant physical low-energy space. It does not rule out an embedding with entangled spectator states, the full spin-weight orbit sectors, or a differently selected second-order spectral projector. (G3A.011)

## 6. Next research obligation

The full spin-inclusive single paired-location subspaces (spin-1 at exactly two same-site orbits, spin-2 elsewhere, matched character) are preserved by H2 since each S_i² and character is preserved. They are much larger than the coherent 27000 embedding (each fixed location/character has dimension 3²5^3598). The relevant next step is to determine their **actual H2 spectral projectors** versus competing spin/character sectors, including the original nonflat spin connection. Only then evaluate normalized fourth-order connected terms between actual eigenstates. The kinetic 9×9 degenerate perturbation problem would be appropriate only after justifying a physical projection; it cannot replace the leading spin dynamics. No new interaction may be inserted to lift the six degenerate competitor modes by assumption. (G3A.012)

TFT-SYNC: preserves SEL-001/BRIDGE-014 as controlling frontier, GRSM.B11 OPEN, no GCI milestone, no physical color or Yang–Mills identification. V1–V2 analytic and V4 exact executed reproduction; no new Lean verification. The certified characteristic polynomial refers exclusively to the scalar spin-suppressed coefficient graph.

Run: python computational/gauge-003a/certificate.py --check computational/gauge-003a/results.json (Python 3.11, SymPy 1.14.0). The companion repository reconciliation preserves independent GAUGE-001/002 certificates and their provenance under distinct paths.
