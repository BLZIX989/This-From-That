# TFT-GAUGE-003A — Exact collective transport spectrum and kinetic nonselection

Research checkpoint, Dec. 30, 2026. Dependencies: original FM.05–19, FM.32–35, CAL.524, GAU.026–029, GAU2.001–012 and independent GAH.001–030 / G2.001–016. No microscopic terms or couplings are altered. The exact GAUGE-002 transfer is a matrix element between specified spin states in adapted **edge** frames. We now calculate the **reduced color-label transfer-only operator**, suppressing the spin factors; it is neither a proof that a fixed-spin subspace is invariant in the original nonflat spin connection nor the spectrum of the full microscopic Hamiltonian. The independent holonomy continuation is retained under [GAUGE-002 holonomy](../gauge-002-holonomy/README.md).

## 1. Carrier and transport (GAU3.001–004)

For each of 600 tetrahedra, take the 15 unordered distinct pairs of its six left V4 flag orbits and their three matched, nontrivial Fourier characters. These abstract orthonormal labels give

$$ N=600\binom{6}{2}3=27000. $$

The kinematic labels can be represented within the atomic band by choosing spin-one highest weights on the selected orbits in prescribed local frames and fixed spin-two spectators; local spin Casimirs distinguish orbit pairs, and character orthogonality distinguishes the three states. This does not identify the scalar adjacency with the compression of the spinful Hamiltonian in these frames.

For projectivity p and orbit representatives f_i, write p f_i=k_i f_j with k_i in V4. For a matched pair (i,l) and character c, the induced transport is the signed permutation (c' = A_p^{-T}c)

$$ W_p |i,l;c\rangle=\chi_{c'}(k_i+k_l)|p(i),p(l);c'\rangle. $$

The original common finite link translation cancels in the paired character. The certificate verifies 25920 composition identities (24 squared times 15 times 3) and all 108000 directed inverse edges. The pair cover has 9000 nodes and 18000 edges; its degree-four color-expanded signed graph has 27000 vertices and 54000 edges. Define the reduced kinetic operator

$$ H_K=-a^4\Gamma_0 A_W,\qquad L_W=4I-A_W,\qquad A_W^*=A_W. $$

Here Gamma_0 is exactly GAU2.009, positive for U,kappa>0. Only the transfer terms are included. For nonzero a the energy scale is positive.

## 2. Exact covariant Laplacian theorem (GAU3.005–008)

For any finite connected d-regular graph with unitary edge maps W_yx=W_xy^*, and a section psi of its finite-dimensional Hermitian vector bundle,

$$ \langle\psi,(dI-A_W)\psi\rangle
=\sum_{\{x,y\}}\|\psi_y-W_{yx}\psi_x\|^2\ge0. $$

Expansion of the squared norms counts each vertex d times and gives precisely the adjacency cross terms. Equality holds exactly when every edge equation is satisfied. Choose a base vertex and a spanning tree. Tree transport uniquely extends a root vector to a section; the remaining edges impose that every fundamental loop fixes the root vector. Conversely those loop conditions ensure all edges are satisfied. Hence

$$ \ker L_W\cong\mathrm{Fix}(\mathrm{Hol}(W)),\qquad
\lambda_{\min}(H_K)\ge-d a^4\Gamma_0. $$

The bound is attained if and only if the fixed space is nonzero. Parallel endomorphisms are similarly determined at the root by the commutant of holonomy. In the original pair cover the four components rooted at (0,1), (0,2), (0,3), (0,5) have sizes 1800,1800,3600,1800. The three small components have holonomy conjugate to a transposition (eigenvalues +1,+1,-1); the large component has trivial holonomy. Fixed-space dimensions are respectively 2,2,3,2. Parallel traceless Lie algebras are s(u(2)⊕u(1)) or su(3). These are parallel transformations of the color factor, not Gauss-law generators. Thus

$$ \dim\ker L_W=9,\quad E_{K,0}=-4a^4\Gamma_0,\quad
\Delta_{\mathrm{triplet:competitors}}=0. $$

All six competing ground states have the same reduced kinetic energy as the three trivial-holonomy states. There is no isolated lowest triplet selected by this operator; the full ground-energy commutant is larger than the parallel endomorphism algebra. This result does not prohibit splitting by original connected interactions.

## 3. Complete algebraic spectrum (GAU3.009–013)

Exact signed graph traversal checks every edge for consistency of a vertex sign switch. Each scalar component can therefore be made unsigned by a diagonal orthogonal transformation. Six connected scalar components are isomorphic over the base to the six-sheet regular S3 orbit cover B6; three are isomorphic to the three-sheet nonzero-character cover B3. The certificate explicitly builds these isomorphisms and verifies all edges. It follows that

$$ A_W\simeq B_6^{\oplus 6}\oplus B_3^{\oplus 3}. $$

Here B6 has 3600 vertices and B3 has 1800. No numerical eigenvalue solver is used. For each cover, seven automorphisms are constructed by extending maps of a root tetrahedron across shared faces, checking exact incidence and bijections, then lifting to the scalar covers. Their orbit of the root is the entire graph. Write A for either cover, e for its root coordinate vector and m_j=e^* A^j e. Transitivity yields Tr(A^j)=N m_j. The root spectral measure assigns strictly positive mass to every distinct eigenvalue because each spectral projector commutes with the transitive automorphism group and thus has constant diagonal Tr(P)/N>0.

The certificate computes 301 integer walk moments. A modular recurrence only proposes the degree d; the actual proof checks the d-by-d exact rational Hankel system H_{ij}=m_{i+j}, Hc=-[m_d,...,m_{2d-1}] and verifies H invertible, integer coefficients and exact vector annihilation

$$ p(A)e=0,\qquad p(z)=z^d+\sum_{i=0}^{d-1}c_i z^i. $$

The verified transitive automorphisms propagate annihilation to every coordinate. Invertibility of H excludes a polynomial of lower degree since H is the Gram matrix of e,Ae,...,A^{d-1}e. Thus p is the minimal polynomial and has exactly the distinct real eigenvalues. For each irreducible integer factor f of p, compute its Newton power sums S_j(f). Algebraic conjugate roots of an integer characteristic polynomial have equal multiplicities. The multiplicities n_f are uniquely determined by the trace equations

$$ \sum_f n_f S_j(f)=N m_j,\qquad j=0,\ldots,d-1. $$

Uniqueness follows from the Vandermonde matrix on the distinct roots (and is also checked by the exact linear solve). The certificate verifies positive integer multiplicities and total dimension. B3 has degree 64 and 29 irreducible factors; B6 has degree 83 and 38 factors. Every B3 factor occurs in B6. The complete signed adjacency has 83 distinct eigenvalues and characteristic factor multiplicities 3 n_f(B3)+6 n_f(B6). All factors, coefficients and multiplicities are in [results.json](../../computational/gauge-003/results.json).

Both covers have largest eigenvalue 4 of multiplicity one and second-largest eigenvalue (1+3 sqrt(5))/2 of multiplicity four, as certified by exact rational root isolation (maximal non-Perron root factor z²-z-11). The reduced kinetic ground multiplicity is nine and the first excited multiplicity is 36. The gap above the entire nine-dimensional ground space is

$$ \Delta_{K}=a^4\Gamma_0\,\frac{7-3\sqrt5}{2}. $$

This positive gap (ratio 0.1458980337503) is not a color-selection gap. At U=kappa=1, Gamma_0=65/12, so the ground coefficient is -65/3 and the gap coefficient is 65(7-3 sqrt(5))/24 in units of a^4. These are dimensionless model arithmetic with no calibration to physical particles.

## 4. Connected fourth-order support (GAU3.014–017)

The base dual graph has 600 vertices, 1200 edges, no triangles or squares and 720 pentagons. Each atomic-band-to-atomic-band four-hop path restores the matter occupation at each base site. Its directed multiset of traversals is balanced and therefore decomposes into directed cycles (follow an outgoing edge until closing a cycle, remove it and iterate). With no loops, triangles or squares, four hops can only be two length-two backtracks. Three hops cannot return to the atomic band, so the cubic term vanishes. The two backtracks may occupy the same undirected edge, distinct edges sharing a vertex or disjoint edges. Their counts are

$$ N_1=1200,\quad N_{2,\mathrm{conn}}=600\binom42=3600,\quad
N_{2,\mathrm{disj}}=\binom{1200}2-3600=715800. $$

This is a count of support sets, not a count of paths or a computation of their amplitudes.

Use the energy-independent normalized fourth-order coefficient with R=(QH_0Q)^{-1} on Q (G2.006):

$$ H_4=-PTRTRTRTP+\tfrac12\{PTRTP,PTR^2TP\}. $$

For two disjoint microscopic edge supports (with disjoint matter and electric registers), H0 is additive, hopping terms are even in the fermions and commute and the kinematic atomic projection factors. The physical gauge-invariant restriction can be made after the kinematic calculation because the total operator and projector commute with the finite gauge action. Resolve each independent excursion into intermediate energies x,y>0. The unfolded coefficient for overlapping independent excursions has four Q-preserving temporal interleavings (the two early returns to P are excluded):

$$ \frac{1}{x^2(x+y)}+\frac{1}{y^2(x+y)}+\frac{2}{xy(x+y)}
=\frac{1}{x^2y}+\frac{1}{xy^2}. $$

The positive folded cross term is the same coefficient multiplying the product of the two local excursion operators. Thus the disconnected supports cancel in H4, not in a bare energy-dependent C4(E). This uses the original additive Hubbard/electric H0 and does not extend automatically to inter-support interactions. The 4800 connected support sets remain; compute their spin-resolved matrices and project onto the actual H2 eigenspaces in GAUGE-003B. This theorem does not assert that the retained connected coefficients are all nonzero or equal.

## 5. Next acceptance gate and provenance

The next step is to compute one-edge and adjacent-two-edge connected operators with original signed CAR hopping, electric denominators, projectivity and spin transport, including spectator spin sectors. Then form the correct spectral projector of the many-body second-order operator, test all fourth-order blocks and leakage into other neutral multiplicities, including the six-orbit multiplicity 183, and decide whether a positive independently derived triplet-selection gap exists. No color penalty, assumed triplet projection or modified Hamiltonian is allowed. Finite-volume spectral isolation, algebra closure, dressed local generators, Ward identities, refinement and physical calibration remain separate obligations.

GAUGE-003A adds locally scoped GAU3.001–017, no canonical replacement. GUT-GCI-001: structural conditional progress and a precise kinetic nonselection result; no higher milestone, no new Lean kernel verification, no QCD identification, no GRSM.B11 closure. The LaTeX proof and exact certificate are distinct from formal kernel verification. Reproduce using [instructions](../../computational/gauge-003/README.md).

A repository reconciliation was required: merged PRs 21/22 and 23/24 placed byte-distinct original scripts and JSON at the same paths, with concatenation and duplicate provenance hashes. This draft restores the PR21 and PR23 versions at gauge-001 and gauge-002 and preserves original PR22 and PR24 scripts, README and results byte-for-byte at gauge-001-holonomy-origin and gauge-002-holonomy. PR22's later renumbered gauge-holonomy remains untouched. PR23 and PR24 mathematical documents and equation registers are separated. Original commits remain the historical authorities; the index, provenance destinations and workflow replay paths are corrected. Original computational READMEs are preserved verbatim, so invoke the relocated scripts using their actual new paths. No scientific claim or equation identifier is overwritten.

The supplied standalone LaTeX source, [proof.tex](proof.tex), was generated from this proof; local PDF compilation could not run because the installed TeX binaries have no usable LaTeX format. No compiled PDF or Lean kernel check is asserted. The exact certificate and all five earlier gauge certificates replayed successfully with SymPy 1.14.0 against their respective results. The full archive-integrity and Lean CI jobs are not run in this partial local checkout and await the draft workflow.
