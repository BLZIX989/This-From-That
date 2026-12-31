# TFT-GAUGE-003C-M — Exact collective spectral distinction and vacuum probe sum rules

2026-12-30. Scoped G3CM.001–014 (distinct from concurrent G3B and potential G3C registers). Canonical anchors FM.34–35, MS.09, CAL.524, GAU.026–029; GAUGE-003A PRs #25/#26; independent GAUGE-003B PRs #27/#28. No new term or fitted parameter. No 3600-spin eigenstate diagonalization or Lean check. This is a finite mathematical reconstruction of sector trace spectra and selected excitation probes, not an identification of physical color.

## 1. Exact pair-class distinction (G3CM.001–007)

Write H2 = J_ex (K-4|E|I), K=sum h_e and h_e=S_j·R_ji S_i on the original 3600-node orbit graph. Let K_T, K_C be the spin-only Hamiltonians with exactly two spin-one defects in representative same-tetrahedron pair placements of transposition and three-cycle types, all other sites spin two. Each has the same dimension 9*5^3598 (multiplicity-three colors are factored out). Use normalized traces tau within each spin-only space, Z_s(b)=tau_s exp(-b K_s) and L_s=log Z_s analytic near b=0. Here b is the dimensionless inverse-temperature variable for the exchange K; the common scalar shift cancels. The one-defect configurations, used below solely as auxiliary traces on spin tensor-product spaces, need not be physical gauge-neutral configurations.

### Connected support and distance threshold (G3CM.002)

Attach a real coupling lambda_e to each bond and Taylor expand log tau exp(-b sum_e lambda_e h_e). A coefficient supported on a disconnected edge multiset vanishes by factorization after setting other couplings to zero. Moreover, a monomial whose total multiplicity crossing any vertex cut is one has zero coefficient: at zero crossing couplings the thermal state factors across the cut. Its derivative with respect to a single crossing edge equals -b times the expectation of h_e. Time reversal on each factor sends its individual spin operators to their negatives, leaves all bilinear exchange terms invariant (real SO(3) rotations), and hence gives zero one-spin expectations for real couplings. The derivative is identically zero as a function of remaining couplings, proving the claimed Taylor coefficient cancellation. This argument does not require globally flat transport.

Let i,j be the two defect sites. In L_ij-L_i-L_j+L_empty, where subscripts denote defect locations, every surviving connected multiset touches both i and j: otherwise its spin trace is independent of at least one defect. For the d(i,j) nested cuts around i at graph distances k=0,...,d(i,j)-1, each cut must carry at least two edge occurrences. An edge crosses at most one such cut. Therefore the connected defect interaction vanishes through order 2*d-1. Exact automorphisms/deck symmetries verified in GAUGE-003B make all one-defect traces identical, so L_T-L_C equals the difference of the two defect-interaction expansions. The orbit graph is bipartite with representative distances [0,5,5,8,8,5], so T first possible order 10 and C first possible order 16. This is an exact restriction on normalized trace spectra, not on the zero-temperature excitation energy difference.

### Surviving degree-10 supports (G3CM.003)

At order 2*d, every distance cut must carry exactly two bond occurrences and none can lie outside these cuts. On a bipartite graph each used bond connects consecutive layers. No vertex can have degree one in the multiset (its single-edge cut would vanish). At intermediate layers the 2 incoming and 2 outgoing endpoints are either all at one vertex, or distributed over two vertices with one incoming and one outgoing each. The latter assertion follows from connectivity: a 2-in/0-out vertex together with a 0-in/2-out vertex disconnects the support at that layer. At the outermost layer both occurrences must terminate at j, for otherwise a single-edge cut at an endpoint vanishes. Thus the multiset is the union of two monotone shortest paths, allowing repetition.

The certificate reconstructs the four length-five paths for each of the three root transposition targets. They are pairwise internally disjoint. There are exactly four doubled paths and six ten-edge simple cycles. Each representative three-cycle has 48 shortest paths of length eight, but none can contribute through order ten. Quaternion holonomy is computed in Z[phi] from the original q_yx proportional to conj(c_y)(c_x-c_y). For the six ten-edge cycles, SO(3) traces are {3,3,-1,-1,-1,-1}: two identity loops, four half-turn loops, trace sum 2. No approximate quaternion rotation or spin frame rule is introduced.

### Simple-cycle contribution (G3CM.004)

For normalized spin trace, tau(S_s^a S_s^b)=alpha_s delta_ab, alpha_s=s(s+1)/3; alpha_1=2/3, alpha_2=2. Every proper edge subset of a simple cycle has a singly incident vertex, hence zero trace. Its connected coefficient at order ten is the cycle trace itself, (product alpha_s) Tr_SO3 Hol. Each spin defect changes its endpoint factor by Delta alpha=-4/3. All eight intermediate vertices are spin two. The coefficient of the two-defect interaction from the six cycles is therefore
```
sum cycle = (Delta alpha)^2 2^8 sum Tr Hol = 8192/9.
```
Ordering cannot affect a cycle vertex's normalized trace with only two spin insertions. The 10! orderings cancel the exponential series denominator.

### Doubled-path contribution (G3CM.005–006)

For a length-five repeated path one can gauge away the individual bond rotations on the tree, and work with ordinary dot products. Let m_e=tau(h_e^2)=3 alpha_u alpha_v. For a word with each edge occurring twice, let eta_k=1 iff the two occurrences of edges k,k+1 alternate (LRLR or RLRL), otherwise eta_k=0. Exact spin identities give
```
sum_a S^a S^a = C I,
sum_a S^a S^b S^a = (C-1) S^b,     C=s(s+1).
```
Consequently contracting the endpoint spin trace and propagating along the doubled path gives, for every subset S of its doubled edges,
```
tau(word restricted to S) = product_{e in S} m_e
  * product_{k,k+1 in S} (1-eta_k/C_k).
```
One can see the factors by summing the common left index over the two spin insertions: nonalternating gives C_k alpha_k delta; alternation gives (C_k-1) alpha_k delta. Intermediate spin two gives C_k=6. A subword in which an edge occurs singly has zero trace by tree rotation invariance on a component across that bridge (a lone rank-one vector insertion), regardless of ordering.

The symmetrized trace moment-cumulant relation for log Z can be obtained by averaging the ordinary partition sum over all orders of the labeled spin-exchange occurrences. Within each partition the induced subword orderings are independently uniform, so the average reproduces the symmetrized moment products. Only partitions that keep each doubled edge's two occurrences in the same block survive. After factoring product m_e, expanding product (1-eta_k/C_k) inside each partition leaves only graphs connected on all five edge labels: a graph with r components has coefficient sum over partitions of those r objects of (-1)^(b-1)(b-1)!, zero unless r=1. On a path of five edge labels the only connected spanning graph uses all four adjacent label links. Thus the normalized word cumulant is product_{k=1}^4 (-eta_k/6). It vanishes unless all four adjacent pairs alternate; otherwise it equals 1/6^4. The certificate checks this formula independently by summing over the 52 partitions of five edges for all 16 possible alternation masks.

There are 10!/2^5=113400 distinct words with each edge twice and 2480 fully alternating words (exact exhaustive enumeration). The multivariate log coefficient is the sum of word cumulants divided by 10!, because each unlabeled ordering has (2!)^5 identical labeled versions and the Taylor normalization for the repeated variables is 1/(2!)^5. The product m_e for the full path is 3^5 alpha_i alpha_j 2^8. Taking the two endpoint differences, four doubled paths contribute
```
4 (Delta alpha)^2 3^5 2^8 (1/6^4) (2480/10!) = 1984/8505.
```
The exact spin trace contractions are independently checked using normalized spin-one and spin-two matrices.

### Main exact spectral distinction (G3CM.007)

Combining simple cycles and doubled paths:
```
log Z_T(b) - log Z_C(b) = (7743424/8505) b^10 + O(b^11).
```
No lower order differs. Since Z_s(0)=1 and m_n=tau(K^n), the normalized trace-moment difference is
```
m_n(T)-m_n(C)=0, 0<=n<=9,
m_10(T)-m_10(C)=10! * (7743424/8505) = 9911582720/3.
```
Their equal dimensions then imply distinct multisets of eigenvalues: the prior classification of at most two Hamiltonian types is exactly two spectrally inequivalent types. At sufficiently small positive dimensionless b the per-representative conditional spin free energy is lower for T than C, since log Z_T>log Z_C. This is a high-temperature (or small b at fixed finite graph) spin-only statement, not a uniform expansion, a physical thermal phase prediction, or the sign of E_T-E_C at zero temperature. No actual extremal eigenvalue is obtained here. The sign is in the transposition direction, not the hoped-for three-cycle direction at small b; the actual ground-energy comparison remains open. Normalization removes the number of locations (5400 vs 3600) and color multiplicity (both three).

## 2. Nonzero microscopic vacuum response (G3CM.008–012)

The trace proof concerns the whole sector spectrum, not which levels a microscopic probe excites. Independently, select the maximal total-spin-two summand of V1 tensor V1 with isometry W_down:V2 -> V1 tensor V1. It is the reverse type of comparison map from GAUGE-003B, not its inverse. Explicit Clebsch-Gordan coefficients yield W_down†W_down=I5 and
```
W_down†(S1^a tensor I)W_down = (1/2) S2^a,
W_down†(S1^a S1^b tensor I)W_down =
   delta_ab I/3 + {S2^a,S2^b}/12 + i epsilon_abc S2^c/4.
```
The certificate constructs this 9x5 matrix exactly by total-spin lowering from |1,1> tensor |1,1> and verifies every first/second contraction. Its three Kraus maps A_m:V2->V1 satisfy sum_m A_m†A_m=I5. Embed the output of A_m into each spin-one character copy c. For a same-tetrahedron pair i,j use the product O_{p,c,m,n}=A_{i,c,m}A_{j,c,n} with domain all-spin-two, spectators untouched. Since the two characters are matched and square to unity, the product preserves Gauss neutrality and the half-filled atomic occupation; it is a constructed probe family, not a derived microscopic hopping vertex or a new physical interaction. The nine Kraus labels per color give sum_{mn}O_c†O_d=delta_cd I on the all-spin-two space.

Choose any true all-spin-two ground state density rho0 of H2, with centered energy E_K,min. H2 preserves the fixed pair spin assignment and acts as H_spin,p tensor I3. Therefore the matrix resolvent response
```
G_cd^p(z) = sum_{mn} Tr rho0 O_{p,c,m,n}† [z-(H2-E2,0)]^(-1) O_{p,d,m,n}
          = delta_cd int dmu_p(omega)/(z-omega)
```
has exactly equal scalar positive spectral measures in all three colors, total mass one per color. By the independently proven strict paired gap (PR #27 G3B.007), each measure is supported at energies >= J_ex/20724481. No coherent alignment is assumed. In particular the pair is a genuine accessible excitation for the specified probes, not only a representation of formal labels. This does not establish an isolated pole, nontrivial gauge redundancy, or microscopic production by T.

Set V_i=sum_{j~i}h_ij in the all-spin-two K. The two defect sites of an admissible pair have no mutual bond and disjoint neighborhoods. The pullback of K_p under the product channel is K - (V_i+V_j)/2, so the first excitation moment is exactly
```
mu_1(p) = -(J_ex/2) <V_i+V_j>_rho0.
```
Average over each class separately (equally over its pair locations). Each of 3600 orbit sites belongs to precisely three T placements and two C placements; the vertex-incidence sum therefore gives the same mean for both classes, for any ground density, without requiring its symmetry:
```
mu_1(T)=mu_1(C) = -2 J_ex E_K,min / 3600.
```
Spin-two star minimum -18 and sum of stars=2K give E_K,min>=-32400; the perfect matching product of 1800 adapted dimers gives E_K,min<=-10800. These are the stronger GAUGE-003B star/matching bounds (PR #28, scalar shift removed), reproduced by exact arithmetic. Thus
```
6 J_ex <= mu_1(T)=mu_1(C) <= 18 J_ex.
```
At U=kappa=1 this interval is [15/4,45/4] a^2. For each class at least one response-supported energy lies in [J_ex/20724481,18J_ex], because the measure has total mass one and this centroid bound. It need not be an isolated branch or the lowest energy of the entire paired block.

### Actual vacuum response discriminator (G3CM.012)

Let B_i^a=sum_j (R_ji^T S_j)^a and N_i^{ab}=Phi_down^*(S1^a S1^b)-(S2^a/2)(S2^b/2). Explicitly N_i^{ab}=delta_ab I/3-{S2^a,S2^b}/24+i epsilon_abc S2^c/8.

The second channel moment equals the square of the first pullback plus the local channel noise on each defect site; cross terms of the two distinct maps factor since their sites are nonadjacent and K is bilinear. With H2-E2,0 on the vacuum and K-E_K,min annihilating rho0, this yields
```
mu_2(p)/J_ex^2 = (1/4)<(V_i+V_j)^2>
                 + sum_{u in p} sum_{ab}<N_u^{ab} B_u^a B_u^b>.
```
Here the operator order in the local term is the stated one. The disjoint neighborhoods give [V_i,V_j]=0. Upon averaging over each class the individual-site contributions cancel, leaving the exact vacuum correlation diagnostic
```
mu_2(T)-mu_2(C) = (J_ex^2/2) [ avg_T <V_i V_j> - avg_C <V_i V_j> ].
```
This is a more economical first actual ground-state response target than recomputing 9000 spectra. Its sign is unknown; even its sign would not by itself determine the lower spectral edge. The trace-moment theorem and vacuum-probe moment identities describe different spectral measures and must not be conflated.

## 3. Proof obligations in order (G3CM.013–014)

1. Certify the two *lowest* spin-inclusive energies E_T,E_C via independent lower and upper enclosures. A strict nonoverlap, or a rigorous relative-energy comparison, is required to determine the sign of Delta_exc. The tenth trace moment proves distinct spectra but not the extremal order. The high-temperature sign is not a substitute.
2. For the new exact gauge-neutral probe family compute the vacuum correlation difference for mu_2, successive response moments, and lower spectral edges accessible by probes. Establish an isolated band with nonzero residues and a separation from all competing spin defects as well as between T and C. Spectral positivity and moment/variational bounds can be used, but a few low moments cannot identify a unique pole.
3. Only if such an isolated spin-inclusive spectral projector is independently determined, calculate the complete connected fourth-order spin-resolved operator on the 4800 supports found in GAUGE-003A. Compare the derived splitting to certified separations; do not substitute the spin-suppressed transfer operator.
4. Test projected Lie closure, leakage, gauge-dressed generators, and nontrivial dynamical connection. A gauge-neutral multiplicity algebra alone is not physical non-Abelian color. Refinement, matter reps, continuum quantum consistency, and empirical calibration remain separate.

GRSM.B11 and SEL-001/BRIDGE-014 open; no GCI milestone, no complete spin-inclusive eigenspectrum, no Lean or empirical result. All exact arithmetic/geometry claims replay with the accompanying independent certificate.
