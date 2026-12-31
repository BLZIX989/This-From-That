# TFT-SEL-001 — Holonomy and spectral distinction

Status: analytical proof on paper; numerical checks reported for two rings; not Lean-checked; novelty not assessed.

Let G be a finite simple undirected graph of girth L, with spin s>0 at each vertex, uniform J>0, and oriented SO(3) transports R_ij=R_ji^T. Set H_R=J sum_{ij} S_i^T R_ij S_j, with dimensionless spin generators, and H_I the flat comparator. Write mu_k=Tr(H^k)/(2s+1)^|V|. Then mu_k(R)=mu_k(I) for k<L and

mu_L(R)-mu_L(I) = -L! J^L [s(s+1)/3]^L sum_C (3-tr R_C),

where C runs over unoriented simple girth-length cycles. If any such holonomy is nonidentity, the complete spectra differ.

Proof. Expand the trace into ordered edge words. A forest-supported word is unitarily equivalent to its flat counterpart by choosing independent site frames along each tree. SO(3) rotations lift to spin unitaries; the sign of the lift does not affect conjugation. For k<L all supports are forests. At k=L a cyclic support must be exactly a simple L-cycle, each edge occurring once. At each vertex exactly two spin generators occur, and their normalized trace is s(s+1) delta_ab/3 regardless of order. Contracting indices around the cycle yields the trace of the ordered holonomy. All L! edge orders give the same trace. Subtract the flat trace 3. A proper rotation has trace at most 3, with equality only for identity, so a nontrivial girth-cycle holonomy gives a strict moment difference. This proves spectral distinction, not a ground-energy inequality, susceptibility difference, or a result for longer holonomies when all shortest cycles are flat.

For spin two and a single half-turn seam, the three- and four-site rings give moment differences -192 J^3 and -1536 J^4. Previously reported numerical ground energies at J=1 are flat -21 and twisted approximately -26.658 for three sites, flat -36 and twisted approximately -34.447 for four sites. These are prior reported values, not fresh execution logs. Run ring.py to reproduce and compare. The script is newly authored, not the original archived script.

GRSM.B01 remains partial: no equivalence to FM.18 or the other microscopic Hamiltonians is established. No novelty claim is made.
