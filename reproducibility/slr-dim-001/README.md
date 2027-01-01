# TFT-SLR-DIM-001 — Dimensional extension and spectral-dimension diagnostics

**Scope:** independent graph calculation and conditional transfer framework. No change to TFT-SLR-616 or to the canonical microscopic action. No assertion of emergent 3D connectivity, Lorentzian causality, or 600-cell refinement.

## DIM.001 — Exact Cartesian spectrum
For the cycle Laplacian L_N, eigenvalues are lambda_n = 4 sin²(pi n/N). For G_(N,d) = C_N Cartesian-power d, the Laplacian is a Kronecker sum and has eigenvalues lambda_(N,d)(n_1,...,n_d) = 4 sum_j sin²(pi n_j/N).

With lattice spacing h and fixed period ell = Nh, h^(-2) lambda converges at each fixed integer Fourier mode to (2 pi/ell)^2 sum_j n_j², with leading error -(h²/12) sum_j (2pi n_j/ell)^4 + O(h^4).

This constructs, rather than dynamically selects, d spatial directions. The original ring's one-dimensional gauge reduction, electric cut operators, and transporter do not automatically extend to graph products.

## DIM.002 — Exact heat-trace factorization
For diffusion time tau>0 and the unscaled cycle Laplacian, P_(N,1)(tau) = N^(-1) sum_n exp(-tau lambda_n). On the product graph P_(N,d)(tau) = P_(N,1)(tau)^d.

Its running spectral dimension is d_s(tau) = 2 tau d [sum lambda_n exp(-tau lambda_n)]/[sum exp(-tau lambda_n)].

At fixed finite N, d_s tends to zero as tau tends to either zero or infinity. The approximately d-dimensional diffusion plateau requires 1 << tau << N² in unit-spacing coordinates. Fixed physical volume refinement h=ell/N requires care: the normalized trace tends to zero as h tends to zero at fixed positive tau, while the unnormalized continuum heat trace has a finite limit. A tau-independent normalization factor does not change the log derivative, but orders of limits matter.

Computed at N=128, tau=20: d_s = 1.006412693091948, 2.012825386183896, 3.019238079275844 for d=1,2,3. These values reproduce imposed input dimensions, not spontaneous dimension emergence.

## DIM.003 — Dimension-independent positive Gram identity
For a self-adjoint H_G, a ground state Omega with H_G Omega=E0 Omega, and operators B_i,

G_ij = <Omega| B_i† [H_G,B_j] |Omega> = <B_i Omega, (H_G-E0) B_j Omega>.

For any coefficients c_i, sum conjugate(c_i) G_ij c_j = <sum c_i B_i Omega, (H_G-E0) sum c_i B_i Omega> >= 0.

The identity is dimension-independent, but gauge admissibility of operators and transport-preserving graph construction must be checked independently. On an even-side 3D torus (-1)^(x+y+z) is a well-defined staggered character. Nested commutator locality carries over in principle, but coordination-dependent constants, the original scalar bound 548, and spectral separation cannot be transferred without new proofs.

## DIM.004 — Limits and physical obligations
Universal normalized principal symbols require source admissibility, nondegenerate positive temporal response, spatial tensor convergence and common effective propagation speed. A common causal cone is not Einstein dynamics. The 600-cell's boundary triangulates S³ but is a single finite triangulation, not a refinement sequence. Dynamical dimension selection, transporter-consistent refinement and a common Lorentzian geometry remain separate open problems.

## Reproduction
Run `python3 dim001.py --out heat_trace.csv` from this directory. Only standard-library Python is required; no many-body diagonalization, Lean compilation or dynamical dimensional selection is claimed.
