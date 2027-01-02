# REV–QUOTIENT — null-compatible finite response Hessians

Independent finite variational theorem for retained/eliminated source blocks. For C≥0 with N=ker C, the quadratic problem has a finite infimum in the eliminated variables for *every* retained variable iff B N=0. Then S=A−B C⁺Bᵀ is the exact reduced Hessian and every full Ward null direction descends to ker S; every reduced null lifts to (x,−C⁺Bᵀx+n). If B N≠0, the checker returns an explicit retained coordinate and a null direction along which the quadratic functional is unbounded.

The complete null/complement bases, orthogonality, positive complementary block and exact inverse solve are validated before using this formula. A synthetic three-dimensional eliminated block verifies both a positive response and a Ward-null block; an incompatible coupling is refuted exactly.

This is a mathematical quotient test for future microscopic and independently reconstructed SM/GR response matrices, not a derivation of their actual source dictionary or Ward identities, nor a claim of quantum gauge anomaly cancellation.

[Exact implementation](../../../computational/frontier-kernels/) · [Register](../../../registers/rev/quotient-equation-register.csv) · [Dependencies](dependency-register.csv) · [Integrated proof](../../../manuscripts/execution/TFT_FRONTIER_002_Three_Track_Expansion.tex)
