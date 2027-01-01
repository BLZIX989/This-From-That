# TFT–REC–002K — Ground-State Energy-Current Survival and Physical Source Reconstruction

Stacked on REC–002J commit c923d5af8b057d69d365c12f1cacb1d08607d705; scoped remote run 53150663185 passed. FM.18 remains unchanged.

Positive intensive finite-window weight for individual oriented edge number-current preparations follows from REC-J's local divergence lower bound by degree-four Cauchy–Schwarz. The symmetric local energy assignment admits the uniform shift e_x→e_x+λ(n_x−24) with no Hamiltonian change on the half-filled sector, but J_E→J_E+λJ_N. A shifted energy-current weight can therefore arise from number-current spectral survival; the symmetric average of the ±λ choices has a strictly positive bound, not a lower bound on the unshifted energy current.

The real spectral Gram Schur residual inf_λ per-cell Σν_(J_E−λJ_N)(W) is nonnegative and invariant under this uniform reference shift. Its window positivity in the refinement liminf is equivalent to a positive liminf of the full first-moment Schur residual, using uniform local operator moment bounds and the nonzero reference number-current window. The minimizer is only a diagnostic subtraction, not a physical chemical potential; the residual is not asserted invariant under general redistribution or divergence-free additions.

Exact mixed internal/exterior two-link paths (3N_m distinct nonadjacent pairs) give an explicit microscopic energy-current operator with J_N=0. Its squared norm on a gauge-invariant half-filled polarized product trial state is 3a⁴/ℏ² for each pair; on the actual interacting ground state its positive-energy spectral mass is still unknown. Any positive intensive window lower bound for this subset also lower-bounds the shift-invariant residual.

No unshifted or shift-independent energy-current ground-state lower bound, physical area/time normalization, transport coefficient, propagating pole, or common causal geometry is claimed. Next obligation: obtain a size-uniform first-moment lower bound for the mixed-path current or Schur residual in the actual interacting ground state without borrowing number-current response.

[Manuscript](../../../manuscripts/refinement/TFT_REC_002K_Energy_Current_Source_Reconstruction.tex) · [Equation register](../../../registers/rec/002k-equation-register.csv) · [Exact replay](../../../reproducibility/rec-002k/replay.py) · [Lean](../../../formal/lean-4.19/rec-002k/Source.lean) · [Verification](verification-result.json)
