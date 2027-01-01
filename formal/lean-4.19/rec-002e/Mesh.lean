import Mathlib

namespace TFT.REC.Mesh

-- Four consecutive lattice path colors are distinct, regardless of starting color.
theorem rainbow_colors :
    ∀ a : Fin 4, Function.Injective (fun j : Fin 4 => a + j) := by decide

-- A transposition on the sum-zero real charge fiber has a vector moved
-- by exactly twice its norm (squared). No shrinking holonomy in this fiber.
theorem transposition_defect (x : ℝ) :
    (x - (-x))^2 + ((-x) - x)^2 = 4 * (x^2 + (-x)^2) := by ring

-- Pointwise weights, used for both edge energies and vertex masses.
theorem weighted_sum_lower {ι : Type*} (s : Finset ι) (w e : ι → ℝ)
    (a : ℝ) (he : ∀ i ∈ s, 0 ≤ e i) (hw : ∀ i ∈ s, a ≤ w i) :
    a * ∑ i ∈ s, e i ≤ ∑ i ∈ s, w i * e i := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hw i hi) (he i hi)

theorem weighted_sum_upper {ι : Type*} (s : Finset ι) (w e : ι → ℝ)
    (b : ℝ) (he : ∀ i ∈ s, 0 ≤ e i) (hw : ∀ i ∈ s, w i ≤ b) :
    (∑ i ∈ s, w i * e i) ≤ b * ∑ i ∈ s, e i := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hw i hi) (he i hi)

-- The unweighted floor and upper bound 8, combined with positive
-- geometric weights and mass comparisons, give a two-sided estimate.
theorem normalized_lower (a B h N E M : ℝ)
    (ha : 0 < a) (hB : 0 < B) (hh : 0 < h) (hM : 0 < M)
    (hE : a*h*N ≤ E) (hmass : M ≤ B*h^3*N) :
    a / (B*h^2) ≤ E/M := by
  apply (le_div_iff₀ hM).2
  rw [div_mul_eq_mul_div]
  apply (div_le_iff₀ (show 0 < B*h^2 by positivity)).2
  have h1 := mul_le_mul_of_nonneg_left hmass (le_of_lt ha)
  have h2 := mul_le_mul_of_nonneg_right hE (show 0 ≤ B*h^2 by positivity)
  calc
    a * M ≤ a * (B*h^3*N) := h1
    _ = (a*h*N) * (B*h^2) := by ring
    _ ≤ E * (B*h^2) := h2

theorem normalized_upper (b A h N E M : ℝ)
    (hb : 0 < b) (hA : 0 < A) (hh : 0 < h) (hM : 0 < M)
    (hE : E ≤ 8*b*h*N) (hmass : A*h^3*N ≤ M) :
    E/M ≤ 8*b/(A*h^2) := by
  apply (div_le_iff₀ hM).2
  rw [div_mul_eq_mul_div]
  apply (le_div_iff₀ (show 0 < A*h^2 by positivity)).2
  have h1 := mul_le_mul_of_nonneg_right hE (show 0 ≤ A*h^2 by positivity)
  have h2 := mul_le_mul_of_nonneg_left hmass (show 0 ≤ 8*b by positivity)
  calc
    E*(A*h^2) ≤ (8*b*h*N)*(A*h^2) := h1
    _ = 8*b*(A*h^3*N) := by ring
    _ ≤ 8*b*M := h2

-- For any fixed positive target, sufficiently small h makes a positive
-- inverse-square lower bound exceed that target.
theorem inverse_square_threshold (c h target : ℝ) (hh : 0 < h)
    (ht : target*h^2 < c) : target < c/h^2 := by
  exact (lt_div_iff₀ (show 0 < h^2 by positivity)).2 ht

-- A nonzero fixed total volume cannot be covered by a fixed finite
-- number of cells with cube-scale volume while mesh tends to zero.
theorem volume_threshold (V C n h : ℝ) (hV : 0 < V)
    (hC : 0 < C) (hn : 0 < n) (hcov : V ≤ C*n*h^3) :
    0 < V/(C*n) ∧ V/(C*n) ≤ h^3 := by
  refine ⟨by positivity, ?_⟩
  apply (div_le_iff₀ (show 0 < C*n by positivity)).2
  calc
    V ≤ C*n*h^3 := hcov
    _ = h^3*(C*n) := by ring

#print axioms rainbow_colors
#print axioms transposition_defect
#print axioms weighted_sum_lower
#print axioms weighted_sum_upper
#print axioms normalized_lower
#print axioms normalized_upper
#print axioms inverse_square_threshold
#print axioms volume_threshold

end TFT.REC.Mesh
