import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-! Scalar, finite-sum and rational implications of SLR-615.
The microscopic witness, patch matrices, and local-state compactness argument
are verified analytically or computationally, not formalized here. -/
namespace TFT.SLR615
noncomputable section
open scoped BigOperators

theorem positive_componentwise_overlap {ι : Type*} (s : Finset ι)
    (g v w : ι → ℝ) (c : ℝ) (hc : 0 < c)
    (hg : 0 < ∑ i ∈ s, g i * w i)
    (hw : ∀ i, 0 ≤ w i) (hv : ∀ i, c * g i ≤ v i) :
    0 < ∑ i ∈ s, v i * w i := by
  have h : (∑ i ∈ s, (c*g i)*w i) ≤ ∑ i ∈ s, v i*w i :=
    Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_right (hv i) (hw i)
  have he : (∑ i ∈ s, (c*g i)*w i) = c * ∑ i ∈ s, g i*w i := by
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro i _
    ring
  rw [he] at h
  exact lt_of_lt_of_le (mul_pos hc hg) h

theorem dimer_pattern_floor (N : ℝ) (hN : 10 ≤ N) :
    0 < 4*N-26 := by linarith

theorem finite_gap_floor (M Δ overlap : ℝ) (hΔ : 0 < Δ)
    (ho : 0 < overlap) (hM : Δ*overlap^2 ≤ M) : 0 < M :=
  lt_of_lt_of_le (mul_pos hΔ (sq_pos_of_pos ho)) hM

theorem cross_floor (M B c A : ℝ) (hM : 0 ≤ M)
    (hA : 0 < A) (hB : B ≤ A) (hC : c^2 ≤ M*B) :
    c^2/A ≤ M := by
  apply (div_le_iff₀ hA).2
  exact hC.trans (mul_le_mul_of_nonneg_left hB hM)

theorem absolute_cross_floor (M B c A ε : ℝ) (hM : 0 ≤ M)
    (hA : 0 < A) (hB : B ≤ A) (hC : c^2 ≤ M*B)
    (hε : 0 < ε) (hc : ε ≤ |c|) :
    0 < ε^2/A ∧ ε^2/A ≤ M := by
  have hsq : ε^2 ≤ c^2 := by
    have hh := mul_le_mul hc hc hε.le (abs_nonneg c)
    calc
      ε^2 ≤ |c| * |c| := by simpa [pow_two] using hh
      _ = c^2 := by rw [← abs_mul, ← pow_two, abs_of_nonneg (sq_nonneg c)]
  exact ⟨by positivity, (div_le_div_of_nonneg_right hsq hA.le).trans (cross_floor M B c A hM hA hB hC)⟩

theorem ground_transfer (m mhat D d : ℝ) (h : |m-mhat| ≤ 2*D*d) :
    mhat-2*D*d ≤ m ∧ m ≤ mhat+2*D*d := by
  have hh := abs_le.mp h
  constructor <;> linarith

theorem patch_counterexample :
    -(12 : ℝ) ≤ -6667095962/774713127 ∧
    (-6667095962 : ℝ)/774713127 < -2389/289 ∧
    (-7390518310 : ℝ)/258237709 < 0 := by norm_num

theorem translation_relaxation_energy :
    -(12 : ℝ) ≤ -89291179314419940763/10104800350669040251 ∧
    (-89291179314419940763 : ℝ)/10104800350669040251 < -2389/289 := by norm_num

theorem finite_intervals_positive :
    0 < (24111693363 : ℝ)/500000000 ∧
    0 < (21724510451 : ℝ)/500000000 := by norm_num

theorem patch_row_arithmetic : (17536 : ℝ)/32 = 548 := by norm_num

#print axioms patch_row_arithmetic
#print axioms positive_componentwise_overlap
#print axioms dimer_pattern_floor
#print axioms finite_gap_floor
#print axioms cross_floor
#print axioms absolute_cross_floor
#print axioms ground_transfer
#print axioms patch_counterexample
#print axioms translation_relaxation_energy
#print axioms finite_intervals_positive
end
end TFT.SLR615
