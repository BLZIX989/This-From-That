import Mathlib

namespace TFT.Execution.ExactCertificate

theorem schur_complete_square (p x s q : ℝ) (hp : p ≠ 0) :
    p*x^2+2*x*s+q = p*(x+s/p)^2+q-s^2/p := by
  field_simp <;> ring

theorem schur_nonnegative (p x s q : ℝ) (hp : 0 < p)
    (hq : 0 ≤ q-s^2/p) : 0 ≤ p*x^2+2*x*s+q := by
  rw [schur_complete_square p x s q (ne_of_gt hp)]
  have h := mul_nonneg (le_of_lt hp) (sq_nonneg (x+s/p))
  linarith

theorem schur_negative_lift (p s q : ℝ) (hp : p ≠ 0)
    (hq : q-s^2/p < 0) :
    p*(-s/p)^2+2*(-s/p)*s+q < 0 := by
  have he : p*(-s/p)^2+2*(-s/p)*s+q = q-s^2/p := by
    field_simp <;> ring
  rw [he]
  exact hq

theorem zero_pivot_witness (a b : ℝ) (ha : a ≠ 0) :
    2*(-(b+1)/(2*a))*a+b = -1 := by
  field_simp <;> ring

theorem exp_lower_doubling_base (u : ℝ) :
    1-u ≤ (1-u/2)^2 := by nlinarith [sq_nonneg u]

theorem exp_upper_doubling_base (u : ℝ) :
    1+u ≤ (1+u/2)^2 := by nlinarith [sq_nonneg u]

#print axioms schur_complete_square
#print axioms schur_nonnegative
#print axioms schur_negative_lift
#print axioms zero_pivot_witness
#print axioms exp_lower_doubling_base
#print axioms exp_upper_doubling_base

end TFT.Execution.ExactCertificate
