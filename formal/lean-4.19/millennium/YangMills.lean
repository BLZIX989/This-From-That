import Mathlib

namespace TFT.Millennium.YangMills

-- Schur completion for a real scalar block, with b = a*x.
theorem schur_completion (a c x y : ℝ) :
    a*x^2 + 2*a*x*y + c*y^2 = a*(x+y)^2 + (c-a)*y^2 := by ring
theorem schur_nonneg (a c x y : ℝ) (ha : 0 ≤ a) (hc : a ≤ c) :
    0 ≤ a*x^2 + 2*a*x*y + c*y^2 := by
  rw [schur_completion]
  exact add_nonneg (mul_nonneg ha (sq_nonneg _)) (mul_nonneg (sub_nonneg.mpr hc) (sq_nonneg _))
#print axioms schur_completion
#print axioms schur_nonneg

end TFT.Millennium.YangMills
