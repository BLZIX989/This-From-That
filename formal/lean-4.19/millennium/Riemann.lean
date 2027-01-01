import Mathlib

namespace TFT.Millennium.Riemann

-- Two-atom positive moment determinant; no zeta-measure identification.
theorem hankel_identity (a b x y : ℝ) :
    (a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2 = a*b*(x-y)^2 := by ring
theorem hankel_nonnegative (a b x y : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    0 ≤ (a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2 := by
  rw [hankel_identity]
  exact mul_nonneg (mul_nonneg ha hb) (sq_nonneg _)
theorem critical_line_identity (σ t : ℝ) :
    σ^2+t^2 - ((σ-1)^2+t^2) = 2*σ-1 := by ring
#print axioms hankel_identity
#print axioms hankel_nonnegative
#print axioms critical_line_identity

end TFT.Millennium.Riemann
