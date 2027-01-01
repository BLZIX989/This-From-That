import Mathlib

namespace TFT.Millennium.Poincare

-- Round metric radius-squared scale q. Constants stripped of pi.
theorem round_scale_invariant (q : ℝ) (hq : q ≠ 0) :
    (6/q)^3 * (4*q^3) = 864 := by
  field_simp [hq]
  <;> ring
theorem extinction_scale (q : ℝ) : q-4*(q/4)=0 := by ring
#print axioms round_scale_invariant
#print axioms extinction_scale

end TFT.Millennium.Poincare
