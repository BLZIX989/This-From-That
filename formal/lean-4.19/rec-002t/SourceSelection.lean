import Mathlib
namespace TFT.REC.SourceSelection

-- Scalar algebra only: no operator theory or analytic-strip formalization.
theorem current_mass_constant : (3 : ℚ) * 12^2 = 432 := by norm_num

theorem window_lower (lo w mass : ℝ) (hm : 0 ≤ mass) (h : lo ≤ w) :
    lo * mass ≤ w * mass := mul_le_mul_of_nonneg_right h hm

theorem window_upper (w mass : ℝ) (hm : 0 ≤ mass) (h : w ≤ 1) :
    w * mass ≤ mass := by
  simpa using mul_le_mul_of_nonneg_right h hm

theorem tail_cap (w mass cap : ℝ) (hw : 0 ≤ w) (h : mass ≤ cap) :
    w * mass ≤ w * cap := mul_le_mul_of_nonneg_left h hw

theorem lorentz_denominator_order (x y : ℝ) (hx : 0 ≤ x) (hxy : x ≤ y) :
    1 + x^2 ≤ 1 + y^2 := by
  have hy : 0 ≤ y := le_trans hx hxy
  have hh := mul_nonneg (sub_nonneg.mpr hxy) (add_nonneg hy hx)
  nlinarith only [hh]

theorem gaussian_square_completion (a x : ℝ) :
    a*x - 2*x^2 = a^2/8 - 2*(x-a/4)^2 := by ring

theorem gaussian_exponent_bound (a x : ℝ) :
    a*x - 2*x^2 ≤ a^2/8 := by
  rw [gaussian_square_completion]
  nlinarith [sq_nonneg (x-a/4)]

theorem linear_continuity_transfer (d j k w : ℝ) (h : d+j+k=0) :
    w*d+w*j+w*k=0 := by
  calc
    w*d+w*j+w*k = w*(d+j+k) := by ring
    _ = 0 := by rw [h, mul_zero]

theorem locality_budget (a b gap : ℝ) (h : b ≤ a-gap) :
    -a+b ≤ -gap := by linarith

theorem two_source_positive (a b u v : ℝ) (h : |b| ≤ a) :
    0 ≤ a*(u^2+v^2)+2*b*u*v := by
  have hab := abs_le.mp h
  have hp : 0 ≤ a+b := by linarith [hab.1]
  have hm : 0 ≤ a-b := by linarith [hab.2]
  have h1 := mul_nonneg hp (sq_nonneg (u+v))
  have h2 := mul_nonneg hm (sq_nonneg (u-v))
  nlinarith only [h1,h2]

#print axioms current_mass_constant
#print axioms window_lower
#print axioms window_upper
#print axioms tail_cap
#print axioms lorentz_denominator_order
#print axioms gaussian_square_completion
#print axioms gaussian_exponent_bound
#print axioms linear_continuity_transfer
#print axioms locality_budget
#print axioms two_source_positive
end TFT.REC.SourceSelection
