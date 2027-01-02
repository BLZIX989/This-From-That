import Mathlib
namespace TFT.CONT.SpectralMetricKernels

theorem self_energy_floor : (3:ℚ)/8 = 3/(4+4) := by norm_num
theorem metric_floor : (1:ℚ)+3/8^2=67/64 := by norm_num
theorem complement_upper : (17:ℚ)/5-67/20=1/20 := by norm_num
theorem condition_number : ((17:ℚ)/5+4)/(17/5-67/20)=148 := by norm_num
theorem chebyshev_ratio (r : ℝ) (h1 : 0 ≤ r) (h2 : r ≤ 13) :
    (r-1)/(r+1) ≤ 6/7 := by
  have hp : 0 < r+1 := by linarith
  apply (div_le_iff₀ hp).2
  linarith
theorem self_energy_tail : (3:ℚ)*40=120 := by norm_num
theorem metric_tail (u : ℚ) : 3*(40*u)*(40+40*u)=4800*(u+u^2) := by ring
theorem half_gap (t : ℝ) (ht : t ≤ 1/40) : 1/40 ≤ 1/20-t := by linarith
theorem coefficient_improvement : (14000:ℕ)=350*40 := by norm_num
theorem scalar_resolvent (x t : ℚ) (hx : x ≠ 0) (hxt : x-t ≠ 0) :
    1/(x-t)=1/x+t/x^2+t^2/(x^2*(x-t)) := by
  field_simp [hx,hxt] <;> ring
theorem ground_metric_lower (a b : ℝ) (ha : 1.25 < a) (hb : b ≤ 2.5) (hb0 : 0 < b) :
    1/2 < a/b := by
  apply (lt_div_iff₀ hb0).2
  linarith
theorem count_bracket (x y d : ℝ) (h : x ≤ y+d) (h' : y ≤ x) : x-d ≤ y ∧ y ≤ x := by
  constructor <;> linarith

#print axioms self_energy_floor
#print axioms metric_floor
#print axioms complement_upper
#print axioms condition_number
#print axioms chebyshev_ratio
#print axioms self_energy_tail
#print axioms metric_tail
#print axioms half_gap
#print axioms coefficient_improvement
#print axioms scalar_resolvent
#print axioms ground_metric_lower
#print axioms count_bracket
end TFT.CONT.SpectralMetricKernels
