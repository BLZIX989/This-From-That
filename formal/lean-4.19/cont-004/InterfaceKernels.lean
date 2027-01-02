import Mathlib

namespace TFT.CONT.InterfaceKernels

theorem pure_count (m : ℕ) : 16 * (16*m^3) = 256*m^3 := by ring
theorem mixed_count : (4:ℕ)*3+4=16 := by norm_num
theorem star_edges : (8:ℕ)*3=24 := by norm_num
theorem root_bound : (3:ℚ)<(7/4)^2 := by norm_num
theorem complement_margin : (13:ℚ)/4-11/4=1/2 := by norm_num
theorem resolvent_floor (z q : ℝ) (hz : 13/4 ≤ z) (hq : q ≤ 11/4) :
    1/2 ≤ z-q := by linarith
theorem resolvent_upper (z q : ℝ) (hz : 13/4 ≤ z) (hq : q ≤ 11/4) :
    1/(z-q) ≤ 2 := by
  have h := resolvent_floor z q hz hq
  apply (div_le_iff₀ (show 0 < z-q by linarith)).2
  linarith
theorem metric_upper : (1:ℚ)+3*2^2=13 := by norm_num
theorem edge_margin : (34421:ℚ)/10000-13/4=1921/10000 := by norm_num
theorem freeze_factor (eps : ℝ) (h : 0 ≤ eps) : eps/ (1/2) = 2*eps := by ring
theorem schur_scalar (z p q c r x : ℝ) (h : (z-q)*r=c) :
    c*x*r+p*x-z*x=(p+c*r-z)*x := by ring
theorem derivative_scalar (z q c : ℝ) (hz : q < z) :
    0 ≤ c^2/(z-q)^2 := by positivity

#print axioms pure_count
#print axioms mixed_count
#print axioms star_edges
#print axioms root_bound
#print axioms complement_margin
#print axioms resolvent_floor
#print axioms resolvent_upper
#print axioms metric_upper
#print axioms edge_margin
#print axioms freeze_factor
#print axioms schur_scalar
#print axioms derivative_scalar
end TFT.CONT.InterfaceKernels
