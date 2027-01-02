import Mathlib
namespace TFT.CONT.FoldingKernels

theorem supercell_dim : (8:ℕ)*96=768 := by norm_num
theorem fold_character : (-1:ℤ)^2=1 := by norm_num
theorem folding_gap : (34421:ℚ)/10000-10/3=3263/30000 := by norm_num
theorem positive_folding_gap : (0:ℚ)<3263/30000 := by norm_num
theorem next_alias_bound : (33:ℚ)/10<34421/10000 := by norm_num
theorem complement_gap : (34421:ℚ)/10000-3>2/5 := by norm_num
theorem self_energy_local : (80:ℚ)*4+1200*4=5120 := by norm_num
theorem metric_local : (1400:ℚ)*4+48000*4=197600 := by norm_num
theorem hessian_off_lower (a b c : ℝ) (ha : a ≤ -48/1000) (hb : b ≤ -48/1000)
    (hc : -154/1000 ≤ c) : -29/1000 ≤ (c-a-b)/2 := by linarith
theorem hessian_off_upper (a b c : ℝ) (ha : -53/1000 ≤ a) (hb : -53/1000 ≤ b)
    (hc : c ≤ -148/1000) : (c-a-b)/2 ≤ -21/1000 := by linarith
theorem stiffness_floor : (25:ℚ)/1000-(3+2*4)/1000=7/500 := by norm_num
theorem stiffness_ceiling : (100:ℚ)/1000+(3+2*4)/1000=111/1000 := by norm_num
theorem quadratic_factor (x : ℝ) : 4*(x/2)^2=x^2 := by ring
theorem quartic_factor (x : ℝ) : 4*(x/2)^4=x^4/4 := by ring

#print axioms supercell_dim
#print axioms fold_character
#print axioms folding_gap
#print axioms positive_folding_gap
#print axioms next_alias_bound
#print axioms complement_gap
#print axioms self_energy_local
#print axioms metric_local
#print axioms hessian_off_lower
#print axioms hessian_off_upper
#print axioms stiffness_floor
#print axioms stiffness_ceiling
#print axioms quadratic_factor
#print axioms quartic_factor
end TFT.CONT.FoldingKernels
