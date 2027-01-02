import Mathlib
namespace TFT.CONT.FaceKernels

theorem ports : (4:ℕ)*4=16 := by norm_num
theorem mixed_split : (4:ℕ)+4+8=16 := by norm_num
theorem star_sq : (2:ℚ)/(13/4-2)=8/5 := by norm_num
theorem first_margin : (13:ℚ)/4-8/5=33/20 := by norm_num
theorem first_inverse : (1:ℚ)/(33/20)=20/33 := by norm_num
theorem second_margin : (13:ℚ)/4-20/33=349/132 := by norm_num
theorem weak_bound : (1:ℚ)/(349/132)=132/349 := by norm_num
theorem strong_bound : (3:ℚ)/(4+11/4)=4/9 := by norm_num
theorem rank_gap : (4:ℚ)/9-132/349=208/3141 := by norm_num
theorem cutoff : (132:ℚ)/349<2/5 ∧ (2:ℚ)/5<4/9 := by norm_num
theorem sylvester_margin : (4:ℚ)/5-132/349>1/3 := by norm_num
theorem witness_transfer (w e : ℝ) (h : 1/4+e < w) : 1/4 < w-e := by linarith

#print axioms ports
#print axioms mixed_split
#print axioms star_sq
#print axioms first_margin
#print axioms first_inverse
#print axioms second_margin
#print axioms weak_bound
#print axioms strong_bound
#print axioms rank_gap
#print axioms cutoff
#print axioms sylvester_margin
#print axioms witness_transfer
end TFT.CONT.FaceKernels
