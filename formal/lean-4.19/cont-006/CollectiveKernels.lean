import Mathlib
namespace TFT.CONT.CollectiveKernels

theorem strong_count (m : ℕ) : 4*(16*m^3)=64*m^3 := by ring
theorem complement_count : (12:ℕ)+16=28 := by norm_num
theorem attached_inverse : (1:ℚ)/(67/20-2/(67/20-2))=540/1009 := by norm_num
theorem leaf_inverse : (1:ℚ)/(67/20-1/(67/20-2/(67/20-2)))=20180/56803 := by norm_num
theorem positive_margin : (47:ℚ)/20*(47/20)-3-3*(20180/56803)*(47/20)=406627/22721200 := by norm_num
theorem strict_margin : (0:ℚ)<406627/22721200 := by norm_num
theorem window_margin : (17:ℚ)/5-67/20=1/20 := by norm_num
theorem spectral_floor (z d : ℝ) (hz : 17/5 ≤ z) (hd : d ≤ 67/20) :
    1/20 ≤ z-d := by linarith
theorem metric_upper : (1:ℚ)+3*20^2=1201 := by norm_num
theorem metric_lower : (1:ℚ)+3/8^2=67/64 := by norm_num
theorem path_ratio : ((4:ℚ)+67/20)/(4+17/5)=147/148 := by norm_num
theorem fixed_margin : (34421:ℚ)/10000-67/20=921/10000 := by norm_num
theorem fixed_inverse : (1:ℚ)/(921/10000)<11 := by norm_num
theorem taylor_factor : (3:ℚ)*20^3=24000 := by norm_num
theorem band_factor : (400:ℚ)*(7/4)=700 := by norm_num
theorem polar_factor : (2:ℚ)+(3/2)*4*3=20 := by norm_num
theorem total_factor : (20:ℚ)*700=14000 := by norm_num

#print axioms strong_count
#print axioms complement_count
#print axioms attached_inverse
#print axioms leaf_inverse
#print axioms positive_margin
#print axioms strict_margin
#print axioms window_margin
#print axioms spectral_floor
#print axioms metric_upper
#print axioms metric_lower
#print axioms path_ratio
#print axioms fixed_margin
#print axioms fixed_inverse
#print axioms taylor_factor
#print axioms band_factor
#print axioms polar_factor
#print axioms total_factor
end TFT.CONT.CollectiveKernels
