import Mathlib
namespace TFT.CONT.MatchingKernels

theorem affine_offset : (1:ℚ)/16-1/32=1/32 := by norm_num
theorem radial_derivative : (6:ℚ)/(2/5)^2<40 := by norm_num
theorem chord_error : (1:ℚ)/2*40*5/32=25/8 := by norm_num
theorem spin_transport_upper : (75:ℚ)/2+5/16<38 := by norm_num
theorem strong_chord_ratio : (1:ℚ)/2+75/(8*40)<3/4 := by norm_num
theorem spin_transport_lower : (1:ℚ)/16/3/8=1/384 := by norm_num
theorem finite_pair_count : (32:ℕ)+256+864+2048=3200 := by norm_num
theorem metric_ground_clock : (3:ℚ)/10*4=6/5 := by norm_num
theorem graph_norm : (1201:ℚ)<35^2 := by norm_num
theorem source_bound : (35:ℚ)*5/16+400*80*(7/4)+20*20*(7/4)<57000 := by norm_num
theorem metric_polar_bound : 2*(57000:ℕ)=114000 := by norm_num
theorem band_source_factor : 2*(40:ℕ)=80 := by norm_num
theorem eigenvalue_bracket (a b eps M : ℝ) (h : b ≤ a+eps) (ha : a ≤ M-eps) :
    b ≤ M := by linarith
theorem band_source_error (a b c : ℝ) (h : a ≤ b) (h' : b ≤ c) : a ≤ c := by linarith
theorem clock_error (m A Z : ℝ) (hm : 0 < m) (hA : 0 < A) :
    Z*(1/m+1/A)=Z/m+Z/A := by ring
theorem residue_triangle (a b e : ℝ) (h1 : a ≤ b+e) (h2 : b ≤ a+e) :
    |a-b| ≤ e := by
  rw [abs_le]
  constructor <;> linarith

#print axioms affine_offset
#print axioms radial_derivative
#print axioms chord_error
#print axioms spin_transport_upper
#print axioms strong_chord_ratio
#print axioms spin_transport_lower
#print axioms finite_pair_count
#print axioms metric_ground_clock
#print axioms graph_norm
#print axioms source_bound
#print axioms metric_polar_bound
#print axioms band_source_factor
#print axioms eigenvalue_bracket
#print axioms band_source_error
#print axioms clock_error
#print axioms residue_triangle
end TFT.CONT.MatchingKernels
