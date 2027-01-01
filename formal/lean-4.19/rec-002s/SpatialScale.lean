import Mathlib
namespace TFT.REC.SpatialScale

theorem window_order (d a g m : ℝ) (hd : 0 < d) (ha : 0 < a)
    (h : d*a*g ≤ m) : g ≤ m/(d*a) :=
  (le_div_iff₀ (mul_pos hd ha)).2 (by nlinarith only [h])

theorem extensive_count (p b c n mass : ℝ)
    (hb : 0 < b) (hc : 0 < c)
    (hlo : p*b ≤ mass) (hhi : mass ≤ p*(b/2)+n*c) :
    p*b/(2*c) ≤ n := by
  apply (div_le_iff₀ (show 0 < 2*c by positivity)).2
  nlinarith only [hlo,hhi]

theorem rank_removal (total discarded kept cap rank : ℝ)
    (h : total=discarded+kept) (hd : discarded ≤ cap*rank) :
    total-cap*rank ≤ kept := by linarith

theorem trace_fraction (p b c n : ℝ)
    (hc : 0 < c) (h : p*b-c*n ≥ p*b/2) :
    n ≤ p*b/(2*c) := by
  apply (le_div_iff₀ (show 0 < 2*c by positivity)).2
  nlinarith only [h]

theorem uniform_frame (lo hi trv mixed : ℝ)
    (hl : lo*trv ≤ mixed) (hh : mixed ≤ hi*trv) :
    lo*trv ≤ mixed ∧ mixed ≤ hi*trv := ⟨hl,hh⟩

theorem soft_tail (z a d b total tail : ℝ) (hd : 0 < d)
    (hza : z*a^4 ≤ total) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : d^2*tail ≤ b*z*a^6) :
    tail ≤ b*total*a^2/d^2 := by
  apply (le_div_iff₀ (sq_pos_of_pos hd)).2
  have hm := mul_le_mul_of_nonneg_right hza
    (show 0 ≤ b*a^2 by positivity)
  nlinarith only [h,hm]

theorem normalized_mass_upper (z a b cap mass : ℝ)
    (hb : 0 ≤ b) (hz : z*a^4 ≤ cap) (hm : mass ≤ b*(z*a^4)) :
    mass ≤ b*cap := le_trans hm (mul_le_mul_of_nonneg_left hz hb)

theorem row_bound (absVal bound n total : ℝ)
    (h : absVal ≤ bound) (hn : 0 ≤ n) (ht : total ≤ n*absVal) :
    total ≤ n*bound := le_trans ht (mul_le_mul_of_nonneg_left h hn)

theorem affine_quadratic (x y z : ℝ) :
    2*x^2+2*y^2+2*z^2+2*x*y+2*x*z+2*y*z =
    x^2+y^2+z^2+(x+y+z)^2 := by ring

theorem affine_floor (x y z : ℝ) :
    x^2+y^2+z^2 ≤ x^2+y^2+z^2+(x+y+z)^2 := by
  nlinarith [sq_nonneg (x+y+z)]

theorem phase_energy_identity (A e d q r : ℝ) :
    A*(e^2*q+r)-d*q=(A*e^2-d)*q+A*r := by ring

theorem cell_radius_integral (e : ℝ) (he : 0 < e) :
    (3*(e^3/3)*e^2)/e^3=e^2 := by
  field_simp
  <;> ring

theorem gap_constant : (2 : ℚ)/(23*4)=1/46 := by norm_num

theorem weak_wedge_band_constants : (3/4 : ℚ)/(4*432)=1/2304 := by norm_num

#print axioms window_order
#print axioms extensive_count
#print axioms rank_removal
#print axioms trace_fraction
#print axioms uniform_frame
#print axioms soft_tail
#print axioms normalized_mass_upper
#print axioms row_bound
#print axioms affine_quadratic
#print axioms affine_floor
#print axioms phase_energy_identity
#print axioms cell_radius_integral
#print axioms gap_constant
#print axioms weak_wedge_band_constants
end TFT.REC.SpatialScale
