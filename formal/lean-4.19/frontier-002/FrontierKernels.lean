import Mathlib
namespace TFT.Frontier002

theorem residual_square (b c z : ℝ) (hc : c ≠ 0) :
    b^2/c = 2*b*z-c*z^2+(b-c*z)^2/c := by
  field_simp [hc] <;> ring

theorem residual_lower (r c upper : ℝ) (hc : 0 < c) (hcu : c ≤ upper) :
    r^2/upper ≤ r^2/c := by
  apply div_le_div_of_nonneg_left (sq_nonneg r) hc hcu

theorem residual_upper (r c lower : ℝ) (hl : 0 < lower) (hlc : lower ≤ c) :
    r^2/c ≤ r^2/lower := by
  apply div_le_div_of_nonneg_left (sq_nonneg r) hl hlc

theorem normalized_gap (m l b1 b2 g : ℝ) (hm : 0 < m)
    (h1 : l ≤ b1) (h2 : b2 ≤ l-g/m^2) :
    g ≤ m^2*(b1-b2) := by
  have hp : 0 < m^2 := by positivity
  have h : g/m^2 ≤ b1-b2 := by linarith
  have h' := (div_le_iff₀ hp).mp h
  simpa [mul_comm] using h'

theorem inverse_transfer (g e d : ℝ) (hg : 0 < g) (he : 0 ≤ e)
    (h : 1/(1+d) ≤ 1/(1+g)+e) (hd : 0 ≤ d) :
    1/(1/(1+g)+e)-1 ≤ d := by
  have hg1 : 0 < 1+g := by linarith
  have hpos : 0 < 1/(1+g)+e := add_pos_of_pos_of_nonneg (one_div_pos.mpr hg1) he
  have hdp : 0 < 1+d := by linarith
  have h' := (div_le_iff₀ hdp).mp h
  have h'' := (div_le_iff₀ hpos).2 (by simpa [mul_comm] using h' :
    1 ≤ (1+d)*(1/(1+g)+e))
  linarith

theorem gauge_descent (q h target : ℝ) (hh : h ≠ 0) :
    q+2*h*(-(q+target+1)/(2*h)) = -target-1 := by
  field_simp [hh] <;> ring

theorem ward_lift (a b c x : ℝ) (hc : c ≠ 0) :
    a*x+b*(-b*x/c) = (a-b^2/c)*x := by
  field_simp [hc] <;> ring

theorem strang_scaling (n t k : ℝ) (hn : n ≠ 0) :
    n*k*(t/n)^3 = k*t^3/n^2 := by
  field_simp [hn] <;> ring

theorem dressing_ratio (delta v p q : ℝ) (h : 0 < delta-2*v)
    (hq : (delta-2*v)*q ≤ v*p) :
    q ≤ v*p/(delta-2*v) := by
  apply (le_div_iff₀ h).2
  simpa [mul_comm] using hq

#print axioms residual_square
#print axioms residual_lower
#print axioms residual_upper
#print axioms normalized_gap
#print axioms inverse_transfer
#print axioms gauge_descent
#print axioms ward_lift
#print axioms strang_scaling
#print axioms dressing_ratio
end TFT.Frontier002
