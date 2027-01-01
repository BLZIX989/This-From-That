import Mathlib
namespace TFT.REC.SourceTransfer

theorem compressed_commutator {R : Type*} [Ring R] (p a b : R) :
    p*a*p*b*p-p*b*p*a*p =
    p*(a*b-b*a)*p-p*a*(1-p)*b*p+p*b*(1-p)*a*p := by noncomm_ring

theorem filter_x_bound (x : ℝ) (hx : 0 ≤ x) :
    x/(1+x^2)^2 ≤ 1/2 := by
  have h : 0 < (1+x^2)^2 := by positivity
  apply (div_le_iff₀ h).2
  nlinarith [sq_nonneg (x-1), sq_nonneg (x^2)]

theorem filter_local_bound (x : ℝ) :
    x^2/(1+x^2)^2 ≤ 1/4 := by
  apply (div_le_iff₀ (show 0 < (1+x^2)^2 by positivity)).2
  nlinarith [sq_nonneg (1-x^2)]

theorem filter_low_bound (e l : ℝ) (he : 0 ≤ e) (hl : 0 < l) :
    e*(l^2/(l^2+e^2))^2 ≤ e := by
  have h : 0 ≤ l^2/(l^2+e^2) := by positivity
  have h' : l^2/(l^2+e^2) ≤ 1 := by
    apply (div_le_iff₀ (show 0 < l^2+e^2 by positivity)).2
    nlinarith [sq_nonneg e]
  have hs : (l^2/(l^2+e^2))^2 ≤ 1 := by nlinarith [mul_nonneg h (sub_nonneg.mpr h')]
  nlinarith [mul_le_mul_of_nonneg_left hs he]

theorem filter_tail_bound (e l : ℝ) (he : 0 < e) (hl : 0 < l) :
    e*(l^2/(l^2+e^2))^2 ≤ l^4/e^3 := by
  have hh : l^2/(l^2+e^2) ≤ l^2/e^2 := by
    apply div_le_div_of_nonneg_left (sq_nonneg l) (by positivity)
    nlinarith [sq_nonneg l]
  have hs : (l^2/(l^2+e^2))^2 ≤ (l^2/e^2)^2 := by
    have h1 : 0 ≤ l^2/(l^2+e^2) := by positivity
    have h2 : 0 ≤ l^2/e^2 := by positivity
    nlinarith [mul_nonneg (sub_nonneg.mpr hh) (add_nonneg h2 h1)]
  calc
    e*(l^2/(l^2+e^2))^2 ≤ e*(l^2/e^2)^2 := mul_le_mul_of_nonneg_left hs he.le
    _ = l^4/e^3 := by field_simp <;> ring

theorem contact_lower (c a l full lo : ℝ)
    (hfull : c*a ≤ full) (hlo : lo ≤ 576*l) :
    c*a-576*l ≤ full-lo := by linarith

theorem window_mean_variance (m0 m1 m2 : ℝ)
    (hm : 0 < m0) (h : m1^2 ≤ m0*m2) :
    0 ≤ m2/m0-(m1/m0)^2 := by
  apply (mul_le_mul_left (sq_pos_of_pos hm)).mp
  have h' : m0^2*(m2/m0-(m1/m0)^2)=m0*m2-m1^2 := by
    field_simp <;> ring
  rw [mul_zero,h']
  linarith

theorem concentration_algebra (s v r tail : ℝ)
    (hr : 0 < r) (h : r^2*tail ≤ s*v) :
    tail ≤ s*v/r^2 := by
  apply (le_div_iff₀ (sq_pos_of_pos hr)).2
  nlinarith only [h]

theorem residue_bound (v xi s w C : ℝ)
    (hv : 0 < v) (hx : 0 < xi)
    (hw : 0 ≤ w) (hE : v*xi*w ≤ s) (hs : s ≤ C*xi^2) :
    w ≤ C*xi/v := by
  apply (le_div_iff₀ hv).2
  apply (mul_le_mul_right hx).mp
  nlinarith only [hE,hs]

theorem finite_time_test (F t u h d q : ℝ)
    (hF : 0 ≤ F) (ht : 0 < t) (hu : 0 < u) (hh : 0 < h)
    (hd : F/2 ≤ d) (hvar : d^2*h ≤ 2*t*u*q) :
    h*F^2/(8*t*u) ≤ q := by
  have hsq : (F/2)^2 ≤ d^2 := by
    nlinarith [mul_nonneg (show 0 ≤ d-F/2 by linarith) (show 0 ≤ d+F/2 by linarith)]
  have h1 := mul_le_mul_of_nonneg_right hsq hh.le
  apply (div_le_iff₀ (show 0 < 8*t*u by positivity)).2
  nlinarith only [h1,hvar]

theorem equal_moment_toy (e : ℝ) (he : 0 < e) :
    (1/e)*e=1 := by field_simp

#print axioms compressed_commutator
#print axioms filter_x_bound
#print axioms filter_local_bound
#print axioms filter_low_bound
#print axioms filter_tail_bound
#print axioms contact_lower
#print axioms window_mean_variance
#print axioms concentration_algebra
#print axioms residue_bound
#print axioms finite_time_test
#print axioms equal_moment_toy
end TFT.REC.SourceTransfer
