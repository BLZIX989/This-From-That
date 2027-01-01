import Mathlib
namespace TFT.REC.Source

theorem shift_pair (e n b l : ℝ) :
    ((e+2*l*b+l^2*n)+(e-2*l*b+l^2*n))/2=e+l^2*n := by ring

theorem square_completion (e n b l : ℝ) (hn : n ≠ 0) :
    e-2*l*b+l^2*n = e-b^2/n+n*(l-b/n)^2 := by
  field_simp
  <;> ring

theorem residual_shift_invariant (e n b s : ℝ) (hn : n ≠ 0) :
    (e+2*s*b+s^2*n)-(b+s*n)^2/n=e-b^2/n := by
  field_simp
  <;> ring

theorem residual_nonnegative (e n b : ℝ) (hn : 0 < n) (h : b^2 ≤ e*n) :
    0 ≤ e-b^2/n := by
  have hb : b^2/n ≤ e := (div_le_iff₀ hn).2 h
  linarith

theorem optimizer_bound (e n b B beta : ℝ) (hb : 0 < beta)
    (hn : beta ≤ n) (he : e ≤ B) (h : b^2 ≤ e*n) :
    (b/n)^2 ≤ B/beta := by
  have hn' : 0 < n := lt_of_lt_of_le hb hn
  have hB : 0 ≤ B := by
    have he' : 0 ≤ e := by
      by_contra! hh
      have := mul_neg_of_neg_of_pos hh hn'
      nlinarith [sq_nonneg b]
    exact le_trans he' he
  rw [div_pow]
  apply (div_le_div_iff₀ (sq_pos_of_pos hn') hb).2
  have h1 := mul_le_mul_of_nonneg_right h (le_of_lt hb)
  have h2 := mul_le_mul_of_nonneg_right he (mul_nonneg hn'.le hb.le)
  have h3 := mul_le_mul_of_nonneg_left hn (mul_nonneg hB hn'.le)
  nlinarith only [h1,h2,h3]

theorem window_lower (gamma R r low high : ℝ) (hR : 0 < R)
    (hl : low ≤ gamma/4) (hh : high ≤ gamma/4)
    (h : gamma ≤ low+R*r+high) : gamma/(2*R) ≤ r := by
  apply (div_le_iff₀ (show 0 < 2*R by positivity)).2
  nlinarith only [hl,hh,h]

theorem edge_lower (x y : ℝ) (h : x ≤ 8*y) : x/8 ≤ y := by linarith

theorem mixed_current_norm (a hb : ℝ) (hh : hb ≠ 0) :
    48*(a^2/(4*hb))^2 = 3*a^4/hb^2 := by
  field_simp
  <;> ring

#print axioms shift_pair
#print axioms square_completion
#print axioms residual_shift_invariant
#print axioms residual_nonnegative
#print axioms optimizer_bound
#print axioms window_lower
#print axioms edge_lower
#print axioms mixed_current_norm
end TFT.REC.Source
