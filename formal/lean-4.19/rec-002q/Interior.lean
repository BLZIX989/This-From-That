import Mathlib
namespace TFT.REC.Interior

theorem kernel_identity (x : ℝ) :
    4/(4+x^2)-1/(1+x^2) = 3*x^2/((4+x^2)*(1+x^2)) := by
  have h1 : (4+x^2 : ℝ) ≠ 0 := ne_of_gt (by positivity)
  have h2 : (1+x^2 : ℝ) ≠ 0 := ne_of_gt (by positivity)
  field_simp
  <;> ring

theorem kernel_nonneg (x : ℝ) :
    0 ≤ 3*x^2/((4+x^2)*(1+x^2)) := by positivity

theorem kernel_max (x : ℝ) :
    3*x^2/((4+x^2)*(1+x^2)) ≤ 1/3 := by
  apply (div_le_iff₀ (show 0 < (4+x^2)*(1+x^2) by positivity)).2
  nlinarith [sq_nonneg (x^2-2)]

theorem kernel_low (x : ℝ) :
    3*x^2/((4+x^2)*(1+x^2)) ≤ 3*x^2/4 := by
  have h : (4 : ℝ) ≤ (4+x^2)*(1+x^2) := by nlinarith [sq_nonneg (x^2)]
  exact div_le_div_of_nonneg_left (by positivity) (by norm_num) h

theorem kernel_high (x : ℝ) (hx : x ≠ 0) :
    3*x^2/((4+x^2)*(1+x^2)) ≤ 3/x^2 := by
  apply (div_le_div_iff₀ (show 0 < (4+x^2)*(1+x^2) by positivity) (sq_pos_of_ne_zero hx)).2
  nlinarith [sq_nonneg x]

theorem interior_window (w low mid high mass : ℝ)
    (hw : w ≤ low+mid+high) (hl : low ≤ w/4)
    (hh : high ≤ w/4) (hm : mid ≤ mass/3) :
    3*w/2 ≤ mass := by linarith

theorem penalty_selection (q cap eps m0 m1 : ℝ)
    (hq : 0 < q) (he : 0 < eps) (hz : 0 ≤ m0)
    (hc : m1 ≤ cap) (hp : q/2 ≤ m1-q*m0/(1152*eps^2)) :
    q/2 ≤ m1 ∧ m0 ≤ 1152*cap*eps^2/q := by
  have hn : 0 ≤ q*m0/(1152*eps^2) := by positivity
  constructor
  · linarith
  · apply (le_div_iff₀ hq).2
    have h' : q*m0/(1152*eps^2) ≤ cap := by linarith
    have := (div_le_iff₀ (show 0 < 1152*eps^2 by positivity)).1 h'
    nlinarith only [this]

theorem commutator_moment_test (d q b : ℝ)
    (hb : 0 < b) (h : d^2 ≤ q*b) : d^2/b ≤ q := by
  exact (div_le_iff₀ hb).2 h

theorem even_witness (lead err d : ℝ)
    (hl : d ≤ lead) (he : err ≤ d/2) : d/2 ≤ lead-err := by linarith

#print axioms kernel_identity
#print axioms kernel_nonneg
#print axioms kernel_max
#print axioms kernel_low
#print axioms kernel_high
#print axioms interior_window
#print axioms penalty_selection
#print axioms commutator_moment_test
#print axioms even_witness
end TFT.REC.Interior
