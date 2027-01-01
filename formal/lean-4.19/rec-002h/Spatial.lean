import Mathlib
namespace TFT.REC.Spatial

theorem neighbor_commutator (dx dy T : ℝ)
    (h₁ : dx^2 = 1) (h₂ : dy = -dx) :
    -dx*dy*T = T := by
  rw [h₂]
  nlinarith only [congrArg (fun a : ℝ => a*T) h₁]

theorem row_form (u v w : ℝ) :
    u*(w*(u-v)) + v*(w*(v-u)) = w*(u-v)^2 := by ring

theorem good_fraction (c p t avg : ℝ) (ht : 0 < t)
    (havg : c/4 ≤ avg) (hupper : avg ≤ p*(24*t)+c/8) :
    c/(192*t) ≤ p := by
  apply (div_le_iff₀ (show 0 < 192*t by positivity)).2
  nlinarith only [havg,hupper]

theorem finite_cross_window (c L H I : ℝ)
    (hfull : I+L+H ≤ -c/8) (hl : -c/32 ≤ L) (hh : -c/32 ≤ H) :
    I ≤ -c/16 := by linarith

theorem cross_variation (c R I W : ℝ)
    (hR : 0 < R) (hI : I ≤ -c/16) (hW : -I ≤ R*W) :
    c/(16*R) ≤ W := by
  apply (div_le_iff₀ (show 0 < 16*R by positivity)).2
  nlinarith only [hI,hW]

theorem short_time_response (c M τ hb χ : ℝ)
    (hM : 0 < M) (ht : 0 ≤ τ) (hh : 0 < hb)
    (htime : τ ≤ c*hb/(8*M))
    (hχ : c*τ/(4*hb^2)-M*τ^2/hb^3 ≤ χ) :
    c*τ/(8*hb^2) ≤ χ := by
  have htime' := (le_div_iff₀ (show 0 < 8*M by positivity)).1 htime
  have hprod := mul_le_mul_of_nonneg_right htime' ht
  have hden : 0 < hb^3 := by positivity
  have h1 : M*τ^2/hb^3 ≤ c*τ/(8*hb^2) := by
    apply (div_le_div_iff₀ hden (show 0 < 8*hb^2 by positivity)).2
    have h2 := mul_le_mul_of_nonneg_right hprod (show 0 ≤ hb^2 by positivity)
    nlinarith only [h2]
  have heq : c*τ/(4*hb^2) = 2*(c*τ/(8*hb^2)) := by field_simp <;> ring
  linarith only [hχ,h1,heq]

-- Counts of overlapping-edge chains from one vertex; n=0 denotes
-- the first edge, so the upper count is 4*7^n.
theorem chain_count (C : ℕ → ℕ) (h₀ : C 0 ≤ 4)
    (hs : ∀ n, C (n+1) ≤ 7*C n) : ∀ n, C n ≤ 4*7^n := by
  intro n
  induction n with
  | zero => simpa using h₀
  | succ n ih =>
    calc
      C (n+1) ≤ 7*C n := hs n
      _ ≤ 7*(4*7^n) := Nat.mul_le_mul_left 7 ih
      _ = 4*7^(n+1) := by rw [pow_succ]; ring

theorem chain_exponential_weight (μ d n q : ℝ)
    (hμ : 0 ≤ μ) (hd : d ≤ n) (hq : 0 ≤ q) :
    q ≤ Real.exp (μ*(n-d))*q := by
  have h : 1 ≤ Real.exp (μ*(n-d)) := by
    rw [← Real.exp_zero]
    apply Real.exp_le_exp.mpr
    exact mul_nonneg hμ (sub_nonneg.mpr hd)
  simpa using mul_le_mul_of_nonneg_right h hq

theorem physical_distance_envelope (μ d r h L A : ℝ)
    (hμ : 0 ≤ μ) (hh : 0 < h) (hL : 0 < L)
    (hd : r ≤ L*h*d) :
    Real.exp (A-μ*d) ≤ Real.exp (A-μ*(r/(L*h))) := by
  apply Real.exp_le_exp.mpr
  have h : r/(L*h) ≤ d := by
    apply (div_le_iff₀ (show 0 < L*h by positivity)).2
    nlinarith only [hd]
  linarith [mul_le_mul_of_nonneg_left h hμ]

theorem positive_fraction_nonzero (c t : ℝ) (hc : 0 < c) (ht : 0 < t) :
    0 < c/(192*t) := by positivity

#print axioms neighbor_commutator
#print axioms row_form
#print axioms good_fraction
#print axioms finite_cross_window
#print axioms cross_variation
#print axioms short_time_response
#print axioms chain_count
#print axioms chain_exponential_weight
#print axioms physical_distance_envelope
#print axioms positive_fraction_nonzero
end TFT.REC.Spatial
