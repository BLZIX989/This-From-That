import Mathlib

namespace TFT.MID.SeparatorObstruction

-- These are scalar and quantified closure kernels. The finite operator,
-- exact ring certificate, spatial lift and min-max steps are in the manuscript.
theorem certified_margin :
    (34421 : ℚ) / 10000 - 344205 / 100000 = 1 / 20000 := by norm_num

theorem interpolation_full (n : ℝ) (hn : 0 < n) :
    (48 / 5 : ℝ) * (2 / (8 * n^2)) = 12 / (5 * n^2) := by
  field_simp [ne_of_gt hn] <;> ring

theorem strip_mass (mass energy cap γ : ℝ)
    (hg : 0 < γ) (h₁ : γ * mass ≤ energy) (h₂ : energy ≤ cap) :
    mass ≤ cap / γ := by
  apply (le_div_iff₀ hg).2
  linarith

theorem strip_contraction (a b cost γ : ℝ)
    (hg : 0 < γ) (hb : 0 ≤ b) (hc : 2 * cost ≤ γ)
    (h : γ * a ≤ cost * b) : a ≤ b / 2 := by
  have hh := mul_le_mul_of_nonneg_right hc hb
  by_contra! bad
  have hp := mul_pos hg (show 0 < 2*a-b by linarith)
  nlinarith

theorem strip_iteration (mass : ℕ → ℝ)
    (h : ∀ k, mass (k+1) ≤ mass k / 2) (h₀ : mass 0 ≤ 1) :
    ∀ k, mass k ≤ (1/2 : ℝ)^k := by
  intro k
  induction k with
  | zero => simpa using h₀
  | succ k ih =>
    rw [pow_succ]
    linarith [h k]

theorem symmetric_norm (c a : ℝ) (ha : 0 ≤ a)
    (hsmall : a ≤ 1/2) (h : 1-a ≤ 2*c) : 1/4 ≤ c := by
  linarith

theorem rayleigh_bound (e n cap : ℝ) (hc : 0 ≤ cap)
    (hn : 1/4 ≤ n) (he : e ≤ cap) : e / n ≤ 4 * cap := by
  have hp : 0 < n := by linarith
  apply (div_le_iff₀ hp).2
  nlinarith [mul_nonneg hc (show 0 ≤ n - 1/4 by linarith)]

-- Epsilon closure, assuming the rank/min-max bound in the manuscript.
theorem normalized_gap_small (m C gap ε : ℝ)
    (hm : 0 < m) (hε : 0 < ε)
    (h : m^4 * gap ≤ C) (hC : C < ε*m^2) : m^2 * gap < ε := by
  by_contra! hlarge
  have hmul : ε*m^2 ≤ m^4*gap := calc
    ε*m^2 ≤ (m^2*gap)*m^2 := mul_le_mul_of_nonneg_right hlarge (sq_nonneg m)
    _ = m^4*gap := by ring
  linarith

theorem no_positive_uniform_floor (gap : ℕ → ℝ) (C : ℝ) (m₀ : ℕ)
    (h : ∀ m ≥ m₀, (m : ℝ)^4 * gap m ≤ C) :
    ∀ ε : ℝ, 0 < ε → ∃ N : ℕ, ∀ m ≥ N, (m : ℝ)^2 * gap m < ε := by
  intro ε hε
  obtain ⟨n, hn⟩ := exists_nat_gt (max 1 (C/ε))
  refine ⟨max m₀ n, ?_⟩
  intro m hm
  have hnm : n ≤ m := le_trans (le_max_right _ _) hm
  have hₘ : (n : ℝ) ≤ (m : ℝ) := by exact_mod_cast hnm
  have h1 : (1 : ℝ) < m := lt_of_lt_of_le (lt_of_le_of_lt (le_max_left _ _) hn) hₘ
  have hr : C/ε < (m : ℝ) := lt_of_lt_of_le (lt_of_le_of_lt (le_max_right _ _) hn) hₘ
  have hce : C < ε*(m : ℝ) := by
    have hh := (div_lt_iff₀ hε).mp hr
    linarith
  have hsq : (m : ℝ) ≤ (m : ℝ)^2 := by
    nlinarith [mul_nonneg (show 0 ≤ (m : ℝ) by linarith) (show 0 ≤ (m : ℝ)-1 by linarith)]
  have hbound := mul_le_mul_of_nonneg_left hsq (le_of_lt hε)
  exact normalized_gap_small (m : ℝ) C (gap m) ε (by linarith) hε
    (h m (le_trans (le_max_left _ _) hm)) (lt_of_lt_of_le hce hbound)

-- A spectral-tail estimate after the spectral theorem supplies ε*weight ≤ moment.
theorem spectral_tail (ε weight moment cap : ℝ) (hε : 0 < ε)
    (h₁ : ε * weight ≤ moment) (h₂ : moment ≤ cap) : weight ≤ cap/ε := by
  exact strip_mass weight moment cap ε hε h₁ h₂

theorem euclidean_soft_floor (mass corr moment error τ cap : ℝ)
    (ht : 0 ≤ τ) (hm : 1-error ≤ mass) (he : moment ≤ cap*error)
    (hc : mass-τ*moment ≤ corr) :
    1-(1+τ*cap)*error ≤ corr := by
  have h := mul_le_mul_of_nonneg_left he ht
  nlinarith

#print axioms certified_margin
#print axioms interpolation_full
#print axioms strip_mass
#print axioms strip_contraction
#print axioms strip_iteration
#print axioms symmetric_norm
#print axioms rayleigh_bound
#print axioms normalized_gap_small
#print axioms no_positive_uniform_floor
#print axioms spectral_tail
#print axioms euclidean_soft_floor

end TFT.MID.SeparatorObstruction
