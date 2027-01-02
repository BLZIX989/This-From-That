import Mathlib

namespace TFT.MID.SoftClusters

theorem boundary_margin :
    (34421 : ℚ)/10000 - 34419/10000 = 1/5000 := by norm_num

theorem explicit_strip :
    (64:ℚ)/10240000 + 784/28800000000 ≤ 1/80000 := by norm_num

theorem explicit_bloch :
    (5:ℚ)/(901^2) + 200*900/28800000000 ≤ 1/80000 := by norm_num

theorem explicit_contraction :
    ((2:ℚ)*6^2/2400^2)/(1/40000) = 1/2 := by norm_num

theorem exponent_denominator :
    (2406:ℕ)*10240000 = 24637440000 := by norm_num

theorem prefactor :
    ((32:ℚ)*6^2)/(1/10240000)^2 = 120795955200000000 := by norm_num

theorem mass_contraction (a b k γ : ℝ)
    (hg : 0 < γ) (hb : 0 ≤ b) (hk : 2*k ≤ γ)
    (h : γ*a ≤ k*b) : a ≤ b/2 := by
  have hh := mul_le_mul_of_nonneg_right hk hb
  by_contra! hbad
  have hp := mul_pos hg (show 0 < 2*a-b by linarith)
  nlinarith

theorem mass_iteration (mass : ℕ → ℝ)
    (h : ∀ k, mass (k+1) ≤ mass k / 2) (h₀ : mass 0 ≤ 1) :
    ∀ k, mass k ≤ (1/2 : ℝ)^k := by
  intro k
  induction k with
  | zero => simpa using h₀
  | succ k ih =>
    rw [pow_succ]
    linarith [h k]

theorem region_norm (c t : ℝ) (h : (1-t)/8 ≤ c) (ht : t ≤ 1/2) :
    1/16 ≤ c := by linarith

theorem trial_rayleigh (energy mass cap : ℝ) (hc : 0 ≤ cap)
    (hm : 1/16 ≤ mass) (he : energy ≤ cap) : energy / mass ≤ 16*cap := by
  apply (div_le_iff₀ (show 0 < mass by linarith)).2
  nlinarith [mul_nonneg hc (show 0 ≤ mass - 1/16 by linarith)]

theorem reduced_count (r n : ℕ) (h : n = 4*r) (hn : 16 ≤ n) : 4 ≤ r := by omega

theorem projector_tail (ε energy weight cap : ℝ)
    (he : 0 < ε) (h : ε*weight ≤ energy) (hc : energy ≤ cap) :
    weight ≤ cap/ε := by
  apply (le_div_iff₀ he).2
  linarith

theorem soft_source_floor (δ : ℝ) :
    (1+δ)^2/(16*(1+δ^2)) - 1/16 = δ/(8*(1+δ^2)) := by
  have hp : (1:ℝ)+δ^2 ≠ 0 := by positivity
  field_simp [hp] <;> ring

theorem exact_soft_floor :
    (1/10240000 : ℚ)/(8*(1+(1/10240000 : ℚ)^2)) =
      1280000/104857600000001 := by norm_num

theorem soft_floor_positive :
    (0:ℚ) < 1280000/104857600000001 := by norm_num

theorem finite_witness (a e v : ℝ)
    (ha : 0 ≤ a-e) (hv : a-e ≤ v) :
    (a-e)^2 ≤ v^2 := by nlinarith [mul_nonneg (show 0 ≤ v-(a-e) by linarith) (show 0 ≤ v+(a-e) by linarith)]

#print axioms boundary_margin
#print axioms explicit_strip
#print axioms explicit_bloch
#print axioms explicit_contraction
#print axioms exponent_denominator
#print axioms prefactor
#print axioms mass_contraction
#print axioms mass_iteration
#print axioms region_norm
#print axioms trial_rayleigh
#print axioms reduced_count
#print axioms projector_tail
#print axioms soft_source_floor
#print axioms exact_soft_floor
#print axioms soft_floor_positive
#print axioms finite_witness

end TFT.MID.SoftClusters
