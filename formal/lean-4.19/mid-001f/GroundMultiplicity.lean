import Mathlib

namespace TFT.MID.GroundMultiplicity

theorem quartet_rank (q : ℕ) : 4 ∣ 4*q := ⟨q, rfl⟩

theorem orbit_quantum (n ell : ℕ) : 16 ∣ (8*n)*(2*ell) := by
  refine ⟨n*ell, ?_⟩
  ring

theorem collapse_rank (r n : ℕ) (h : r = 16*n) : 16 ∣ r := ⟨n, h⟩

theorem rank_four_excluded : ¬ 16 ∣ (4:ℕ) := by decide

theorem rank_eight_excluded : ¬ 16 ∣ (8:ℕ) := by decide

theorem rank_twelve_excluded : ¬ 16 ∣ (12:ℕ) := by decide

theorem rank_sixteen_unit (n ell : ℕ) (hn : 1 ≤ n) (he : 1 ≤ ell)
    (h : n*ell = 1) : n = 1 ∧ ell = 1 := by
  have h1 : n ≤ n*ell := by
    calc
      n = n*1 := by simp
      _ ≤ n*ell := Nat.mul_le_mul_left n he
  have h2 : ell ≤ n*ell := by
    calc
      ell = 1*ell := by simp
      _ ≤ n*ell := Nat.mul_le_mul_right ell hn
  omega

theorem rounding_margin : (32:ℝ)/10000000 < 3/1000 := by norm_num

theorem residual_slack (r e d : ℝ) (h : r+e < d) : 0 < d-r-e := by linarith

theorem overlap_lower (r b d s : ℝ)
    (h1 : r*b^2 ≤ d+s) (h2 : d ≤ r^2*b^2/16) :
    r*b^2-r^2*b^2/16 ≤ s := by linarith only [h1,h2]

theorem rank_coefficient (r : ℝ) (h : r ≤ 12) : (1:ℝ)/4 ≤ 1-r/16 := by linarith

theorem coherence_constant (d b : ℝ) : d^2*b^2*(1-(12:ℝ)/16)/2 = d^2*b^2/8 := by ring

theorem compact_cover_coefficient (d L : ℝ) (hL : L ≠ 0) :
    d^2*(1/(2*L))^2/8 = d^2/(32*L^2) := by
  field_simp [hL] <;> ring <;> simp [hL]

#print axioms quartet_rank
#print axioms orbit_quantum
#print axioms collapse_rank
#print axioms rank_four_excluded
#print axioms rank_eight_excluded
#print axioms rank_twelve_excluded
#print axioms rank_sixteen_unit
#print axioms rounding_margin
#print axioms residual_slack
#print axioms overlap_lower
#print axioms rank_coefficient
#print axioms coherence_constant
#print axioms compact_cover_coefficient

end TFT.MID.GroundMultiplicity
