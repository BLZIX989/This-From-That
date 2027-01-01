import Mathlib
namespace TFT.REC.Coercivity

theorem incidence_weights (i e : ℝ) :
    (2*i)/2+(6*e)/6=i+e := by ring

theorem constant_reduction (a c hb : ℝ) (hh : hb ≠ 0) :
    (a*c/(8*hb))^2/1920=a^2*c^2/(122880*hb^2) := by
  field_simp
  <;> ring

theorem mass_lower (W B C b : ℝ) (hW : 0 ≤ W)
    (hb : 0 < b) (hB : B ≤ b) (h : C^2 ≤ W*B) : C^2/b ≤ W := by
  apply (div_le_iff₀ hb).2
  exact le_trans h (mul_le_mul_of_nonneg_left hB hW)

theorem positive_from_product (Q X F : ℝ) (hQ : 0 ≤ Q)
    (hF : 0 < F) (h : F^2 ≤ Q*X) : 0 < Q := by
  by_contra! hq
  have he : Q=0 := le_antisymm hq hQ
  rw [he, zero_mul] at h
  nlinarith

theorem inverse_bound (Q X F : ℝ) (hQ : 0 < Q)
    (h : F^2 ≤ Q*X) : F^2/Q ≤ X := by
  apply (div_le_iff₀ hQ).2
  nlinarith only [h]

theorem conditional_moment (Q X F C : ℝ) (hQ : 0 ≤ Q)
    (hC : 0 < C) (hX : X ≤ C) (h : F^2 ≤ Q*X) :
    F^2/C ≤ Q := by
  apply (div_le_iff₀ hC).2
  exact le_trans h (mul_le_mul_of_nonneg_left hX hQ)

theorem basis_fraction (w B p : ℝ) (hB : 0 < B)
    (h : w ≤ w/2+p*B) : w/(2*B) ≤ p := by
  apply (div_le_iff₀ (show 0 < 2*B by positivity)).2
  nlinarith only [h]

theorem soft_weight (w mass low high Q eta : ℝ) (heta : 0 < eta)
    (hw : w ≤ mass) (hs : mass=low+high) (hq : eta*high ≤ Q) :
    w-Q/eta ≤ low := by
  have hh : high ≤ Q/eta := (le_div_iff₀ heta).2 (by nlinarith only [hq])
  linarith

theorem finite_window (q low high R w : ℝ) (hR : 0 < R)
    (hl : low ≤ q/4) (hh : high ≤ q/4)
    (h : q ≤ low+R*w+high) : q/(2*R) ≤ w := by
  apply (div_le_iff₀ (show 0 < 2*R by positivity)).2
  nlinarith only [hl,hh,h]

#print axioms incidence_weights
#print axioms constant_reduction
#print axioms mass_lower
#print axioms positive_from_product
#print axioms inverse_bound
#print axioms conditional_moment
#print axioms basis_fraction
#print axioms soft_weight
#print axioms finite_window
end TFT.REC.Coercivity
