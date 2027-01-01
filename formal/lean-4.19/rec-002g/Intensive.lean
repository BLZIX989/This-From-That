import Mathlib
namespace TFT.REC.Intensive

theorem occupation_double_commutator (x y t : ℝ)
    (h : (x-y)^2=1) : -(x-y)^2*t = -t := by rw [h]; ring

theorem fourier_pair_cost (U κ : ℝ) :
    (12*U+36*(U+κ))/48 = U+3*κ/4 := by ring

theorem ritz_numerator (a D : ℝ) (hD : 0 < D) :
    48*D*(a/D)^2-96*a*(a/D) = -(48*a^2/D) := by
  field_simp
  ring

theorem ritz_negative (a D : ℝ) (ha : a ≠ 0) (hD : 0 < D) :
    -(48*a^2/D)/(1+48*a^2/D^2) < 0 := by
  apply div_neg_of_neg_of_pos
  · exact neg_neg_of_pos (by positivity)
  · positivity

theorem matching_energy (N e E : ℝ) (hN : 0 < N)
    (hE : E ≤ -(N/2)*e) : e/2 ≤ -E/N := by
  apply (le_div_iff₀ hN).2
  linarith

-- Local star current: 48 positive one-body singular directions of size two.
theorem star_norm_count : (48 : ℕ) * 2 = 96 := by decide

-- Pointwise spectral split, valid for positive spectral weights and energies.
theorem spectral_split (δ R E w : ℝ) (hδ : 0 < δ) (hR : 0 < R)
    (hE : 0 ≤ E) (hw : 0 ≤ w) :
    E*w ≤ δ*w + (if δ ≤ E ∧ E ≤ R then R*w else 0) + E^2*w/R := by
  have hp : 0 ≤ E^2*w/R := by positivity
  by_cases hl : δ ≤ E
  · by_cases hh : E ≤ R
    · rw [if_pos ⟨hl,hh⟩]
      have h := mul_le_mul_of_nonneg_right hh hw
      have hδw : 0 ≤ δ*w := by positivity
      linarith
    · rw [if_neg (fun h => hh h.2)]
      have h := mul_le_mul_of_nonneg_right (le_of_lt (lt_of_not_ge hh)) (show 0 ≤ E*w by positivity)
      have h' : E*w ≤ E^2*w/R := by
        apply (le_div_iff₀ hR).2
        nlinarith only [h]
      have hδw : 0 ≤ δ*w := by positivity
      linarith
  · rw [if_neg (fun h => hl h.1)]
    have h := mul_le_mul_of_nonneg_right (le_of_lt (lt_of_not_ge hl)) hw
    linarith

theorem window_bound (c M0 M2 δ R W M1 : ℝ)
    (hR : 0 < R) (hM1 : c ≤ M1)
    (hsplit : M1 ≤ δ*M0 + R*W + M2/R)
    (hl : δ*M0 ≤ c/4) (hh : M2/R ≤ c/4) :
    c/(2*R) ≤ W := by
  apply (div_le_iff₀ (show 0 < 2*R by positivity)).2
  nlinarith only [hM1,hsplit,hl,hh]

theorem window_parameters (c M0 M2 : ℝ)
    (hc : 0 < c) (hM0 : 0 < M0) (hM2 : 0 < M2) :
    (c/(4*M0))*M0=c/4 ∧ M2/(4*M2/c)=c/4 := by
  constructor <;> field_simp <;> ring

theorem tail_weight (E R w : ℝ) (hR : 0 < R) (hE : R ≤ E)
    (hw : 0 ≤ w) : w ≤ E^2*w/R^2 := by
  apply (le_div_iff₀ (show 0 < R^2 by positivity)).2
  have hh : R^2 ≤ E^2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hE) (show 0 ≤ E+R by linarith)]
  nlinarith only [mul_le_mul_of_nonneg_right hh hw]

theorem inverse_tail (E R w : ℝ) (hR : 0 < R) (hE : R ≤ E)
    (hw : 0 ≤ w) : w/E ≤ E^2*w/R^3 := by
  have hEp : 0 < E := lt_of_lt_of_le hR hE
  apply (div_le_div_iff₀ hEp (show 0 < R^3 by positivity)).2
  have h3 : R^3 ≤ E^3 := by gcongr
  nlinarith only [mul_le_mul_of_nonneg_right h3 hw]

#print axioms occupation_double_commutator
#print axioms fourier_pair_cost
#print axioms ritz_numerator
#print axioms ritz_negative
#print axioms matching_energy
#print axioms star_norm_count
#print axioms spectral_split
#print axioms window_bound
#print axioms window_parameters
#print axioms tail_weight
#print axioms inverse_tail
end TFT.REC.Intensive
