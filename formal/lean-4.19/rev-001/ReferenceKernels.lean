import Mathlib

/-! TFT-REV-001: scalar algebra of reference gauge-slice kernels.
The derivation of the coordinate equations from the respective actions is
analytical and independently symbolic, not part of these Lean statements. -/

namespace TFT.Rev001

def cone (t z : ℝ) : ℝ := z^2 - t^2

theorem maxwell_axial (t z a b c : ℝ) (hz : z ≠ 0) :
    (z^2*a = 0 ∧ cone t z*b = 0 ∧ cone t z*c = 0) ↔
      (a = 0 ∧ cone t z*b = 0 ∧ cone t z*c = 0) := by
  constructor
  · rintro ⟨ha, hb, hc⟩
    have hz2 : z^2 ≠ 0 := pow_ne_zero 2 hz
    exact ⟨(mul_eq_zero.mp ha).resolve_left hz2, hb, hc⟩
  · rintro ⟨rfl, hb, hc⟩
    exact ⟨by ring, hb, hc⟩

theorem einstein_axial (t z a b c d e f : ℝ) (hz : z ≠ 0) :
    (z^2*(d+f) = 0 ∧ z^2*b = 0 ∧ z^2*c = 0 ∧
      z^2*a - cone t z*f = 0 ∧ cone t z*e = 0 ∧
      z^2*a - cone t z*d = 0) ↔
    (a = 0 ∧ b = 0 ∧ c = 0 ∧ f = -d ∧
      cone t z*d = 0 ∧ cone t z*e = 0) := by
  constructor
  · rintro ⟨hdf, hb, hc, h11, he, h22⟩
    have hz2 : z^2 ≠ 0 := pow_ne_zero 2 hz
    have hdf' : d+f = 0 := (mul_eq_zero.mp hdf).resolve_left hz2
    have hf : f = -d := by linarith
    rw [hf] at h11
    have ha : z^2*a = 0 := by
      linear_combination (1/2 : ℝ)*h11 + (1/2 : ℝ)*h22
    have hd : cone t z*d = 0 := by
      rw [ha] at h22
      linarith
    exact ⟨(mul_eq_zero.mp ha).resolve_left hz2,
      (mul_eq_zero.mp hb).resolve_left hz2,
      (mul_eq_zero.mp hc).resolve_left hz2, hf, hd, he⟩
  · rintro ⟨ha, hb, hc, hf, hd, he⟩
    subst a
    subst b
    subst c
    subst f
    refine ⟨by ring, by ring, by ring, ?_, he, ?_⟩
    · calc
        z^2 * 0 - cone t z * (-d) = cone t z*d := by ring
        _ = 0 := hd
    · rw [hd] <;> ring

theorem off_cone_zero (t z x : ℝ) (hq : cone t z ≠ 0)
    (hx : cone t z*x = 0) : x = 0 :=
  (mul_eq_zero.mp hx).resolve_left hq

theorem null_cone_free (t z x : ℝ) (hq : cone t z = 0) :
    cone t z*x = 0 := by rw [hq, zero_mul]

theorem maxwell_gauge_slice (z a : ℝ) (hz : z ≠ 0) :
    a + z*(-a/z) = 0 := by field_simp <;> ring

theorem einstein_gauge_slice_diagonal (z h : ℝ) (hz : z ≠ 0) :
    h + z*(-h/(2*z)) + (-h/(2*z))*z = 0 := by
  field_simp <;> ring

theorem einstein_gauge_slice_offdiag (z h k xi : ℝ) (hz : z ≠ 0) :
    h + z*(-(h+xi*k)/z) + xi*k = 0 := by
  field_simp <;> ring

theorem normalization (i c : ℝ) (hi : i ≠ 0) :
    (i*c^2)/i = c^2 := by field_simp <;> ring

theorem positive_inverse_slope (s0 s1 : ℝ) (h0 : 0 < s0) (h1 : 0 < s1) :
    0 < s1/s0^2 := div_pos h1 (pow_pos h0 2)

-- Nonuniqueness: positivity alone permits distinct normalized speeds.
theorem unequal_positive_speeds :
    ∃ i1 i2 c1 c2 : ℝ, 0 < i1 ∧ 0 < i2 ∧ 0 < c1 ∧ 0 < c2 ∧ c1/i1 ≠ c2/i2 := by
  use 1, 1, 1, 4
  norm_num

#print axioms maxwell_axial
#print axioms einstein_axial
#print axioms off_cone_zero
#print axioms null_cone_free
#print axioms maxwell_gauge_slice
#print axioms einstein_gauge_slice_diagonal
#print axioms einstein_gauge_slice_offdiag
#print axioms normalization
#print axioms positive_inverse_slope
#print axioms unequal_positive_speeds

end TFT.Rev001
