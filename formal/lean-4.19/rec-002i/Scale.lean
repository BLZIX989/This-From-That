import Mathlib
namespace TFT.REC.Scale

theorem smooth_cross_bound (M N X a b : ℝ)
    (hM : 0 ≤ M) (hN : 0 ≤ N) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hm : M ≤ a^2) (hn : N ≤ b^2)
    (hx : X ≤ Real.sqrt (M*N)) : X ≤ a*b := by
  have hp : M*N ≤ a^2*b^2 :=
    mul_le_mul hm hn hN (sq_nonneg a)
  calc
    X ≤ Real.sqrt (M*N) := hx
    _ ≤ Real.sqrt (a^2*b^2) := Real.sqrt_le_sqrt hp
    _ = a*b := by rw [← mul_pow, Real.sqrt_sq (mul_nonneg ha hb)]

theorem current_budget (N : ℕ) (n : ℕ) (h : n ≤ 8*N) :
    2*n ≤ 16*N := by omega

theorem energy_bound_coeff (C L t h A D N : ℝ) (hN : N ≠ 0) :
    (8*N)*(2*C*h*L)*(2*A*(2*D+A))*t/N =
      32*C*L*t*h*A*(2*D+A) := by
  field_simp
  <;> ring

theorem scale_ratio (s a k m : ℝ) (hs : s ≠ 0) (hk : k ≠ 0) (hm : m ≠ 0) :
    (s*a/m^2)/(3*s*k) = a/(3*k*m^2) := by
  field_simp
  <;> ring

theorem scale_incompatibility_bound (s a k m B : ℝ)
    (hs : 0 ≤ s) (ha : 0 ≤ a) (hk : 0 < k) (hm : 0 < m)
    (hB : 3*s*k ≤ B) : s*a/m^2 ≤ B*a/(3*k*m^2) := by
  apply (div_le_div_iff₀ (sq_pos_of_pos hm) (by positivity : 0 < 3*k*m^2)).2
  have h := mul_le_mul_of_nonneg_right hB (show 0 ≤ a*m^2 by positivity)
  nlinarith only [h]

#print axioms smooth_cross_bound
#print axioms current_budget
#print axioms energy_bound_coeff
#print axioms scale_ratio
#print axioms scale_incompatibility_bound
end TFT.REC.Scale
