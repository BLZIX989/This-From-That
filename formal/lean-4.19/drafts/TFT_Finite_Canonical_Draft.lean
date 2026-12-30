import Mathlib

/-!
This compilation candidate targets Lean 4.19.0 / Mathlib v4.19.0.
It has NOT been compiled in the current workspace.
These statements only certify algebra and arithmetic sublemmas; they do not
formalize the twisted graph, physical Fock construction, or spectral theory.
-/
namespace TFT.FiniteCanonical

theorem chainSize (k : ℕ) (hk : 1 ≤ k) :
    600 * k - 2 * (k - 1) = 598 * k + 2 := by omega

theorem largestCounts :
    598 * (16 : ℕ) + 2 = 9570 ∧
    2 * 9570 = 19140 ∧ 48 * 9570 = 459360 ∧
    50 * 9570 = 478500 := by norm_num

theorem localMultiplicities :
    ((2 : ℕ)^24 + 3 * 2^12) / 4 = 4197376 ∧
    (2^24 - 2^12) / 4 = 4193280 := by norm_num

theorem singletonModeCounts :
    (28696 : ℕ) + 14 = 3 * 9570 ∧
    6 * 28696 = 172176 ∧ 6 * 14 = 84 := by norm_num

theorem virtualEnergy (U k : ℝ) :
    U/2 * (1^2 + 1^2) + k = U + k := by ring

theorem atomicEnergyBound (U k : ℝ) (hU : 0 < U) (hk : 0 < k)
    (p q : ℕ) (hne : p ≠ 0 ∨ q ≠ 0) :
    min U k ≤ U * (p : ℝ) + k * (q : ℝ) := by
  have hp : 0 ≤ (p : ℝ) := by positivity
  have hq : 0 ≤ (q : ℝ) := by positivity
  rcases hne with h | h
  · have hp1 : (1 : ℝ) ≤ p := by exact_mod_cast (Nat.one_le_iff_ne_zero.mpr h)
    have h1 : U ≤ U * (p : ℝ) := by simpa using mul_le_mul_of_nonneg_left hp1 hU.le
    exact (min_le_left U k).trans (h1.trans (le_add_of_nonneg_right (mul_nonneg hk.le hq)))
  · have hq1 : (1 : ℝ) ≤ q := by exact_mod_cast (Nat.one_le_iff_ne_zero.mpr h)
    have h1 : k ≤ k * (q : ℝ) := by simpa using mul_le_mul_of_nonneg_left hq1 hk.le
    exact (min_le_right U k).trans (h1.trans (le_add_of_nonneg_left (mul_nonneg hU.le hp)))

theorem bandIsolation (g a B : ℝ) (h : 2 * |a| * B < g) :
    0 < g - 2 * |a| * B := sub_pos.mpr h

theorem largestNormThreshold :
    (1 : ℚ)/(192 * 9570) = 1/1837440 := by norm_num

theorem spectralProbe :
    let m1 : ℚ := (1/5 + 1/10)/2
    let m3 : ℚ := ((1/5)^3 + (1/10)^3)/2
    let m5 : ℚ := ((1/5)^5 + (1/10)^5)/2
    m1*m5/m3^2-1=2/9 ∧ (28/15 : ℚ)-(1+55/21)/2=2/35 := by norm_num

#print axioms chainSize
#print axioms largestCounts
#print axioms localMultiplicities
#print axioms singletonModeCounts
#print axioms virtualEnergy
#print axioms atomicEnergyBound
#print axioms bandIsolation
#print axioms largestNormThreshold
#print axioms spectralProbe
end TFT.FiniteCanonical
