import Mathlib.Analysis.SpecialFunctions.Gaussian.FourierTransform
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Tactic

open scoped BigOperators Matrix
open Finset
namespace TFT.Bridge003

-- Finite balanced directed flow sees no gradient phase.
theorem gradient_cancellation {ι : Type*} [Fintype ι]
    (f : ι → ι → ℝ) (v : ι → ℝ)
    (hb : ∀ i, (∑ j, f i j) = ∑ j, f j i) :
    (∑ i, ∑ j, f i j * (v j - v i)) = 0 := by
  simp_rw [mul_sub, sum_sub_distrib]
  have h : (∑ i, ∑ j, f i j * v j) = ∑ i, ∑ j, f i j * v i := by
    rw [sum_comm]
    apply sum_congr rfl
    intro i _
    rw [← sum_mul, ← sum_mul, hb i]
  rw [h, sub_self]

-- Particle-hole selection, stated as an algebraic compression identity.
theorem odd_compression_zero {ι : Type*} [Fintype ι] [DecidableEq ι]
    (P C J : Matrix ι ι ℂ) (hl : P*C=P) (hr : C*P=P)
    (hodd : C*J*C = -J) : P*J*P = 0 := by
  have h : P*J*P = -(P*J*P) := calc
    _ = P*(C*J*C)*P := by
      rw [← Matrix.mul_assoc, ← Matrix.mul_assoc, hl]
      rw [Matrix.mul_assoc (P*J) C P, hr]
    _ = -(P*J*P) := by rw [hodd]; simp
  ext i j
  have hh := congrArg (fun M : Matrix ι ι ℂ => M i j) h
  change (P*J*P) i j = -((P*J*P) i j) at hh
  change (P*J*P) i j = 0
  linear_combination (1/2 : ℂ) * hh

-- Forward/reverse virtual ranges: the phase-modulated Gram does not vary.
theorem phase_gram_invariant {ι : Type*} [Fintype ι] [DecidableEq ι]
    (X Y : Matrix ι ι ℂ) (z : ℂ)
    (hz : star z * z = 1) (hxy : Xᴴ * Y = 0) (hyx : Yᴴ * X = 0) :
    (z • X + star z • Y)ᴴ * (z • X + star z • Y) = Xᴴ*X + Yᴴ*Y := by
  have hz' : z * star z = 1 := by rw [mul_comm, hz]
  simp only [Matrix.conjTranspose_add, Matrix.conjTranspose_smul, star_star,
    add_mul, mul_add, Matrix.smul_mul, Matrix.mul_smul, smul_smul, hxy, hyx,
    smul_zero, zero_add, add_zero, hz, hz', one_smul]

theorem channel_static_cancellation (S a U k : ℝ) :
    2*a^2*(S/4)*(1/U+3/(U+k)) =
      2*S*(a^2/4*(1/U+3/(U+k))) := by ring

theorem spectral_subtraction (w D x : ℝ) (hD : 0 < D) (hx : x^2 < D^2) :
    2*w*D/(D^2-x^2)-2*w/D = 2*w*x^2/(D*(D^2-x^2)) := by
  have hne : D^2-x^2 ≠ 0 := sub_ne_zero.mpr (ne_of_gt hx)
  field_simp [hD.ne',hne]
  ring

theorem positive_dynamic_weight (S U k : ℝ) (hs : 0 < S) (hu : 0 < U) (hk : 0 < k) :
    0 < S/2*(1/U^3+3/(U+k)^3) := by positivity

theorem large_mean_enclosure (S N : ℝ) (hn : 0 < N)
    (hlo : 96*N ≤ S) (hhi : S ≤ 102*N) :
    24 ≤ S/(4*N) ∧ S/(4*N) ≤ 51/2 := by
  constructor
  · apply (le_div_iff₀ (by positivity : 0 < 4*N)).2
    linarith
  · apply (div_le_iff₀ (by positivity : 0 < 4*N)).2
    linarith

theorem one_orbit_dynamic_certificate :
    (10 : ℚ)/2*(1/1^3+3/(1+1)^3) = 55/8 := by norm_num
theorem six_orbit_dynamic_certificate :
    (60 : ℚ)/2*(1/1^3+3/(1+1)^3) = 165/4 := by norm_num
theorem one_orbit_static_certificate :
    (10 : ℚ)/2*(1/1+3/(1+1)) = 25/2 := by norm_num
theorem large_normalized_lower_certificate :
    (24 : ℚ)*(1+3/2^3) = 33 := by norm_num
theorem large_normalized_upper_certificate :
    (51 : ℚ)/2*(1+3/2^3) = 561/16 := by norm_num

#print axioms gradient_cancellation
#print axioms odd_compression_zero
#print axioms phase_gram_invariant
#print axioms channel_static_cancellation
#print axioms spectral_subtraction
#print axioms positive_dynamic_weight
#print axioms large_mean_enclosure
#print axioms one_orbit_dynamic_certificate
#print axioms six_orbit_dynamic_certificate
#print axioms one_orbit_static_certificate
#print axioms large_normalized_lower_certificate
#print axioms large_normalized_upper_certificate
end TFT.Bridge003
