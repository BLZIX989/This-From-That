import Mathlib.Analysis.SpecialFunctions.Gaussian.FourierTransform
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Data.Matrix.Notation
import Mathlib.Tactic
open Finset
open scoped BigOperators Matrix
namespace TFT.Bridge002

noncomputable section
def moment {ι : Type*} (F : Finset ι) (w d : ι → ℝ) (p : ℤ) :=
  ∑ i ∈ F, w i * d i ^ p

theorem inverse_moment_bound {ι : Type*} (F : Finset ι)
    (w d : ι → ℝ) (hw : ∀ i ∈ F, 0 ≤ w i) (hd : ∀ i ∈ F, 0 < d i) :
    (∑ i ∈ F, w i)^2 ≤
      (∑ i ∈ F, w i * d i) * (∑ i ∈ F, w i / d i) := by
  apply Finset.sum_sq_le_sum_mul_sum_of_sq_eq_mul F
  · exact fun i hi => mul_nonneg (hw i hi) (hd i hi).le
  · exact fun i hi => div_nonneg (hw i hi) (hd i hi).le
  · intro i hi
    field_simp [(hd i hi).ne']
    ring

theorem static_lower_from_moments (m0 m1 mNeg J : ℝ)
    (hj : 0 < J) (hm0 : 2 ≤ m0) (hm1 : m1 ≤ 6*J)
    (hn : 0 ≤ mNeg) (hc : m0^2 ≤ m1*mNeg) :
    4/(3*J) ≤ 2*mNeg := by
  apply (div_le_iff₀ (by positivity : 0 < 3*J)).2
  nlinarith [mul_le_mul_of_nonneg_right hm1 hn, sq_nonneg (m0-2)]

theorem local_first_moment_enclosure (N J E : ℝ) (hn : 0 < N) (_hj : 0 < J)
    (hlo : -102*N*J ≤ E) (hhi : E ≤ -96*N*J) :
    (16/3)*J ≤ -(E+48*N*J)/(9*N) ∧ -(E+48*N*J)/(9*N) ≤ 6*J := by
  constructor
  · apply (le_div_iff₀ (by positivity : 0 < 9*N)).2
    nlinarith
  · apply (div_le_iff₀ (by positivity : 0 < 9*N)).2
    nlinarith

theorem exchange_positive (U k a : ℝ) (hu : 0 < U) (hk : 0 < k)
    (ha : a ≠ 0) : 0 < a^2/4*(1/U+3/(U+k)) := by positivity

theorem spectral_term_remainder (w D x : ℝ)
    (_hw : 0 ≤ w) (hD : 0 < D) (hx : x^2 < D^2) :
    2*w*D/(D^2-x^2) - (2*w/D + 2*w*x^2/D^3) =
      (2*w/D)*(x^2/D^2)^2/(1-x^2/D^2) := by
  have hne : D^2-x^2 ≠ 0 := sub_ne_zero.mpr (ne_of_gt hx)
  have hne' : 1-x^2/D^2 ≠ 0 := by
    apply sub_ne_zero.mpr
    exact ne_of_gt ((div_lt_iff₀ (by positivity : 0 < D^2)).2 (by simpa using hx))
  field_simp [hD.ne', hne, hne']
  ring

end

-- Exact rational matrix on the physical spin-2 pair, in M=0.
def hPair : Matrix (Fin 5) (Fin 5) ℚ :=
  !![-8, 2, 0, 0, 0;
      2, -5, 3, 0, 0;
      0, 3, -4, 3, 0;
      0, 0, 3, -5, 2;
      0, 0, 0, 2, -8]
def singlet : Fin 5 → ℚ := ![1,-1,1,-1,1]
def probe : Fin 5 → ℚ := ![-4,-2,0,2,4]
def excited : Fin 5 → ℚ := fun i => probe i * singlet i

theorem pair_ground : ∀ i : Fin 5, (hPair *ᵥ singlet) i = -10 * singlet i := by
  intro i; fin_cases i <;> norm_num [hPair, singlet, Matrix.mulVec, dotProduct, Fin.sum_univ_succ]
theorem pair_transition : ∀ i : Fin 5, (hPair *ᵥ excited) i = -9 * excited i := by
  intro i; fin_cases i <;> norm_num [hPair, excited, probe, singlet, Matrix.mulVec, dotProduct, Fin.sum_univ_succ]
theorem pair_orthogonal : dotProduct singlet excited = 0 := by norm_num [excited, probe, singlet, dotProduct, Fin.sum_univ_succ]
theorem pair_norm : dotProduct singlet singlet = 5 := by norm_num [excited, probe, singlet, dotProduct, Fin.sum_univ_succ]
theorem pair_spectral_weight : dotProduct excited excited / dotProduct singlet singlet = 8 := by norm_num [excited, probe, singlet, dotProduct, Fin.sum_univ_succ]
theorem pair_static_response : 2 * (dotProduct excited excited / dotProduct singlet singlet) = 16 := by norm_num [excited, probe, singlet, dotProduct, Fin.sum_univ_succ]

#print axioms inverse_moment_bound
#print axioms static_lower_from_moments
#print axioms local_first_moment_enclosure
#print axioms exchange_positive
#print axioms spectral_term_remainder
#print axioms pair_ground
#print axioms pair_transition
#print axioms pair_orthogonal
#print axioms pair_norm
#print axioms pair_spectral_weight
#print axioms pair_static_response

end TFT.Bridge002
