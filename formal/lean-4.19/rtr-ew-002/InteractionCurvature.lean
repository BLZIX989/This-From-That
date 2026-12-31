import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Tactic

namespace TFT.InteractionCurvature

theorem inverse_response_derivative (f : ℝ → ℝ) (x d : ℝ)
    (h : HasDerivAt f d x) (hn : f x ≠ 0) :
    HasDerivAt (fun t => (f t)⁻¹) (-d / (f x)^2) x := by
  simpa [one_div, div_eq_mul_inv] using h.inv hn

theorem hopping_sign (a chi d : ℝ) (ha : 0 < a) (hc : 0 < chi) (hd : 0 < d) :
    0 < a * d / chi^2 := by positivity

theorem electric_weight_split : (1 : ℚ) + 3 = 4 := by norm_num

theorem source_coefficient_positive (a U k : ℝ) (ha : a ≠ 0)
    (hU : 0 < U) (hk : 0 < k) :
    0 < 4 * a^2 * (1/U^3 + 3/(U+k)^3) := by positivity

theorem laplacian_form (C x y : ℝ) :
    C*x*x - C*x*y - C*y*x + C*y*y = C*(x-y)^2 := by ring

theorem laplacian_nonnegative (C x y : ℝ) (hC : 0 ≤ C) :
    0 ≤ C*x*x - C*x*y - C*y*x + C*y*y := by
  rw [laplacian_form]
  positivity

theorem uniform_source_null (C x : ℝ) :
    C*x - C*x = 0 := by ring

theorem curvature_sum (chi du de dt : ℝ) (hc : chi ≠ 0)
    (h : du + de + dt = -chi) :
    du/chi^2 + de/chi^2 + dt/chi^2 = -(chi⁻¹) := by
  rw [← add_div, ← add_div, h]
  field_simp <;> ring

theorem atomic_frozen_no_inverse (chi : ℝ) (h : chi = 0) :
    ¬ ∃ k : ℝ, chi*k = 1 := by simp [h]

#print axioms inverse_response_derivative
#print axioms hopping_sign
#print axioms electric_weight_split
#print axioms source_coefficient_positive
#print axioms laplacian_form
#print axioms laplacian_nonnegative
#print axioms uniform_source_null
#print axioms curvature_sum
#print axioms atomic_frozen_no_inverse
end TFT.InteractionCurvature
