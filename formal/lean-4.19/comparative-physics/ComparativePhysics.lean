import Mathlib

namespace TFT.ComparativePhysics

/-- One minimal left-handed family, in rational hypercharge units. -/
theorem cubic_hypercharge_cancellation :
    (6 : ℚ)*(1/6)^3 + 3*(-2/3)^3 + 3*(1/3)^3 + 2*(-1/2)^3 + 1 = 0 := by
  norm_num

theorem mixed_gravitational_cancellation :
    (6 : ℚ)*(1/6) + 3*(-2/3) + 3*(1/3) + 2*(-1/2) + 1 = 0 := by
  norm_num

theorem hypercharge_factorization (q u : ℚ) :
    6*q^3 + 3*u^3 + 3*(-2*q-u)^3 + 2*(-3*q)^3 + (6*q)^3 =
      -18*q*(u-2*q)*(u+4*q) := by
  ring

theorem generation_anomaly_nonselection (n : ℕ) : (4*n) % 2 = 0 := by
  omega

/-- The unreduced ADM trace direction, in an orthonormal frame. -/
theorem adm_pure_trace_negative :
    (3 : ℚ) - (3:ℚ)^2/2 < 0 := by
  norm_num

/-- Real two-coordinate electroweak Gram form: zero is equivalent to
    the tangent equation when the coefficient is positive. -/
theorem neutral_gram_kernel (g gp x y : ℝ) :
    (g*x-gp*y)^2 = 0 ↔ g*x = gp*y := by
  constructor
  · intro h
    have hz : g*x-gp*y = 0 := by
      by_contra hn
      exact (pow_ne_zero 2 hn) h
    linarith
  · intro h
    rw [h]
    ring

/-- Exact historical decimal-input residual, not a physical prediction. -/
theorem rg_rational_residual_positive :
    (0 : ℚ) < 3222427286232997486494601 / 1120259771250000000000000 := by
  norm_num

#print axioms cubic_hypercharge_cancellation
#print axioms mixed_gravitational_cancellation
#print axioms hypercharge_factorization
#print axioms generation_anomaly_nonselection
#print axioms adm_pure_trace_negative
#print axioms neutral_gram_kernel
#print axioms rg_rational_residual_positive
end TFT.ComparativePhysics
