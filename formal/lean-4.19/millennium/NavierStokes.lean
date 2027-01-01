import Mathlib

namespace TFT.Millennium.NavierStokes

-- An antisymmetric two-mode transfer has zero total energy exchange.
theorem transfer_cancellation (a x y : ℝ) :
    x * (-a*y) + y * (a*x) = 0 := by ring
theorem dissipative_balance (ν x y : ℝ) (hν : 0 ≤ ν) :
    -ν * (x^2+y^2) ≤ 0 := by
  have h := mul_nonneg hν (add_nonneg (sq_nonneg x) (sq_nonneg y))
  nlinarith
#print axioms transfer_cancellation
#print axioms dissipative_balance

end TFT.Millennium.NavierStokes
