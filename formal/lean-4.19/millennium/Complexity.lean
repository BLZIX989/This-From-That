import Mathlib

namespace TFT.Millennium.Complexity

-- Objective encoding, not a polynomial time search algorithm.
theorem violation_zero (a b : ℕ) : a+b=0 ↔ a=0 ∧ b=0 := by omega
theorem distinct_partition_weights (x y : ℝ) (hx : 0 < x) (hy : 0 ≤ y) :
    y < x+y := by linarith
#print axioms violation_zero
#print axioms distinct_partition_weights

end TFT.Millennium.Complexity
