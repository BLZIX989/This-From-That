import Mathlib

namespace TFT.Millennium.LSR

-- Scalar Cauchy-Schwarz kernels of the tree and holonomy estimate.
theorem two_term_bound (a b : ℝ) : (a+b)^2 ≤ 2*(a^2+b^2) := by
  nlinarith [sq_nonneg (a-b)]
theorem three_term_bound (a b c : ℝ) :
    (a+b+c)^2 ≤ 3*(a^2+b^2+c^2) := by
  nlinarith [sq_nonneg (a-b), sq_nonneg (b-c), sq_nonneg (c-a)]
-- Quantitative constant transfer, with hypotheses explicitly supplied.
theorem uniform_transfer (gap h C : ℝ) (hh : 0 < h) (hC : 0 < C)
    (hbound : C*h^2 ≤ gap) : C ≤ gap/h^2 := by
  have hp : 0 < h^2 := by positivity
  exact (le_div_iff₀ hp).2 hbound
theorem sector_scalar_counterexample : (1 : ℝ) ≠ 4 := by norm_num
#print axioms two_term_bound
#print axioms three_term_bound
#print axioms uniform_transfer
#print axioms sector_scalar_counterexample

end TFT.Millennium.LSR
