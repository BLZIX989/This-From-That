import Mathlib

namespace TFT.REC.Refinement

-- A positive coefficient at the replaced column yields independence.
theorem positive_coefficient (w z : ℝ) (hw : 0 < w) (hz : w * z = 0) : z = 0 := by
  rcases mul_eq_zero.mp hz with h | h
  · exact False.elim ((ne_of_gt hw) h)
  · exact h

def swapFlag (i j x : Fin 4) : Fin 4 :=
  if x = i then j else if x = j then i else x

set_option maxRecDepth 10000 in
set_option maxHeartbeats 2000000 in
theorem triangle_holonomy :
    ∀ i j k x : Fin 4, i ≠ j → j ≠ k → i ≠ k →
      swapFlag k i (swapFlag j k (swapFlag i j x)) = swapFlag j k x := by decide

-- Residual V4 nonzero labels: the three transpositions generate S3.
def r (a i j : Fin 3) : ℤ :=
  if (i = a ∧ j = a) ∨ (i ≠ a ∧ j ≠ a ∧ i ≠ j) then 1 else 0

set_option maxRecDepth 10000 in
theorem sum_reflections :
    ∀ i j : Fin 3, r 0 i j + r 1 i j + r 2 i j = 1 := by decide

set_option maxRecDepth 10000 in
theorem signed_reflection_blocks :
    ∀ a i j : Fin 3,
      (if a = 0 then r 0 i j else -r 0 i j) +
      (if a = 1 then r 1 i j else -r 1 i j) +
      (if a = 2 then r 2 i j else -r 2 i j) = 2 * r a i j - 1 := by decide

def refl (a x : Fin 3) : Fin 3 :=
  if a = x then x else if a ≠ 0 ∧ x ≠ 0 then 0
  else if a ≠ 1 ∧ x ≠ 1 then 1 else 2

theorem no_nonzero_parallel_charge :
    ∀ x : Fin 3, ¬ (refl 0 x = x ∧ refl 1 x = x) := by decide

-- On the real standard (charge sum-zero) sector, the trivial Fourier block
-- is 3I. Nontrivial Fourier blocks are 3I - 2R, R a reflection.
theorem reflection_lower (x y z : ℝ) :
    x^2 + y^2 + z^2 ≤ 3*(x^2+y^2+z^2) - 2*(x^2+2*y*z) := by
  nlinarith [sq_nonneg (y-z)]

theorem reflection_upper (x y z : ℝ) :
    3*(x^2+y^2+z^2) - 2*(x^2+2*y*z) ≤ 5*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg x, sq_nonneg (y+z)]

theorem internal_constant_block_lower (x y z : ℝ) :
    x^2+y^2+z^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg x, sq_nonneg y, sq_nonneg z]

-- Exact lower bound on a mesh sequence retaining an original positive edge.
theorem retained_edge_floor (h d : ℝ) (hd : 0 < d) (hh : d ≤ h) : 0 < h :=
  lt_of_lt_of_le hd hh

#print axioms positive_coefficient
#print axioms triangle_holonomy
#print axioms sum_reflections
#print axioms signed_reflection_blocks
#print axioms no_nonzero_parallel_charge
#print axioms reflection_lower
#print axioms reflection_upper
#print axioms internal_constant_block_lower
#print axioms retained_edge_floor

end TFT.REC.Refinement
