import Mathlib

namespace TFT.CONT.SlabKernels

theorem fixed_count (m L : ℕ) :
    4 * L * (64 * m^3) = 256 * L * m^3 := by ring

theorem transition_count (m : ℕ) :
    (4 + 32 + 4 * (1 + 4 + 3 * 5)) * (16 * m^3) = 1856 * m^3 := by ring

theorem glued_count (m : ℕ) :
    256 * m^3 + 1856 * m^3 + 256 * (2*m)^3 = 4160 * m^3 := by ring

theorem chain_glue (a b c : ℤ) : (b-a)+(c-b)=c-a := by ring

theorem gram_row_sum :
    (43:ℚ)/60 + 2*(107/900) + 41/900 = 1 := by norm_num

theorem gram_gershgorin :
    (2:ℚ)*(43/60)-1=13/30 := by norm_num

theorem gram_cycle_eigenvalue :
    (43:ℚ)/60 - 41/900 = 151/225 := by norm_num

theorem gram_alternating_eigenvalue :
    (43:ℚ)/60 - 2*(107/900) + 41/900 = 118/225 := by norm_num

theorem gram_minimum : (0:ℚ) < 118/225 ∧ (118:ℚ)/225 ≤ 151/225 ∧ (151:ℚ)/225 ≤ 1 := by norm_num

theorem defect_sum (x y a b : ℝ) (hx : x ≤ a) (hy : y ≤ b) :
    x+y ≤ a+b := add_le_add hx hy

#print axioms fixed_count
#print axioms transition_count
#print axioms glued_count
#print axioms chain_glue
#print axioms gram_row_sum
#print axioms gram_gershgorin
#print axioms gram_cycle_eigenvalue
#print axioms gram_alternating_eigenvalue
#print axioms gram_minimum
#print axioms defect_sum

end TFT.CONT.SlabKernels
