import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp

namespace TFT.SLRDIM001
noncomputable section

theorem product_heat_log_derivative (p dp : ℝ) (hp : p ≠ 0) :
    (3*p^2*dp)/(p^3) = 3*(dp/p) := by
  field_simp [hp]
  ring

theorem dimer_floor_three :
    (4:ℝ)/3*((4+4*(1/10)+(1/10)^2)/(1+(1/10)^2)/2+
      (3-1/2)*((2+(1/10)^2)/(1+(1/10)^2))^2) = 164364/10201 := by norm_num

theorem vector_floor_from_energy (x : ℝ) (hx : x ≤ -12-123273/10201) :
    -(4/3)*(x+12) ≥ (164364:ℝ)/10201 := by linarith

theorem vector_ceiling_from_energy (x : ℝ) (hx : -28 ≤ x) :
    -(4/3)*(x+12) ≤ (64:ℝ)/3 := by linarith

theorem three_dimensional_counts :
    (16*2^2*1*(1+3)*6*11*16 : ℝ)=270336 ∧
    (16*6^2*2*(2+1)*11 : ℝ)=38016 := by norm_num

theorem radius_nine : 2*(168960000:ℝ) ≤ (164364/10201)*4580^2 := by norm_num
theorem radius_sixty_four : 2*(1730150400:ℝ) ≤ (164364/10201)*14655^2 := by norm_num

#print axioms product_heat_log_derivative
#print axioms dimer_floor_three
#print axioms vector_floor_from_energy
#print axioms vector_ceiling_from_energy
#print axioms three_dimensional_counts
#print axioms radius_nine
#print axioms radius_sixty_four
end
end TFT.SLRDIM001
