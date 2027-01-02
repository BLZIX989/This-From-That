import Mathlib

namespace TFT.CONT.CovariantGluing

theorem overlap_count (m : ℕ) :
    (16 + 2*8 + 3*8)*(16*m^3) = 896*m^3 := by ring

theorem mixed_loop_count (m : ℕ) :
    (8 + 3*8)*(16*m^3) = 512*m^3 := by ring

theorem pure_gram : (4:ℚ)/8 = 1/2 := by norm_num

theorem mixed_diagonal : (43:ℚ)/60 - 1/2 = 13/60 := by norm_num

theorem positive_mixed_floor : (0:ℚ) < 13/60 := by norm_num

theorem fan_floor_rational : (3:ℚ) < (7/4)^2 := by norm_num

theorem mixed_spectral (x : ℝ) (hl : 1/2 ≤ x) (hu : x ≤ 1) :
    x - 1/2 ≤ 1 - 1/(2*x) := by
  have hx : 0 < 2*x := by linarith
  have hp : 0 ≤ (x-1/2)*(1-x) :=
    mul_nonneg (sub_nonneg.mpr hl) (sub_nonneg.mpr hu)
  have h : 1/(2*x) ≤ 3/2-x := (div_le_iff₀ hx).2 (by nlinarith)
  linarith

theorem flat_fan {G : Type*} [Group G] (a b c u v w : G)
    (h1 : b*u=a) (h2 : c*v=b) (h3 : a*w=c) :
    w*v*u=1 := by
  have h : a*(w*v*u)=a*1 := by
    calc
      a*(w*v*u) = ((a*w)*v)*u := by simp only [mul_assoc]
      _ = (c*v)*u := by rw [h3]
      _ = b*u := by rw [h2]
      _ = a*1 := by rw [h1, mul_one]
  exact mul_left_cancel h

theorem nonflat_fan {G : Type*} [Group G] (a b c u v w : G)
    (h : w*v*u ≠ 1) : ¬ (b*u=a ∧ c*v=b ∧ a*w=c) := by
  rintro ⟨h1,h2,h3⟩
  exact h (flat_fan a b c u v w h1 h2 h3)

theorem fixed_temporal_glue {G : Type*} [Group G] (a b c : G) :
    (c*b⁻¹)*(b*a⁻¹) = c*a⁻¹ := by group

theorem curvature_identity {R : Type*} [Ring R] (u v w a b c : R) :
    (c-v*b)-(c-w*a)+v*(b-u*a) = (w-v*u)*a := by noncomm_ring

theorem defect_squared_floor (A x : ℝ) (h : 13/60 ≤ x) :
    A^2*(13/60) ≤ A^2*x := by
  exact mul_le_mul_of_nonneg_left h (sq_nonneg A)

#print axioms overlap_count
#print axioms mixed_loop_count
#print axioms pure_gram
#print axioms mixed_diagonal
#print axioms positive_mixed_floor
#print axioms fan_floor_rational
#print axioms mixed_spectral
#print axioms flat_fan
#print axioms nonflat_fan
#print axioms fixed_temporal_glue
#print axioms curvature_identity
#print axioms defect_squared_floor

end TFT.CONT.CovariantGluing
