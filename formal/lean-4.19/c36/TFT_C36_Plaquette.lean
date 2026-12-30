import Mathlib
open scoped Matrix BigOperators
namespace TFT.C36

noncomputable def plaquetteH (a b : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![b, -b/2, 0, -b/2;
     -b/2, 4*a+b, -b/2, 0;
     0, -b/2, 8*a+b, -b/2;
     -b/2, 0, -b/2, 4*a+b]

noncomputable def shifted (a b x : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![b-x, -b/2, 0, -b/2;
     -b/2, 4*a+b-x, -b/2, 0;
     0, -b/2, 8*a+b-x, -b/2;
     -b/2, 0, -b/2, 4*a+b-x]

theorem shifted_eq (a b x : ℝ) : shifted a b x = plaquetteH a b - x • 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;> norm_num [shifted, plaquetteH, Matrix.one_apply]

theorem plaquette_symmetric (a b : ℝ) : (plaquetteH a b)ᵀ = plaquetteH a b := by
  ext i j
  fin_cases i <;> fin_cases j <;> rfl

theorem plaquette_det (a b x : ℝ) :
    (shifted a b x).det =
      (4*a+b-x)^2*((4*a+b-x)^2-(16*a^2+b^2)) := by
  rw [Matrix.det_succ_row_zero]
  simp [Fin.sum_univ_four, Matrix.det_fin_three, Matrix.submatrix_apply, shifted,
    Fin.succAbove]
  have hsign : (-1 : ℝ) ^ ((3 : Fin 4) : ℕ) = -1 := by change (-1 : ℝ)^3 = -1; norm_num
  rw [hsign]
  ring

theorem plaquette_factor (a b x : ℝ) :
    (shifted a b x).det =
      (4*a+b-x)^2 *
        (4*a+b-x-Real.sqrt (16*a^2+b^2)) *
        (4*a+b-x+Real.sqrt (16*a^2+b^2)) := by
  rw [plaquette_det]
  have hs := Real.sq_sqrt (show 0 ≤ 16*a^2+b^2 by positivity)
  calc
    _ = (4*a+b-x)^2*((4*a+b-x)^2-(Real.sqrt (16*a^2+b^2))^2) := by rw [hs]
    _ = _ := by ring

theorem plaquette_roots (a b x : ℝ) :
    (shifted a b x).det = 0 ↔
      x = 4*a+b-Real.sqrt (16*a^2+b^2) ∨
      x = 4*a+b ∨
      x = 4*a+b+Real.sqrt (16*a^2+b^2) := by
  rw [plaquette_factor]
  simp only [mul_eq_zero, pow_eq_zero_iff (by norm_num : 2 ≠ 0)]
  constructor
  · rintro ((h | h) | h)
    · exact Or.inr (Or.inl (by linarith))
    · exact Or.inl (by linarith)
    · exact Or.inr (Or.inr (by linarith))
  · rintro (h | h | h)
    · exact Or.inl (Or.inr (by linarith))
    · exact Or.inl (Or.inl (by linarith))
    · exact Or.inr (by linarith)

theorem plaquette_energy_identity (a b x0 x1 x2 x3 : ℝ) :
    b*x0^2+(4*a+b)*x1^2+(8*a+b)*x2^2+(4*a+b)*x3^2
      -b*(x0*x1+x1*x2+x2*x3+x3*x0) =
      a*(4*x1^2+8*x2^2+4*x3^2)+
        b/2*((x0-x1)^2+(x1-x2)^2+(x2-x3)^2+(x3-x0)^2) := by ring

theorem plaquette_energy_positive (a b x0 x1 x2 x3 : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    0 ≤ b*x0^2+(4*a+b)*x1^2+(8*a+b)*x2^2+(4*a+b)*x3^2
      -b*(x0*x1+x1*x2+x2*x3+x3*x0) := by
  rw [plaquette_energy_identity]
  positivity

theorem plaquette_gap_positive (a b : ℝ) (ha : 0 < a) :
    0 < Real.sqrt (16*a^2+b^2) := by positivity

theorem plaquette_ground_nonnegative (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    0 ≤ 4*a+b-Real.sqrt (16*a^2+b^2) := by
  have hd : 0 ≤ 4*a+b := by positivity
  have hs := Real.sq_sqrt (show 0 ≤ 16*a^2+b^2 by positivity)
  have hp := Real.sqrt_nonneg (16*a^2+b^2)
  have hm : 0 ≤ a*b := mul_nonneg ha hb
  by_contra! h
  nlinarith [mul_pos (sub_pos.mpr (show 4*a+b < Real.sqrt (16*a^2+b^2) by linarith))
    (show 0 < Real.sqrt (16*a^2+b^2)+(4*a+b) by linarith)]

theorem rational_benchmark (x : ℝ) :
    (shifted 1 3 x).det = (7-x)^2*(2-x)*(12-x) := by
  rw [plaquette_det]
  ring

theorem rational_benchmark_gap :
    (2 : ℝ) < 7 ∧ (7 : ℝ) < 12 ∧ (7 : ℝ)-2=5 := by norm_num

end TFT.C36
#print axioms TFT.C36.shifted_eq
#print axioms TFT.C36.plaquette_symmetric
#print axioms TFT.C36.plaquette_det
#print axioms TFT.C36.plaquette_factor
#print axioms TFT.C36.plaquette_roots
#print axioms TFT.C36.plaquette_energy_identity
#print axioms TFT.C36.plaquette_energy_positive
#print axioms TFT.C36.plaquette_gap_positive
#print axioms TFT.C36.plaquette_ground_nonnegative
#print axioms TFT.C36.rational_benchmark
#print axioms TFT.C36.rational_benchmark_gap
