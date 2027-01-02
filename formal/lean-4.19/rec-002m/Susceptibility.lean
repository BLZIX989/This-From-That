import Mathlib
namespace TFT.REC.Susceptibility

theorem cutoff_coercivity (F lo high Q eta B : ℝ)
    (he : 0 < eta) (hB : 0 < B) (hF : lo ≤ F)
    (hhigh : F ≤ lo+high) (_hh : 0 ≤ high)
    (hQ : high^2 ≤ B*Q/eta) :
    eta*(F-lo)^2/B ≤ Q := by
  have hsq : (F-lo)^2 ≤ high^2 := by
    nlinarith [mul_nonneg (show 0 ≤ high-(F-lo) by linarith)
      (show 0 ≤ high+(F-lo) by linarith)]
  have h := le_trans hsq hQ
  apply (div_le_iff₀ hB).2
  have h' := (le_div_iff₀ he).1 h
  nlinarith only [h']

theorem joint_soft_half (F lo high : ℝ) (hh : high ≤ F/2)
    (h : F ≤ lo+high) : F/2 ≤ lo := by linarith

theorem mass_from_overlap (F x U W : ℝ) (hF : 0 ≤ F)
    (hU : 0 < U) (hx : F/2 ≤ x) (h : x^2 ≤ U*W) :
    F^2/(4*U) ≤ W := by
  have hs : (F/2)^2 ≤ x^2 := by
    nlinarith [mul_nonneg (show 0 ≤ x-F/2 by linarith)
      (show 0 ≤ x+F/2 by linarith)]
  apply (div_le_iff₀ (show 0 < 4*U by positivity)).2
  nlinarith only [hs,h]

theorem regulator_coercivity (Q eta W U X F : ℝ)
    (he : 0 ≤ eta) (hW : W ≤ U) (hX : 0 < X)
    (h : F^2 ≤ (Q+eta*W)*X) :
    F^2/X-eta*U ≤ Q := by
  have h1 := (div_le_iff₀ hX).2 h
  linarith [mul_le_mul_of_nonneg_left hW he]

theorem regulator_upper (lo eta r : ℝ) (he : 0 < eta)
    (hr : 0 < r) (hl : 0 ≤ lo) :
    eta*lo/(eta+r) ≤ lo := by
  apply (div_le_iff₀ (show 0 < eta+r by positivity)).2
  nlinarith [mul_nonneg hl hr.le]

theorem source_decomposition (u v z : ℝ) :
    (v/2-u/6)^2+(z/2-u/6)^2 =
    (u-3*(v+z)/2)^2/18+(v-z)^2/8 := by ring

theorem frame_upper (x y : ℝ) :
    (x+y)^2 ≤ (14/9:ℝ)*(18*x^2+2*y^2/3) := by
  nlinarith [sq_nonneg (9*x-y/3)]

theorem frame_sharp (x : ℝ) :
    6*(x/2+x/54)^2 = (14/9:ℝ)*(x^2+3*(x/9)^2) := by ring

theorem mild_divergence_example (e : ℝ) (he : e ≠ 0) :
    1+e/e^2=1+1/e := by field_simp <;> ring

#print axioms cutoff_coercivity
#print axioms joint_soft_half
#print axioms mass_from_overlap
#print axioms regulator_coercivity
#print axioms regulator_upper
#print axioms source_decomposition
#print axioms frame_upper
#print axioms frame_sharp
#print axioms mild_divergence_example
end TFT.REC.Susceptibility
