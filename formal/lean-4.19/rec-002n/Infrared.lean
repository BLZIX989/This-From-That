import Mathlib
namespace TFT.REC.Infrared

theorem block_polynomial (z l : ℝ) :
    (1/18-z)*(3/2-z)-(12-l)/144 = z^2-(14/9)*z+l/144 := by ring

theorem schur_complement (l : ℝ) :
    3/2-(12-l)/8=l/8 := by ring

theorem lower_root_bound (g p l : ℝ)
    (hg : 0 ≤ g) (hp : p ≤ 14/9) (h : g*p=l/144) :
    l/224 ≤ g := by
  nlinarith [mul_le_mul_of_nonneg_left hp hg]

theorem upper_root_bound (g p l : ℝ)
    (hg : 0 ≤ g) (hp : 3/2 ≤ p) (h : g*p=l/144) :
    g ≤ l/216 := by
  nlinarith [mul_le_mul_of_nonneg_left hp hg]

theorem active_upper (s low D gam mass : ℝ)
    (hg : 0 ≤ gam) (hD : low ≤ D)
    (h : mass ≤ gam*low+(14/9)*s) :
    mass ≤ gam*D+(14/9)*s := by
  linarith [mul_le_mul_of_nonneg_left hD hg]

theorem active_lower (s mass F U gam D : ℝ)
    (hU : 0 < U)
    (h : F^2/(4*U) ≤ mass)
    (h' : mass ≤ gam*D+(14/9)*s)
    (hg : gam*D=F^2/(8*U)) :
    (9/14)*(F^2/(8*U)) ≤ s := by
  have hu : U ≠ 0 := ne_of_gt hU
  have hh : F^2/(4*U)=2*(F^2/(8*U)) := by ring
  linarith

theorem cutoff_margin (s F U gam D : ℝ)
    (h : s < (9/14)*(F^2/U-gam*D)) :
    gam*D+(14/9)*s < F^2/U := by linarith

#print axioms block_polynomial
#print axioms schur_complement
#print axioms lower_root_bound
#print axioms upper_root_bound
#print axioms active_upper
#print axioms active_lower
#print axioms cutoff_margin
end TFT.REC.Infrared
