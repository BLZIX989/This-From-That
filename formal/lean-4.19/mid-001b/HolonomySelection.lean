import Mathlib

namespace TFT.MID.HolonomySelection

theorem triangle_scalar_cancellation (a b ab : ℝ) :
    a-a+b-b+ab-ab=0 := by ring

theorem triangle_axis_factor (a b u v : ℝ) :
    2*((b-1)*((1-a)*u)+(1-a)*((1-b)*v)) =
    2*(1-a)*(1-b)*(v-u) := by ring

theorem central_square (f s : ℝ) (hf : f*f=1) (hs : s*s = -1) :
    (f*s)*(f*s) = -1 := by
  calc
    (f*s)*(f*s) = (f*f)*(s*s) := by ring
    _ = -1 := by rw [hf,hs]; norm_num

theorem defect_norm (n x : ℝ) (h : x=0) :
    n+n-2*x=2*n := by rw [h]; ring

theorem face_count (x e : ℝ) (h : 6*x ≤ 18*e) :
    x/3 ≤ e := by linarith

theorem face_floor (x e l : ℝ) (h : 3*l*x ≤ 2*e) :
    (3/2)*l*x ≤ e := by linarith

theorem floor_strict (s : ℝ) (hs : 0 ≤ s) (hsq : s*s=3) :
    (1:ℝ)/3 < (3/2)*(2-s) := by
  by_contra hn
  have hh : 16/9 ≤ s := by linarith
  have hp : 0 ≤ (s-16/9)*(s+16/9) :=
    mul_nonneg (sub_nonneg.mpr hh) (by linarith)
  nlinarith only [hsq,hp]

theorem side_criterion (d x y z : ℝ) (h : x=d) (h' : y=d)
    (h'' : z=d) : x=y ∧ y=z := by constructor <;> linarith

theorem center_scale (c v w : ℝ) :
    (5*c-v)/4-(5*c-w)/4=(w-v)/4 := by ring

theorem shifted_reference (A l x : ℝ) :
    A*x-A*l=A*(x-l) := by ring

#print axioms triangle_scalar_cancellation
#print axioms triangle_axis_factor
#print axioms central_square
#print axioms defect_norm
#print axioms face_count
#print axioms face_floor
#print axioms floor_strict
#print axioms side_criterion
#print axioms center_scale
#print axioms shifted_reference

end TFT.MID.HolonomySelection
