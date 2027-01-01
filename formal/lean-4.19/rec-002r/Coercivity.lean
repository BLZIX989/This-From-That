import Mathlib
namespace TFT.REC.LocalCoercivity

def comm {R : Type*} [Ring R] (x y : R) : R := x*y-y*x

theorem double_comm {R : Type*} [Ring R] (j t : R) :
    comm j (comm j t) = j*j*t+t*(j*j)-2*(j*t*j) := by
  unfold comm
  noncomm_ring

theorem incident_edge {R : Type*} [Ring R] (j p t : R)
    (hs : j*j=p) (hp : p*t+t*p=t) (hz : j*t*j=0) :
    comm j (comm j t)=t := by
  rw [double_comm,hs,hz,hp]
  simp

theorem energy_curvature {R : Type*} [Ring R] (j h : R) :
    comm j (comm h j)=2*(j*h*j)-(j*j*h+h*(j*j)) := by
  unfold comm
  noncomm_ring

theorem centered_constant {R : Type*} [Ring R] (j h : R) :
    comm j (comm (h+1) j)=comm j (comm h j) := by
  unfold comm
  noncomm_ring

theorem hubbard_active_form (a b c d : ℝ) :
    -2*a^2+4*a*b-2*b^2+2*c^2-4*c*d+2*d^2 =
    2*(c-d)^2-2*(a-b)^2 := by ring

theorem hubbard_lower (a b c d : ℝ) :
    -4*(a^2+b^2+c^2+d^2) ≤
    2*(c-d)^2-2*(a-b)^2 := by
  nlinarith [sq_nonneg (a+b),sq_nonneg (c-d),sq_nonneg c,sq_nonneg d]

theorem hubbard_defect_lower (a b c d : ℝ) :
    -4*(a^2+b^2) ≤ 2*(c-d)^2-2*(a-b)^2 := by
  nlinarith [sq_nonneg (a+b),sq_nonneg (c-d)]

theorem assembled_bound (q kin u e alpha : ℝ)
    (h : q ≥ 6*alpha^2*kin-288*alpha^2*u-13824*alpha^2*e) :
    q ≥ 6*alpha^2*(kin-48*u-2304*e) := by
  convert h using 1 <;> ring

theorem kinetic_floor (A D c : ℝ) (hA : 0 < A) (hD : 0 ≤ D)
    (hDA : D ≤ A) (hc : 0 ≤ c) (he : c^2+D*c/2=12*A^2) :
    3*A ≤ c := by
  by_contra! h
  have hh : 0 ≤ (3*A-c)*(3*A+c) := mul_nonneg (by linarith) (by linarith)
  have hd := mul_le_mul_of_nonneg_right hDA hc
  have ha := mul_le_mul_of_nonneg_left (le_of_lt h) hA.le
  nlinarith [sq_pos_of_pos hA]

theorem weak_wedge (A u e c alpha q : ℝ)
    (hA : 0 < A) (hc : 3*A ≤ c)
    (hw : 48*u+2304*e ≤ A)
    (hq : 6*alpha^2*(c-48*u-2304*e) ≤ q) :
    12*alpha^2*A ≤ q := by
  have h : 2*A ≤ c-48*u-2304*e := by linarith
  have hh := mul_le_mul_of_nonneg_left h (show 0 ≤ 6*alpha^2 by positivity)
  nlinarith only [hh,hq]

theorem window_mass (q lo mid hi R mass : ℝ)
    (h : q ≤ lo+mid+hi) (hl : lo ≤ q/4) (hh : hi ≤ q/4)
    (hm : mid ≤ R*mass) (hR : 0 < R) :
    q/(2*R) ≤ mass := by
  apply (div_le_iff₀ (show 0 < 2*R by positivity)).2
  nlinarith only [h,hl,hh,hm]

theorem clock_power (A h : ℝ) (hh : h ≠ 0) :
    12*(A^2/(4*h))^2*A=3*A^5/(4*h^2) := by
  field_simp
  <;> ring

-- The active two-particle four-mode block in decimal Fock order (3,12,6,9).
def skewBlock : Matrix (Fin 4) (Fin 4) ℤ :=
  !![0,0,-1,1;0,0,1,-1;1,-1,0,0;-1,1,0,0]

def hubbardBlock : Matrix (Fin 4) (Fin 4) ℤ :=
  !![1,0,0,0;0,1,0,0;0,0,0,0;0,0,0,0]

def curvatureBlock : Matrix (Fin 4) (Fin 4) ℤ :=
  !![-2,2,0,0;2,-2,0,0;0,0,2,-2;0,0,-2,2]

theorem exact_active_block :
    -comm skewBlock (comm hubbardBlock skewBlock) = curvatureBlock + curvatureBlock := by
  ext i j
  fin_cases i <;> fin_cases j <;> decide

#print axioms double_comm
#print axioms incident_edge
#print axioms energy_curvature
#print axioms centered_constant
#print axioms hubbard_active_form
#print axioms hubbard_lower
#print axioms hubbard_defect_lower
#print axioms assembled_bound
#print axioms kinetic_floor
#print axioms weak_wedge
#print axioms window_mass
#print axioms clock_power
#print axioms exact_active_block
end TFT.REC.LocalCoercivity
