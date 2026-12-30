import Std

/-! COSMO-027 algebraic certificates. Analytic spectral differentiation,
numerical eigensolvers, physical symplectic reduction and continuum estimates
are not formalized by these statements. -/
namespace TFT.COSMO.PhaseSpace

/-- In a fixed chart, an edge residual vanishes for data from a
symmetric metric. Products denote cleared complex/rational coefficients. -/
theorem axial_residual (A x y z u v w : Int) :
    A*(x+y+z+2*u+2*v+2*w) - A*(x+z+2*v) -
    A*(y+z+2*w) - A*(x+y+2*u) + A*x+A*y+A*z = 0 := by
  simp only [Int.mul_add]
  omega

/-- The same scalar residual vanishes for a vertex displacement. -/
theorem axial_displacement_residual (d x y z : Int) :
    d*(x+y+z)-d*(x+z)-d*(y+z)+d*z=0 := by
  simp only [Int.mul_add]
  omega

theorem chart_det_nonzero (A : Int) (h : A ≠ 0) : 8*A*A*A ≠ 0 := by
  exact Int.mul_ne_zero (Int.mul_ne_zero (Int.mul_ne_zero (by decide) h) h) h

theorem axial_gauge_shear_nonzero (d x : Int) (hd : d ≠ 0) (hx : x ≠ 0) :
    d*x ≠ 0 := Int.mul_ne_zero hd hx

theorem body_residual_inverse (s r : Int) : (s+r)-s=r := by omega

theorem ward_static_coefficient : (4 : Nat)*4=16 := by decide

theorem ward_second_cleared : (4 : Nat)*3463*1248=3463*4992 := by decide

theorem ward_inertia_cleared : (4 : Nat)*97853*22778496=97853*91113984 := by decide

/-- Exact static contact cancellation in one spectral channel for
unitarily equivalent Hamiltonians. w=|G_n0|^2, d=gap. -/
theorem pure_frame_contact (d w : Int) :
    (2*d*w)*d-2*(d*d*w)=0 := by
  have h : (2*d*w)*d = 2*(d*d*w) := by ac_rfl
  rw [h, Int.sub_self]

/-- Two-dimensional commutator trace cancellation; arbitrary finite
matrices follow by swapping summed indices, outside this formal scope. -/
theorem trace_commutator_two (a b c d e f g h : Int) :
    (a*e+b*g-e*a-f*c)+(c*f+d*h-g*b-h*d)=0 := by
  rw [Int.mul_comm e a,Int.mul_comm f c,Int.mul_comm g b,Int.mul_comm h d]
  omega

theorem trace_obstruction_two (x y : Int) (hc : x+y=0) (h1 : x=1) : y ≠ 1 := by omega

/-- Dirichlet path action scaling after clearing positive denominators:
cell mass times spring strength is independent of interval length. -/
theorem string_cell_product (m t a : Int) :
    (m*a)*t = (m*t)*a := by
  rw [Int.mul_assoc, Int.mul_comm a t, ← Int.mul_assoc]

theorem second_order_refinement (n : Nat) : (2*n)*(2*n)=4*(n*n) := by
  calc
    (2*n)*(2*n) = (2*2)*(n*n) := by ac_rfl
    _ = 4*(n*n) := by rfl

/-- Closed finite enumeration of the N=4 spin-2 spectrum. Doubled energy. -/
def e2 (a b j : Nat) : Int :=
  (j*(j+1) : Nat) - (a*(a+1) : Nat) - (b*(b+1) : Nat)
def coupled (a b j : Nat) : Bool := decide (a≤b+j ∧ b≤a+j ∧ j≤a+b)
def levels : List Int :=
  (List.range 5).flatMap fun a =>
    (List.range 5).flatMap fun b =>
      ((List.range 9).filter (coupled a b)).map fun j => e2 a b j
theorem four_site_floor : levels.all (fun e => decide (-40 ≤ e)) = true := by decide
theorem four_site_gap_no_intermediate : levels.all (fun e => decide (e = -40 ∨ -38 ≤ e)) = true := by decide
theorem four_site_ground : e2 4 4 0 = -40 := by decide
theorem four_site_triplet : e2 4 4 1 = -38 := by decide

#print axioms axial_residual
#print axioms axial_displacement_residual
#print axioms chart_det_nonzero
#print axioms axial_gauge_shear_nonzero
#print axioms body_residual_inverse
#print axioms ward_static_coefficient
#print axioms ward_second_cleared
#print axioms ward_inertia_cleared
#print axioms pure_frame_contact
#print axioms trace_commutator_two
#print axioms trace_obstruction_two
#print axioms string_cell_product
#print axioms second_order_refinement
#print axioms four_site_floor
#print axioms four_site_gap_no_intermediate
#print axioms four_site_ground
#print axioms four_site_triplet
end TFT.COSMO.PhaseSpace
