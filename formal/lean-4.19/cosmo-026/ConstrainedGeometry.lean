import Std

/-! COSMO-026: discrete mode-count, compatibility and cleared-denominator
arithmetic certificates. This module uses Lean core/Std only. The physical
spectral theorem, linear algebra over complex Fourier spaces, Regge dihedral
derivative and ADM Poisson calculation are analytic/computational inputs. -/
namespace TFT.COSMO.Constrained

def bit (b : Bool) : Nat := if b then 1 else 0
def count (a b c : Bool) : Nat := bit a + bit b + bit c

/-- A diagonal constant-cell metric entry crosses only its transverse faces;
the off-diagonal entry crosses only the remaining face. -/
def faceDim (a b c : Bool) : Nat :=
  bit (!b && !c) + bit (!a && !c) + bit (!a && !b) +
  bit (!c) + bit (!b) + bit (!a)

def faceTable (n : Nat) : Nat :=
  if n = 0 then 6 else if n = 1 then 3 else if n = 2 then 1 else 0

theorem face_dimension_table (a b c : Bool) :
    faceDim a b c = faceTable (count a b c) := by
  cases a <;> cases b <;> cases c <;> decide

theorem face_generic_frozen : faceDim true true true = 0 := by decide
theorem face_axial_dimension : faceDim false false true = 3 := by decide
theorem face_planar_dimension : faceDim true true false = 1 := by decide

/-- The trace-free diagonal source rank is the minimum of two and the
number of nonzero transverse face averages. Shear pair floor has rank 3. -/
def diagCount (a b c : Bool) : Nat :=
  bit (!b && !c) + bit (!a && !c) + bit (!a && !b)
def inertiaRank (a b c : Bool) : Nat := 3 + min 2 (diagCount a b c)
def inertiaTable (n : Nat) : Nat :=
  if n = 0 then 5 else if n = 1 then 4 else 3
theorem inertia_rank_table (a b c : Bool) :
    inertiaRank a b c = inertiaTable (count a b c) := by
  cases a <;> cases b <;> cases c <;> decide

theorem generic_five : inertiaRank false false false = 5 := by decide
theorem nyquist_one_four : inertiaRank true false false = 4 := by decide
theorem nyquist_two_three : inertiaRank true true false = 3 := by decide
theorem nyquist_three_three : inertiaRank true true true = 3 := by decide

theorem phase_count_second_class (r : Nat) (hr : r ≤ 6) :
    12 - 2*(6-r) = 2*r := by omega

theorem low_momentum_phase_count : 12 - 2*(6-5) = 10 := by decide
theorem adm_phase_count : 12 - 2*4 = 4 := by decide
theorem adm_configuration_count : (12 - 2*4)/2 = 2 := by decide

/-- A nonzero stiffness coefficient makes the 2x2 null-velocity
constraint bracket determinant nonzero (in this scalar ring model). -/
theorem second_class_scalar (c : Int) (hc : c ≠ 0) : c*c ≠ 0 :=
  Int.mul_ne_zero hc hc

theorem trace_contact_cleared : (1 : Nat)*4 = 2*2 := by decide
theorem trace_contact_second_cleared : (1 : Nat)*12 = 3*4 := by decide
theorem anisotropic_inertia_ratio : 300*97853 < (30371328 : Nat) := by decide
theorem cross_nyquist_denominator : (182227968 : Nat) = 9216*19773 := by decide
theorem cross_half_numerator : 2*58813 = (97853 : Nat)+19773 := by decide
theorem cross_edge_numerator : 97853-19773 = (78080 : Nat) := by decide

/-- Conditional support exclusion: any positive spectral weight constrained
to the uniform integer-scaled gap cannot occur below it. Scale is 32. -/
theorem connected_weight_below_gap (e w : Nat)
    (support : 0 < w → 93 ≤ e) (he : e < 93) : w = 0 := by
  by_cases hw : w = 0
  · exact hw
  · have hw' : 0 < w := by omega
    have hh := support hw'
    omega

/-- The scalar axial Hamiltonian constraint and spatial gauge shifts give
the familiar trace-free transverse metric shape in the ADM benchmark.
These algebraic coordinate consequences do not derive the constraints. -/
theorem axial_tt_metric (xx yy zz xz yz : Int)
    (hc : xx+yy=0) (hz : zz=0) (hx : xz=0) (hy : yz=0) :
    yy = -xx ∧ zz=0 ∧ xz=0 ∧ yz=0 := by
  omega

theorem vertex_displacement_kernel (x y z : Int)
    (hx : x=0) (hy : y=0 ∨ x+y=0) (hz : z=0 ∨ x+z=0) :
    x=0 ∧ y=0 ∧ z=0 := by omega

theorem triangulated_euler (n : Nat) : n + 12*n = 7*n + 6*n := by omega
theorem triangulated_edge_quotient (n : Nat) : 7*n - 3*n = 4*n := by omega

/-- Cleared-denominator axial Regge Hessian polynomial identity,
independent of the symbolic dihedral-coefficient derivation. -/
theorem axial_regge_hessian (a b c d : Int) :
    -(a*a)+2*(a*b)-(b*b)-(c*c)+2*(c*d)-(d*d) =
    -((a-b)*(a-b)+(c-d)*(c-d)) := by
  simp only [Int.sub_mul, Int.mul_sub]
  rw [Int.mul_comm b a,Int.mul_comm d c]
  omega

#print axioms face_dimension_table
#print axioms face_generic_frozen
#print axioms face_axial_dimension
#print axioms face_planar_dimension
#print axioms inertia_rank_table
#print axioms generic_five
#print axioms nyquist_one_four
#print axioms nyquist_two_three
#print axioms nyquist_three_three
#print axioms phase_count_second_class
#print axioms low_momentum_phase_count
#print axioms adm_phase_count
#print axioms adm_configuration_count
#print axioms second_class_scalar
#print axioms trace_contact_cleared
#print axioms trace_contact_second_cleared
#print axioms anisotropic_inertia_ratio
#print axioms cross_nyquist_denominator
#print axioms cross_half_numerator
#print axioms cross_edge_numerator
#print axioms connected_weight_below_gap
#print axioms axial_tt_metric
#print axioms vertex_displacement_kernel
#print axioms triangulated_euler
#print axioms triangulated_edge_quotient
#print axioms axial_regge_hessian
end TFT.COSMO.Constrained
