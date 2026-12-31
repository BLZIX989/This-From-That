import Mathlib

/-! TFT-REV-004: algebraic identities used in the general analytical metric
variation and ADM reconstruction. No smooth manifold existence or full
hypersurface-deformation algebra is asserted as kernel-checked. -/
namespace TFT.Rev004

theorem inverse_variation {R : Type*} [Ring R] (G U H : R)
    (h : G*U=1) : H*U+G*(-(U*H*U))=0 := by
  calc
    _=H*U-(G*U)*H*U := by noncomm_ring
    _=0 := by rw [h,one_mul,sub_self]

theorem determinant_variation_two (a b c d u v w z : ℝ) :
    (a+u)*(d+z)-(b+v)*(c+w)-(a*d-b*c) =
      (u*d+a*z-v*c-b*w)+(u*z-v*w) := by ring

noncomputable def loweredGamma (a b c : ℝ) := (a+b-c)/2

theorem torsion_free (a b c : ℝ) : loweredGamma a b c=loweredGamma b a c := by
  unfold loweredGamma
  ring

theorem metric_compatibility (a b c : ℝ) :
    loweredGamma a b c + loweredGamma a c b = a := by
  unfold loweredGamma
  ring

/-- Product variation of the nonlinear connection-product curvature terms. -/
theorem palatini_product_variation (a b c d da db dc dd : ℝ) :
    (a+da)*(b+db)-(c+dc)*(d+dd)-(a*b-c*d) =
    (da*b+a*db-dc*d-c*dd)+(da*db-dc*dd) := by ring

theorem contracted_bianchi_reduction (r b : ℝ) (h : 2*r=b) :
    r-b/2=0 := by linarith

theorem trace_einstein_four (r L T k : ℝ) (h : r-2*r+4*L=k*T) :
    r=4*L-k*T := by linarith

theorem trace_reversed_source (R g T t L k : ℝ)
    (h : R-g*(4*L-k*t)/2+L*g=k*T) :
    R=k*(T-g*t/2)+L*g := by linear_combination h

theorem boundary_normal_cancellation (e d : ℝ) :
    -e*d+2*e*(d/2)=0 := by ring

theorem adm_trace_reversal (a b c : ℝ) :
    ((a-(a+b+c))+(b-(a+b+c))+(c-(a+b+c)))=-2*(a+b+c) := by ring

theorem adm_inverse_trace_reversal (a b c : ℝ) :
    let t := a+b+c
    let p := (a-t)+(b-t)+(c-t)
    (a-t)-p/2=a ∧ (b-t)-p/2=b ∧ (c-t)-p/2=c := by
  dsimp
  constructor
  · ring
  constructor <;> ring

/-- For an arbitrary symmetric 3x3 tensor, trace-reversal kinetic form. -/
theorem adm_kinetic_form (a b c d e f : ℝ) :
    let t := a+b+c
    let p := (a-t)+(b-t)+(c-t)
    ((a-t)^2+(b-t)^2+(c-t)^2+2*(d^2+e^2+f^2))-p^2/2 =
    a^2+b^2+c^2+2*(d^2+e^2+f^2)-t^2 := by
  dsimp
  ring

theorem legendre_quadratic (N A B : ℝ) :
    2*N*A-N*(A+B)=N*(A-B) := by ring

theorem lapse_constraint_from_variation (R L K2 trK : ℝ)
    (h : R-2*L-K2+trK^2=0) : R+trK^2-K2=2*L := by linarith

theorem flrw_hamiltonian (H L : ℝ) (h : 6*H^2-2*L=0) :
    3*H^2=L := by linarith

/-- Trace contraction in the Hamiltonian-Hamiltonian bracket at an
orthonormal frame. Off-diagonal symmetric entries are counted twice. -/
theorem hh_trace_contraction (a b c d e f x y z u v w : ℝ) :
    let p := a+b+c
    let h := x+y+z
    (a-p/2)*(x-h)+(b-p/2)*(y-h)+(c-p/2)*(z-h) +
       2*(d*u+e*v+f*w)=a*x+b*y+c*z+2*(d*u+e*v+f*w) := by
  dsimp
  ring

theorem shift_second_derivative (n m dn dm d2n d2m : ℝ) :
    dn*dm+n*d2m-dm*dn-m*d2n=n*d2m-m*d2n := by ring

theorem regular_constraint_count : 12-2*4=4 ∧ 4/2=2 := by norm_num

#print axioms inverse_variation
#print axioms determinant_variation_two
#print axioms torsion_free
#print axioms metric_compatibility
#print axioms palatini_product_variation
#print axioms contracted_bianchi_reduction
#print axioms trace_einstein_four
#print axioms trace_reversed_source
#print axioms boundary_normal_cancellation
#print axioms adm_trace_reversal
#print axioms adm_inverse_trace_reversal
#print axioms adm_kinetic_form
#print axioms legendre_quadratic
#print axioms lapse_constraint_from_variation
#print axioms flrw_hamiltonian
#print axioms hh_trace_contraction
#print axioms shift_second_derivative
#print axioms regular_constraint_count

end TFT.Rev004
