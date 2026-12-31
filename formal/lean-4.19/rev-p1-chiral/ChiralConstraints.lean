import Mathlib

/-! Local Clifford/spin-lift and finite constraint kernels.
No assertion of global spin bundle existence, full graded functional reduction,
Einstein-Cartan elimination, quantum anomalies or microscopic identification. -/
namespace TFT.PhaseI.Chiral
section Clifford
variable {R : Type*} [Ring R]

def comm (a b : R) := a*b-b*a

theorem clifford_bivector (a b c : R) :
    comm (comm a b) c =
      a*(b*c+c*b)-(a*c+c*a)*b-b*(a*c+c*a)+(b*c+c*b)*a := by
  unfold comm
  noncomm_ring

theorem spin_lift_jacobi (a b c : R) :
    comm a (comm b c)-comm b (comm a c)=comm (comm a b) c := by
  unfold comm
  noncomm_ring

theorem chirality_even (q a b : R) (ha : q*a= -(a*q)) (hb : q*b= -(b*q)) :
    q*(a*b)=(a*b)*q := by
  calc
    q*(a*b)=(q*a)*b := (mul_assoc q a b).symm
    _= -(a*q)*b := by rw [ha]
    _= - (a*(q*b)) := by noncomm_ring
    _= (a*b)*q := by rw [hb]; noncomm_ring

theorem chirality_spin_generator (q a b : R)
    (ha : q*a= -(a*q)) (hb : q*b= -(b*q)) :
    q*comm a b=comm a b*q := by
  unfold comm
  rw [mul_sub, sub_mul, chirality_even q a b ha hb, chirality_even q b a hb ha]

theorem projector_orthogonality (q : R) (hq : q*q=1) :
    (1-q)*(1+q)=0 ∧ (1+q)*(1-q)=0 := by
  constructor
  · calc
      (1-q)*(1+q)=1-q*q := by noncomm_ring
      _=0 := by rw [hq, sub_self]
  · calc
      (1+q)*(1-q)=1-q*q := by noncomm_ring
      _=0 := by rw [hq, sub_self]

theorem projector_square (q : R) (hq : q*q=1) :
    (1-q)*(1-q)= (1-q)+(1-q) := by
  calc
    (1-q)*(1-q)=1-q-q+q*q := by noncomm_ring
    _=(1-q)+(1-q) := by rw [hq]; noncomm_ring

theorem gamma_flips_chirality (q a : R) (h : q*a= -(a*q)) :
    a*(1-q)=(1+q)*a := by
  rw [add_mul,h]
  noncomm_ring

theorem spin_current_antisymmetric (a b c : R) :
    a*comm b c+comm b c*a =
      a*b*c-a*c*b+b*c*a-c*b*a := by
  unfold comm
  noncomm_ring

theorem spin_current_repeated (a b : R) (h : a*a*b=b*(a*a)) :
    a*comm a b+comm a b*a=0 := by
  calc
    a*comm a b+comm a b*a=(a*a)*b-b*(a*a) := by unfold comm; noncomm_ring
    _=0 := by rw [h, sub_self]

end Clifford

section Canonical
/-- The off-diagonal block form of the odd primary constraint matrix.
The nonzero bracket coefficient is specialized analytically to -i. -/
def constraintBlock (c : ℂ) : Matrix (Fin 2) (Fin 2) ℂ := !![0,c;c,0]

/-- Invertibility of each fermionic second-class block, not an assumed
invertibility of the full gravity--fermion symplectic matrix. -/
theorem constraint_inverse (c d : ℂ) (h : c*d=1) :
    constraintBlock c * constraintBlock d = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [constraintBlock, Matrix.mul_apply, Fin.sum_univ_two, h]

theorem constraint_reverse_inverse (c d : ℂ) (h : c*d=1) :
    constraintBlock d * constraintBlock c = 1 :=
  constraint_inverse d c (by rw [mul_comm, h])

theorem reduced_odd_bracket (c d : ℂ) (h : c*d=1) :
    (0:ℂ)-1*d*1=-d ∧ c ≠ 0 := by
  constructor
  · ring
  · intro hz
    rw [hz,zero_mul] at h
    exact zero_ne_one h

/-- Cancellation of the derivative of a scalar density rescaling in
the symmetrized first-order kinetic expression, for commuting coefficients.
The Grassmann implementation is checked independently. -/
theorem density_rescale_cancel (s ds a b da db : ℝ) :
    (s*a)*(ds*b+s*db)-(ds*a+s*da)*(s*b)=s^2*(a*db-da*b) := by ring

/-- Tetrad inverse pairing variation; the two scalar terms must cancel. -/
theorem tetrad_metric_path (e f de df η : ℝ) :
    HasDerivAt (fun t : ℝ => η*((e+t*de)*(f+t*df)))
      (η*(de*f+e*df)) 0 := by
  have h1 := (hasDerivAt_const (0:ℝ) e).add ((hasDerivAt_id (0:ℝ)).mul_const de)
  have h2 := (hasDerivAt_const (0:ℝ) f).add ((hasDerivAt_id (0:ℝ)).mul_const df)
  convert (h1.mul h2).const_mul η using 1 <;> simp <;> ring

/-- A fixed continuous chirality projector commutes with genuine local
Fréchet differentiation of a spinor profile. -/
theorem chirality_fderiv {E F : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    [NormedAddCommGroup F] [NormedSpace ℝ F] (P : F →L[ℝ] F)
    (ψ : E → F) (x u : E) (hψ : DifferentiableAt ℝ ψ x) :
    fderiv ℝ (fun y => P (ψ y)) x u = P (fderiv ℝ ψ x u) := by
  have H := P.hasFDerivAt.comp x hψ.hasFDerivAt
  exact congrArg (fun L : E →L[ℝ] F => L u) H.fderiv

end Canonical
end TFT.PhaseI.Chiral

#print axioms TFT.PhaseI.Chiral.clifford_bivector
#print axioms TFT.PhaseI.Chiral.spin_lift_jacobi
#print axioms TFT.PhaseI.Chiral.chirality_even
#print axioms TFT.PhaseI.Chiral.chirality_spin_generator
#print axioms TFT.PhaseI.Chiral.projector_orthogonality
#print axioms TFT.PhaseI.Chiral.projector_square
#print axioms TFT.PhaseI.Chiral.gamma_flips_chirality
#print axioms TFT.PhaseI.Chiral.spin_current_antisymmetric
#print axioms TFT.PhaseI.Chiral.spin_current_repeated
#print axioms TFT.PhaseI.Chiral.constraint_inverse
#print axioms TFT.PhaseI.Chiral.constraint_reverse_inverse
#print axioms TFT.PhaseI.Chiral.reduced_odd_bracket
#print axioms TFT.PhaseI.Chiral.density_rescale_cancel
#print axioms TFT.PhaseI.Chiral.tetrad_metric_path
#print axioms TFT.PhaseI.Chiral.chirality_fderiv
