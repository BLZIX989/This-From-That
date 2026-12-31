import Mathlib

/-! Algebraic and actual local differential kernels for the classical
Einstein–Yang–Mills canonical reference system. No global functional
Poisson algebra, regional Hilbert-space construction or quantum claim. -/
open scoped ContDiff
namespace TFT.PhaseI.YangMills

section Algebra
variable {R : Type*} [Ring R]
def comm (a b : R) : R := a*b-b*a

theorem comm_jacobi (a b c : R) :
    comm a (comm b c) + comm b (comm c a) + comm c (comm a b) = 0 := by
  unfold comm
  noncomm_ring

theorem comm_derivation (a b c : R) :
    comm a (comm b c) = comm (comm a b) c + comm b (comm a c) := by
  unfold comm
  noncomm_ring

/-- Cancellation of all connection terms in the infinitesimal covariant curl.
The derivative jets are subject to the indicated mixed-derivative equality. -/
theorem gauge_curvature_jet (a b lam da db la lb lab lba : R)
    (h : lab = lba) :
    -lab-comm da lam-comm b la -
      (-lba-comm db lam-comm a lb) +
      comm (-la-comm a lam) b + comm a (-lb-comm b lam) =
      comm lam (da-db+comm a b) := by
  rw [h]
  unfold comm
  noncomm_ring

/-- The field-dependent smearing cannot be treated as a fixed gauge parameter:
the two extra commutator terms combine to one curvature term. -/
theorem covariant_shift_correction (a b dXY dYX aLie : R) :
    aLie+aLie+comm a b-(dXY+comm a b)+(dYX+comm b a) =
    aLie-(dXY-dYX-aLie+comm a b) := by
  unfold comm
  noncomm_ring
end Algebra

section Differential
variable {E R : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
  [NormedRing R] [NormedAlgebra ℝ R]

/-- Actual directional derivative of the adjoint product on a chart. -/
theorem comm_fderiv (a b : E → R) (x u : E)
    (ha : DifferentiableAt ℝ a x) (hb : DifferentiableAt ℝ b x) :
    fderiv ℝ (fun y => comm (a y) (b y)) x u =
      comm (fderiv ℝ a x u) (b x) + comm (a x) (fderiv ℝ b x u) := by
  unfold comm
  rw [fderiv_sub (ha.mul hb) (hb.mul ha)]
  rw [fderiv_mul' ha hb, fderiv_mul' hb ha]
  simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.sub_apply,
    ContinuousLinearMap.smul_apply, ContinuousLinearMap.smulRight_apply, smul_eq_mul]
  noncomm_ring

theorem mixed_gauge_derivatives (lam : E → R) (x u v : E)
    (hl : ContDiffAt ℝ 2 lam x) :
    fderiv ℝ (fderiv ℝ lam) x u v =
      fderiv ℝ (fderiv ℝ lam) x v u :=
  (hl.isSymmSndFDerivAt (by simp)).eq u v

end Differential

section Pairing
abbrev V := Fin 3 → ℝ
def cross (a b : V) : V := ![a 1*b 2-a 2*b 1,a 2*b 0-a 0*b 2,a 0*b 1-a 1*b 0]
def dot (a b : V) : ℝ := a 0*b 0+a 1*b 1+a 2*b 2

theorem su2_pairing (a b c : V) :
    dot a (cross b c) = dot (cross a b) c := by
  simp [dot,cross, Matrix.cons_val_zero, Matrix.cons_val_one]
  ring

theorem su2_gauss_density (a e l m dl dm : V) :
    dot (cross e l) (-dm-cross a m) - dot (-dl-cross a l) (cross e m) =
      -dot e (cross dl m+cross l dm+cross a (cross l m)) := by
  simp [dot,cross, Pi.neg_apply, Pi.sub_apply, Pi.add_apply, Matrix.cons_val_zero, Matrix.cons_val_one]
  ring

theorem lapse_magnetic_cancel (N M dN dM E F w : ℝ) :
    (-(dN*F+N*w))*(M*E) - (N*E)*(-(dM*F+M*w)) =
      E*F*(N*dM-M*dN) := by ring

theorem mixed_gravity_cancel (N M P Q : ℝ) :
    -(N*P)*(M*Q)+(N*Q)*(M*P)=0 := by ring

theorem stress_energy_projection (electric magnetic g : ℝ) :
    (electric + (-2*electric+magnetic)/4)/g =
      (electric/2+magnetic/4)/g := by ring

end Pairing
end TFT.PhaseI.YangMills

#print axioms TFT.PhaseI.YangMills.comm_jacobi
#print axioms TFT.PhaseI.YangMills.comm_derivation
#print axioms TFT.PhaseI.YangMills.gauge_curvature_jet
#print axioms TFT.PhaseI.YangMills.covariant_shift_correction
#print axioms TFT.PhaseI.YangMills.comm_fderiv
#print axioms TFT.PhaseI.YangMills.mixed_gauge_derivatives
#print axioms TFT.PhaseI.YangMills.su2_pairing
#print axioms TFT.PhaseI.YangMills.su2_gauss_density
#print axioms TFT.PhaseI.YangMills.lapse_magnetic_cancel
#print axioms TFT.PhaseI.YangMills.mixed_gravity_cancel
#print axioms TFT.PhaseI.YangMills.stress_energy_projection
