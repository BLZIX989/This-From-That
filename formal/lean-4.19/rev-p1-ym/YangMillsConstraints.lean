import Mathlib

/-! Algebraic and actual local differential kernels for the classical
Einstein–Yang–Mills canonical reference system. No global functional
Poisson algebra, regional Hilbert-space construction or quantum claim. -/
open scoped ContDiff Topology
open ContinuousLinearMap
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

/-- The actual infinitesimal curvature response of two connection components
and a twice differentiable gauge parameter along constant chart directions. -/
theorem infinitesimal_curvature_fderiv (a b lam : E → R) (x u v : E)
    (ha : DifferentiableAt ℝ a x) (hb : DifferentiableAt ℝ b x)
    (hl : ContDiffAt ℝ 2 lam x) :
    let da := fun y => -fderiv ℝ lam y u-comm (a y) (lam y)
    let db := fun y => -fderiv ℝ lam y v-comm (b y) (lam y)
    fderiv ℝ db x u-fderiv ℝ da x v+comm (da x) (b x)+comm (a x) (db x) =
      comm (lam x) (fderiv ℝ b x u-fderiv ℝ a x v+comm (a x) (b x)) := by
  have hl' : DifferentiableAt ℝ lam x := hl.differentiableAt (by norm_num : 1 ≤ (2 : WithTop ℕ∞))
  have hfd : DifferentiableAt ℝ (fderiv ℝ lam) x :=
    (hl.fderiv_right (m := 1) (by norm_num)).differentiableAt (by norm_num)
  have he (w : E) : DifferentiableAt ℝ (fun y => fderiv ℝ lam y w) x :=
    ((ContinuousLinearMap.apply ℝ R) w).differentiableAt.comp x hfd
  have hev (w z : E) :
      fderiv ℝ (fun y => fderiv ℝ lam y w) x z = fderiv ℝ (fderiv ℝ lam) x z w := by
    have H := ((ContinuousLinearMap.apply ℝ R) w).hasFDerivAt.comp x hfd.hasFDerivAt
    exact congrArg (fun L : E →L[ℝ] R => L z) H.fderiv
  have hvar (c : E → R) (hc : DifferentiableAt ℝ c x) (w z : E) :
      fderiv ℝ (fun y => -fderiv ℝ lam y w-comm (c y) (lam y)) x z =
      -fderiv ℝ (fderiv ℝ lam) x z w-comm (fderiv ℝ c x z) (lam x)
        -comm (c x) (fderiv ℝ lam x z) := by
    have hcomm : DifferentiableAt ℝ (fun y => comm (c y) (lam y)) x := by
      unfold comm
      exact (hc.mul hl').sub (hl'.mul hc)
    rw [fderiv_sub (he w).neg hcomm, fderiv_neg]
    simp only [ContinuousLinearMap.sub_apply, ContinuousLinearMap.neg_apply]
    rw [hev, comm_fderiv c lam x z hc hl']
    noncomm_ring
  dsimp only
  rw [hvar b hb v u, hvar a ha u v]
  exact gauge_curvature_jet (a x) (b x) (lam x) (fderiv ℝ b x u) (fderiv ℝ a x v)
    (fderiv ℝ lam x u) (fderiv ℝ lam x v)
    (fderiv ℝ (fderiv ℝ lam) x u v) (fderiv ℝ (fderiv ℝ lam) x v u)
    (mixed_gauge_derivatives lam x u v hl)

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

#print axioms TFT.PhaseI.YangMills.infinitesimal_curvature_fderiv
