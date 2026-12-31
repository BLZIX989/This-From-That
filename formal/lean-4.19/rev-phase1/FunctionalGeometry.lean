import Mathlib

/-! TFT Phase I extension, REV.41–49. Actual Fréchet and integral
calculus, smooth local connection coefficients, and manifold Lie brackets.
The global Einstein-Hilbert functional, ADM Poisson bracket, spin bundles and
nonperturbative QFT are not formalized by these statements. -/
open scoped InnerProductSpace Topology Manifold ContDiff
open ContinuousLinearMap MeasureTheory
namespace TFT.PhaseI

section Functional
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- An actual Fréchet derivative on an arbitrary real inner-product space,
not a finite-coordinate polynomial surrogate. K is a bounded operator. -/
theorem quadratic_fderiv (K : E →L[ℝ] E) (x : E)
    (hK : ∀ a b : E, ⟪a, K b⟫_ℝ = ⟪K a, b⟫_ℝ) :
    HasFDerivAt (fun y : E => (1/2 : ℝ)*⟪y, K y⟫_ℝ)
      (innerSL ℝ (K x)) x := by
  have h := ((ContinuousLinearMap.id ℝ E).hasFDerivAt (x := x)).inner ℝ
    (K.hasFDerivAt (x := x))
  have h' := h.const_smul (1/2 : ℝ)
  change HasFDerivAt _ _ x at h'
  convert h' using 1
  ext v
  simp only [ContinuousLinearMap.smul_apply, ContinuousLinearMap.comp_apply,
    fderivInnerCLM_apply, ContinuousLinearMap.prod_apply, ContinuousLinearMap.id_apply,
    innerSL_apply, smul_eq_mul]
  rw [hK x v, real_inner_comm v (K x)]
  ring

theorem quadratic_stationary (K : E →L[ℝ] E) (x : E)
    (hK : ∀ a b : E, ⟪a,K b⟫_ℝ = ⟪K a,b⟫_ℝ) :
    fderiv ℝ (fun y : E => (1/2 : ℝ)*⟪y,K y⟫_ℝ) x = 0 ↔ K x=0 := by
  rw [(quadratic_fderiv K x hK).fderiv]
  constructor
  · intro hx
    have z := congrArg (fun L : E →L[ℝ] ℝ => L (K x)) hx
    simp only [innerSL_apply, ContinuousLinearMap.zero_apply] at z
    exact inner_self_eq_zero.mp z
  · intro hx
    simp [hx]

end Functional

section IntervalAction

/-- An exact action polynomial for arbitrary continuous profiles, not samples. -/
noncomputable def intervalAction (a b w : ℝ) (q p : ℝ → ℝ) : ℝ :=
  ∫ x in a..b, (p x^2-w*q x^2)/2

noncomputable def intervalFirst (a b w : ℝ) (q p h k : ℝ → ℝ) : ℝ :=
  ∫ x in a..b, p x*k x-w*q x*h x

theorem interval_action_expansion (a b w t : ℝ) (q p h k : ℝ → ℝ)
    (hq : Continuous q) (hp : Continuous p) (hh : Continuous h) (hk : Continuous k) :
    intervalAction a b w (fun x => q x+t*h x) (fun x => p x+t*k x) =
      intervalAction a b w q p + t*intervalFirst a b w q p h k +
        t^2*intervalAction a b w h k := by
  unfold intervalAction intervalFirst
  let f : ℝ → ℝ := fun x => (p x^2-w*q x^2)/2
  let g : ℝ → ℝ := fun x => p x*k x-w*q x*h x
  let j : ℝ → ℝ := fun x => (k x^2-w*h x^2)/2
  have hf : Continuous f := by dsimp [f]; fun_prop
  have hg : Continuous g := by dsimp [g]; fun_prop
  have hj : Continuous j := by dsimp [j]; fun_prop
  have e : (∫ x in a..b, ((p x+t*k x)^2-w*(q x+t*h x)^2)/2) =
      ∫ x in a..b, (f x+t*g x)+t^2*j x := by
    apply intervalIntegral.integral_congr
    intro x _
    dsimp [f,g,j]
    ring
  rw [e, intervalIntegral.integral_add ((hf.add (continuous_const.mul hg)).intervalIntegrable a b)
    ((continuous_const.mul hj).intervalIntegrable a b),
    intervalIntegral.integral_add (hf.intervalIntegrable a b)
    ((continuous_const.mul hg).intervalIntegrable a b),
    intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul]

theorem interval_action_derivative (a b w : ℝ) (q p h k : ℝ → ℝ)
    (hq : Continuous q) (hp : Continuous p) (hh : Continuous h) (hk : Continuous k) :
    HasDerivAt (fun t => intervalAction a b w (fun x => q x+t*h x) (fun x => p x+t*k x))
      (intervalFirst a b w q p h k) 0 := by
  have he : (fun t => intervalAction a b w (fun x => q x+t*h x) (fun x => p x+t*k x)) =
      (fun t => intervalAction a b w q p+t*intervalFirst a b w q p h k+t^2*intervalAction a b w h k) := by
    funext t
    exact interval_action_expansion a b w t q p h k hq hp hh hk
  rw [he]
  convert ((hasDerivAt_const (0 : ℝ) (intervalAction a b w q p)).add
    ((hasDerivAt_id (0 : ℝ)).mul_const (intervalFirst a b w q p h k))).add
    (((hasDerivAt_id (0 : ℝ)).pow 2).mul_const (intervalAction a b w h k)) using 1 <;> simp

theorem weak_euler_lagrange (a b w : ℝ) (q p pp h k : ℝ → ℝ)
    (hq : Continuous q) (hp : Continuous p) (hpp : Continuous pp)
    (hh : Continuous h) (hk : Continuous k)
    (hdp : ∀ x ∈ Set.uIcc a b, HasDerivAt p (pp x) x)
    (hdh : ∀ x ∈ Set.uIcc a b, HasDerivAt h (k x) x) :
    intervalFirst a b w q p h k = p b*h b-p a*h a -
      ∫ x in a..b, (pp x+w*q x)*h x := by
  unfold intervalFirst
  have e : (∫ x in a..b, (pp x+w*q x)*h x) =
      ∫ x in a..b, pp x*h x+w*(q x*h x) := by
    apply intervalIntegral.integral_congr
    intro x _
    ring
  have hinteg : Continuous (fun x => w*q x*h x) := (continuous_const.mul hq).mul hh
  have hprod : Continuous (fun x => pp x*h x) := hpp.mul hh
  rw [intervalIntegral.integral_sub ((hp.mul hk).intervalIntegrable a b) (hinteg.intervalIntegrable a b),
    intervalIntegral.integral_mul_deriv_eq_deriv_mul hdp hdh (hpp.intervalIntegrable a b)
      (hk.intervalIntegrable a b), e,
    intervalIntegral.integral_add (hprod.intervalIntegrable a b)
      ((continuous_const.mul (hq.mul hh)).intervalIntegrable a b)]
  have e2 : (∫ x in a..b, w*q x*h x) = ∫ x in a..b, w*(q x*h x) := by
    apply intervalIntegral.integral_congr
    intro x _
    ring
  rw [e2]
  ring

theorem stationary_oscillator (a b w : ℝ) (q p pp h k : ℝ → ℝ)
    (hq : Continuous q) (hp : Continuous p) (hpp : Continuous pp)
    (hh : Continuous h) (hk : Continuous k)
    (hdp : ∀ x ∈ Set.uIcc a b, HasDerivAt p (pp x) x)
    (hdh : ∀ x ∈ Set.uIcc a b, HasDerivAt h (k x) x)
    (ha : h a=0) (hb : h b=0)
    (heq : ∀ x ∈ Set.uIcc a b, pp x+w*q x=0) :
    HasDerivAt (fun t => intervalAction a b w (fun x => q x+t*h x) (fun x => p x+t*k x)) 0 0 := by
  have H := interval_action_derivative a b w q p h k hq hp hh hk
  have hz : intervalFirst a b w q p h k=0 := by
    rw [weak_euler_lagrange a b w q p pp h k hq hp hpp hh hk hdp hdh, ha,hb]
    have z : (∫ x in a..b, (pp x+w*q x)*h x)=0 := by
      rw [intervalIntegral.integral_congr (g := fun _ => (0:ℝ))]
      · simp
      · intro x hx
        change (pp x+w*q x)*h x=0
        rw [heq x hx, zero_mul]
    rw [z]
    ring
  simpa only [hz] using H


/-- The profile p really is the velocity of q on the interval. Here the
variation differentiates the path's actual derivative, not an independent
placeholder for a velocity. -/
theorem oscillator_path_stationary (a b w : ℝ) (q p pp h k : ℝ → ℝ)
    (hq : Continuous q) (hp : Continuous p) (hpp : Continuous pp)
    (hh : Continuous h) (hk : Continuous k)
    (hdq : ∀ x ∈ Set.uIcc a b, HasDerivAt q (p x) x)
    (hdp : ∀ x ∈ Set.uIcc a b, HasDerivAt p (pp x) x)
    (hdh : ∀ x ∈ Set.uIcc a b, HasDerivAt h (k x) x)
    (ha : h a=0) (hb : h b=0)
    (heq : ∀ x ∈ Set.uIcc a b, pp x+w*q x=0) :
    HasDerivAt (fun t => intervalAction a b w (fun x => q x+t*h x)
      (deriv (fun x => q x+t*h x))) 0 0 := by
  have he : (fun t => intervalAction a b w (fun x => q x+t*h x)
      (deriv (fun x => q x+t*h x))) =
      (fun t => intervalAction a b w (fun x => q x+t*h x)
      (fun x => p x+t*k x)) := by
    funext t
    unfold intervalAction
    apply intervalIntegral.integral_congr
    intro x hx
    have hhx := ((hdq x hx).add ((hdh x hx).const_mul t)).deriv
    change ((deriv (fun y => q y+t*h y) x)^2-w*(q x+t*h x)^2)/2 =
      ((p x+t*k x)^2-w*(q x+t*h x)^2)/2
    rw [hhx]
  rw [he]
  exact stationary_oscillator a b w q p pp h k hq hp hpp hh hk hdp hdh ha hb heq

end IntervalAction

section Geometry
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
variable {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F]

/-- Derivative of a local one-form applied to a fixed frame vector. -/
theorem derivative_eval (A : E → E →L[ℝ] F) (x u v : E)
    (hA : DifferentiableAt ℝ A x) :
    fderiv ℝ (fun y => A y v) x u = fderiv ℝ A x u v := by
  have h := ((ContinuousLinearMap.apply ℝ F) v).hasFDerivAt.comp x hA.hasFDerivAt
  exact congrArg (fun L : E →L[ℝ] F => L u) h.fderiv

theorem differentiable_eval (A : E → E →L[ℝ] F) (x v : E)
    (hA : DifferentiableAt ℝ A x) :
    DifferentiableAt ℝ (fun y => A y v) x := by
  have h := ((ContinuousLinearMap.apply ℝ F) v).hasFDerivAt.comp x hA.hasFDerivAt
  exact h.differentiableAt

theorem mixed_derivatives (f : E → F) (x u v : E)
    (h : ContDiffAt ℝ 2 f x) :
    fderiv ℝ (fderiv ℝ f) x u v = fderiv ℝ (fderiv ℝ f) x v u :=
  (h.isSymmSndFDerivAt (by simp)).eq u v

noncomputable def exteriorOne (A : E → E →L[ℝ] F) (x u v : E) : F :=
  fderiv ℝ A x u v - fderiv ℝ A x v u

theorem abelian_curvature_invariant (A : E → E →L[ℝ] F) (phi : E → F) (x u v : E)
    (hA : DifferentiableAt ℝ A x) (hphi : ContDiffAt ℝ 2 phi x) :
    exteriorOne (fun y => A y+fderiv ℝ phi y) x u v = exteriorOne A x u v := by
  have hd : DifferentiableAt ℝ (fderiv ℝ phi) x :=
    (hphi.fderiv_right (m := 1) (by norm_num)).differentiableAt (by norm_num)
  unfold exteriorOne
  rw [fderiv_add hA hd]
  simp only [ContinuousLinearMap.add_apply]
  rw [mixed_derivatives phi x u v hphi]
  abel

/-- Actual Fréchet derivative of inversion composed with a differentiable
field of invertible operators, in any normed algebra supporting the geometric
series inverse theorem. -/
theorem inverse_field_fderiv {R : Type*} [NormedRing R] [NormedAlgebra ℝ R]
    [HasSummableGeomSeries R] (g : E → R) (x : E) (G : Rˣ)
    (hg : g x = (G : R)) (hd : DifferentiableAt ℝ g x) :
    HasFDerivAt (fun y => Ring.inverse (g y))
      ((-ContinuousLinearMap.mulLeftRight ℝ R (↑G⁻¹) (↑G⁻¹)).comp (fderiv ℝ g x)) x := by
  have H := hasFDerivAt_ringInverse (𝕜 := ℝ) G
  rw [← hg] at H
  exact H.comp x hd.hasFDerivAt

noncomputable def metricGradient (g : E → E →L[ℝ] E →L[ℝ] ℝ) (x u v w : E) :=
  fderiv ℝ g x u v w

theorem symmetric_field_derivative (g : E → E →L[ℝ] E →L[ℝ] F) (x u v w : E)
    (hd : DifferentiableAt ℝ g x) (hs : ∀ y a b, g y a b = g y b a) :
    fderiv ℝ g x u v w = fderiv ℝ g x u w v := by
  have hv := differentiable_eval g x v hd
  have hw := differentiable_eval g x w hd
  have eqf : (fun y : E => g y v w)=(fun y => g y w v) := by funext y; exact hs y v w
  calc
    fderiv ℝ g x u v w = fderiv ℝ (fun y : E => g y v) x u w :=
      congrArg (fun L : E →L[ℝ] F => L w) (derivative_eval g x u v hd).symm
    _ = fderiv ℝ (fun y : E => g y v w) x u := (derivative_eval (fun y => g y v) x u w hv).symm
    _ = fderiv ℝ (fun y : E => g y w v) x u := by rw [eqf]
    _ = fderiv ℝ (fun y : E => g y w) x u v := derivative_eval (fun y => g y w) x u v hw
    _ = fderiv ℝ g x u w v := congrArg (fun L : E →L[ℝ] F => L v) (derivative_eval g x u w hd)

theorem metric_grad_symm (g : E → E →L[ℝ] E →L[ℝ] ℝ) (x u v w : E)
    (hd : DifferentiableAt ℝ g x) (hs : ∀ y a b, g y a b = g y b a) :
    metricGradient g x u v w = metricGradient g x u w v :=
  symmetric_field_derivative g x u v w hd hs


noncomputable def koszulLocal (g : E → E →L[ℝ] E →L[ℝ] ℝ) (x u v w : E) :=
  (metricGradient g x u v w+metricGradient g x v u w-metricGradient g x w u v)/2

theorem koszul_torsion_free (g : E → E →L[ℝ] E →L[ℝ] ℝ) (x u v w : E)
    (hd : DifferentiableAt ℝ g x) (hs : ∀ y a b, g y a b = g y b a) :
    koszulLocal g x u v w = koszulLocal g x v u w := by
  unfold koszulLocal
  rw [metric_grad_symm g x w u v hd hs]
  ring

theorem koszul_compatible (g : E → E →L[ℝ] E →L[ℝ] ℝ) (x u v w : E)
    (hd : DifferentiableAt ℝ g x) (hs : ∀ y a b, g y a b = g y b a) :
    koszulLocal g x u v w+koszulLocal g x u w v=metricGradient g x u v w := by
  unfold koszulLocal
  rw [metric_grad_symm g x u w v hd hs]
  ring

theorem koszul_unique (g : E → E →L[ℝ] E →L[ℝ] ℝ) (x : E)
    (C : E → E → E → ℝ)
    (ht : ∀ u v w, C u v w=C v u w)
    (hc : ∀ u v w, C u v w+C u w v=metricGradient g x u v w) :
    ∀ u v w, C u v w=koszulLocal g x u v w := by
  intro u v w
  unfold koszulLocal
  have a := hc u v w
  have b := hc v u w
  have c := hc w u v
  rw [ht v u w] at b
  rw [ht w u v, ht w v u] at c
  linarith

/-- Pointwise raising through a nondegenerate metric determines the local
connection from its lowered coefficients; no chart gluing is assumed. -/
theorem metric_raising_unique (g : E →L[ℝ] E →L[ℝ] ℝ)
    (hinj : Function.Injective g) (a b : E)
    (h : ∀ w, g a w=g b w) : a=b := hinj (ContinuousLinearMap.ext h)


/-- Actual local curvature on a chart, in commuting coordinate directions. -/
noncomputable def localCurvature (G : E → E →L[ℝ] E →L[ℝ] E) (x u v w : E) :=
  fderiv ℝ G x u v w-fderiv ℝ G x v u w+G x u (G x v w)-G x v (G x u w)

theorem local_curvature_first_bianchi (G : E → E →L[ℝ] E →L[ℝ] E) (x u v w : E)
    (hd : DifferentiableAt ℝ G x) (hs : ∀ y a b, G y a b=G y b a) :
    localCurvature G x u v w+localCurvature G x v w u+localCurvature G x w u v=0 := by
  unfold localCurvature
  rw [symmetric_field_derivative G x u v w hd hs,
      symmetric_field_derivative G x v u w hd hs,
      symmetric_field_derivative G x w v u hd hs]
  rw [hs x v w, hs x u w, hs x v u]
  abel

section Nonabelian
variable {R : Type*} [NormedRing R] [NormedAlgebra ℝ R]

noncomputable def covD (A : E → E →L[ℝ] R) (u : E) (psi : E → R) (x : E) :=
  fderiv ℝ psi x u+A x u*psi x

theorem covariant_commutator (A : E → E →L[ℝ] R) (psi : E → R) (x u v : E)
    (hA : DifferentiableAt ℝ A x) (hp : ContDiffAt ℝ 2 psi x) :
    covD A u (covD A v psi) x-covD A v (covD A u psi) x =
    (exteriorOne A x u v + A x u*A x v-A x v*A x u)*psi x := by
  have hd : DifferentiableAt ℝ (fderiv ℝ psi) x :=
    (hp.fderiv_right (m := 1) (by norm_num)).differentiableAt (by norm_num)
  have hdpsi := hp.differentiableAt (by norm_num : 1 ≤ (2 : WithTop ℕ∞))
  have hEval (w : E) : DifferentiableAt ℝ (fun y => A y w) x :=
    ((ContinuousLinearMap.apply ℝ R) w).differentiableAt.comp x hA
  have hEval' (w : E) : DifferentiableAt ℝ (fun y => fderiv ℝ psi y w) x :=
    ((ContinuousLinearMap.apply ℝ R) w).differentiableAt.comp x hd
  have he (w z : E) : fderiv ℝ (covD A z psi) x w =
      fderiv ℝ (fderiv ℝ psi) x w z + A x z * fderiv ℝ psi x w +
        fderiv ℝ A x w z * psi x := by
    unfold covD
    rw [fderiv_add (hEval' z) ((hEval z).mul hdpsi), fderiv_mul' (hEval z) hdpsi]
    simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply,
      ContinuousLinearMap.smulRight_apply, smul_eq_mul]
    rw [derivative_eval A x w z hA, derivative_eval (fderiv ℝ psi) x w z hd]
    abel
  unfold covD at ⊢
  -- Preserve the inner covariant operators as functions for rewriting.
  change fderiv ℝ (covD A v psi) x u + A x u*covD A v psi x -
    (fderiv ℝ (covD A u psi) x v + A x v*covD A u psi x) = _
  rw [he u v, he v u, mixed_derivatives psi x u v hp]
  unfold covD exteriorOne
  noncomm_ring

end Nonabelian

end Geometry

section Manifold
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]
variable {H : Type*} [TopologicalSpace H] {M : Type*} [TopologicalSpace M]
variable [ChartedSpace H M] {I : ModelWithCorners ℝ E H} [IsManifold I (minSmoothness ℝ 3) M]

/-- The actual smooth-manifold Lie bracket for tangent-bundle sections.
This verifies the geometric shift algebra Jacobi relation, not the ADM
Hamiltonian-Hamiltonian Poisson bracket. -/
theorem manifold_shift_jacobi {U V W : (x : M) → TangentSpace I x}
    (hU : ContMDiff I I.tangent (minSmoothness ℝ 2) (fun x ↦ (⟨x,U x⟩ : TangentBundle I M)))
    (hV : ContMDiff I I.tangent (minSmoothness ℝ 2) (fun x ↦ (⟨x,V x⟩ : TangentBundle I M)))
    (hW : ContMDiff I I.tangent (minSmoothness ℝ 2) (fun x ↦ (⟨x,W x⟩ : TangentBundle I M))) :
    VectorField.mlieBracket I U (VectorField.mlieBracket I V W) =
      VectorField.mlieBracket I (VectorField.mlieBracket I U V) W +
      VectorField.mlieBracket I V (VectorField.mlieBracket I U W) :=
  VectorField.leibniz_identity_mlieBracket hU hV hW
end Manifold

/-- Arithmetic of the imported one-loop group-index formula, not its QFT derivation. -/
theorem one_loop_index_arithmetic :
    (2/3 : ℚ)*6+(1/3)* (3/10) = 41/10 ∧
    (-11/3 : ℚ)*2+(2/3)*6+(1/3)*(1/2) = -19/6 ∧
    (-11/3 : ℚ)*3+(2/3)*6 = -7 := by norm_num

/-- Exact rational endpoints for the tree-level reference scale at central GF.
The monotonic positive fourth root and interpretation of GF are separate. -/
theorem fermi_interval_certificate :
    let gf : ℚ := 2915947/250000000000
    let l : ℚ := 246219640239262063459/1000000000000000000
    let r : ℚ := 246219640239262063460/1000000000000000000
    0 < l ∧ 2*gf^2*l^4 ≤ 1 ∧ 1 < 2*gf^2*r^4 := by norm_num

#print axioms one_loop_index_arithmetic
#print axioms fermi_interval_certificate
#print axioms quadratic_fderiv
#print axioms quadratic_stationary
#print axioms interval_action_expansion
#print axioms interval_action_derivative
#print axioms weak_euler_lagrange
#print axioms stationary_oscillator
#print axioms oscillator_path_stationary
#print axioms derivative_eval
#print axioms differentiable_eval
#print axioms mixed_derivatives
#print axioms abelian_curvature_invariant
#print axioms inverse_field_fderiv
#print axioms symmetric_field_derivative
#print axioms metric_grad_symm
#print axioms koszul_torsion_free
#print axioms koszul_compatible
#print axioms koszul_unique
#print axioms metric_raising_unique
#print axioms local_curvature_first_bianchi
#print axioms covariant_commutator
#print axioms manifold_shift_jacobi
end TFT.PhaseI
