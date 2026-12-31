import Mathlib

/-! Independent Phase I supplement: weighted scalar Hamiltonian variations, actual
interval integration by parts and a scalar matter bracket on field profiles.
The full three-dimensional Einstein–scalar bracket is an analytical theorem;
these kernel statements do not construct its global symplectic phase space. -/
open MeasureTheory
namespace TFT.PhaseI.MatterConstraints

noncomputable def density (A B C q d p : ℝ) : ℝ :=
  (A*p^2+B*d^2+C*q^2)/2

noncomputable def firstDensity (A B C q d p h k r : ℝ) : ℝ :=
  A*p*r+B*d*k+C*q*h

theorem density_expansion (A B C q d p h k r t : ℝ) :
    density A B C (q+t*h) (d+t*k) (p+t*r) =
    density A B C q d p+t*firstDensity A B C q d p h k r+
      t^2*density A B C h k r := by
  unfold density firstDensity
  ring

noncomputable def hamiltonian (a b : ℝ) (A B C q d p : ℝ → ℝ) : ℝ :=
  ∫ x in a..b, density (A x) (B x) (C x) (q x) (d x) (p x)

noncomputable def firstVariation (a b : ℝ)
    (A B C q d p h k r : ℝ → ℝ) : ℝ :=
  ∫ x in a..b, firstDensity (A x) (B x) (C x) (q x) (d x) (p x) (h x) (k x) (r x)

theorem hamiltonian_expansion (a b t : ℝ)
    (A B C q d p h k r : ℝ → ℝ)
    (hA : Continuous A) (hB : Continuous B) (hC : Continuous C)
    (hq : Continuous q) (hd : Continuous d) (hp : Continuous p)
    (hh : Continuous h) (hk : Continuous k) (hr : Continuous r) :
    hamiltonian a b A B C (fun x => q x+t*h x) (fun x => d x+t*k x)
      (fun x => p x+t*r x) =
    hamiltonian a b A B C q d p+t*firstVariation a b A B C q d p h k r+
      t^2*hamiltonian a b A B C h k r := by
  unfold hamiltonian firstVariation
  let f : ℝ → ℝ := fun x => density (A x) (B x) (C x) (q x) (d x) (p x)
  let g : ℝ → ℝ := fun x => firstDensity (A x) (B x) (C x) (q x) (d x) (p x) (h x) (k x) (r x)
  let j : ℝ → ℝ := fun x => density (A x) (B x) (C x) (h x) (k x) (r x)
  have hf : Continuous f := by dsimp [f, density]; fun_prop
  have hg : Continuous g := by dsimp [g, firstDensity]; fun_prop
  have hj : Continuous j := by dsimp [j, density]; fun_prop
  have e : (∫ x in a..b, density (A x) (B x) (C x) (q x+t*h x)
      (d x+t*k x) (p x+t*r x)) = ∫ x in a..b, (f x+t*g x)+t^2*j x := by
    apply intervalIntegral.integral_congr
    intro x _
    exact density_expansion (A x) (B x) (C x) (q x) (d x) (p x) (h x) (k x) (r x) t
  rw [e, intervalIntegral.integral_add ((hf.add (continuous_const.mul hg)).intervalIntegrable a b)
    ((continuous_const.mul hj).intervalIntegrable a b),
    intervalIntegral.integral_add (hf.intervalIntegrable a b) ((continuous_const.mul hg).intervalIntegrable a b),
    intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul]

theorem hamiltonian_path_deriv (a b : ℝ)
    (A B C q d p h k r : ℝ → ℝ)
    (hA : Continuous A) (hB : Continuous B) (hC : Continuous C)
    (hq : Continuous q) (hd : Continuous d) (hp : Continuous p)
    (hh : Continuous h) (hk : Continuous k) (hr : Continuous r)
    (hdq : ∀ x ∈ Set.uIcc a b, HasDerivAt q (d x) x)
    (hdh : ∀ x ∈ Set.uIcc a b, HasDerivAt h (k x) x) :
    HasDerivAt (fun t => hamiltonian a b A B C (fun x => q x+t*h x)
      (deriv (fun x => q x+t*h x)) (fun x => p x+t*r x))
      (firstVariation a b A B C q d p h k r) 0 := by
  have he : (fun t => hamiltonian a b A B C (fun x => q x+t*h x)
    (deriv (fun x => q x+t*h x)) (fun x => p x+t*r x)) =
    (fun t => hamiltonian a b A B C q d p+t*firstVariation a b A B C q d p h k r+
      t^2*hamiltonian a b A B C h k r) := by
    funext t
    rw [← hamiltonian_expansion a b t A B C q d p h k r hA hB hC hq hd hp hh hk hr]
    unfold hamiltonian
    apply intervalIntegral.integral_congr
    intro x hx
    have hhx := ((hdq x hx).add ((hdh x hx).const_mul t)).deriv
    change density (A x) (B x) (C x) (q x+t*h x)
      (deriv (fun y => q y+t*h y) x) (p x+t*r x) =
      density (A x) (B x) (C x) (q x+t*h x) (d x+t*k x) (p x+t*r x)
    rw [hhx]
  rw [he]
  convert ((hasDerivAt_const (0 : ℝ) (hamiltonian a b A B C q d p)).add
    ((hasDerivAt_id (0 : ℝ)).mul_const (firstVariation a b A B C q d p h k r))).add
    (((hasDerivAt_id (0 : ℝ)).pow 2).mul_const (hamiltonian a b A B C h k r)) using 1 <;> simp

/-- Boundary flux is preserved, rather than silently discarded. -/
theorem weighted_weak_variation (a b : ℝ) (A B C q d p h k r F : ℝ → ℝ)
    (hA : Continuous A) (hB : Continuous B) (hC : Continuous C)
    (hq : Continuous q) (hd : Continuous d) (hp : Continuous p)
    (hh : Continuous h) (hk : Continuous k) (hr : Continuous r) (hF : Continuous F)
    (hflux : ∀ x ∈ Set.uIcc a b, HasDerivAt (fun y => B y*d y) (F x) x)
    (hdh : ∀ x ∈ Set.uIcc a b, HasDerivAt h (k x) x) :
    firstVariation a b A B C q d p h k r =
      (∫ x in a..b, A x*p x*r x+(C x*q x-F x)*h x) +
        (B b*d b*h b-B a*d a*h a) := by
  unfold firstVariation firstDensity
  have h1 : Continuous (fun x => A x*p x*r x) := by fun_prop
  have h2 : Continuous (fun x => B x*d x*k x) := by fun_prop
  have h3 : Continuous (fun x => C x*q x*h x) := by fun_prop
  have h4 : Continuous (fun x => F x*h x) := by fun_prop
  have hb : (∫ x in a..b, B x*d x*k x) =
      B b*d b*h b-B a*d a*h a-(∫ x in a..b, F x*h x) :=
    intervalIntegral.integral_mul_deriv_eq_deriv_mul hflux hdh
      (hF.intervalIntegrable a b) (hk.intervalIntegrable a b)
  rw [intervalIntegral.integral_add ((h1.add h2).intervalIntegrable a b) (h3.intervalIntegrable a b),
    intervalIntegral.integral_add (h1.intervalIntegrable a b) (h2.intervalIntegrable a b), hb]
  have e : (∫ x in a..b, A x*p x*r x+(C x*q x-F x)*h x) =
      ∫ x in a..b, A x*p x*r x+(C x*q x*h x-F x*h x) := by
    apply intervalIntegral.integral_congr
    intro x _
    ring
  rw [e, intervalIntegral.integral_add (h1.intervalIntegrable a b) ((h3.sub h4).intervalIntegrable a b),
    intervalIntegral.integral_sub (h3.intervalIntegrable a b) (h4.intervalIntegrable a b)]
  ring

/-- Actual local derivative of the weighted flux, not independent symbols for flux jets. -/
theorem local_matter_bracket (N M f A p v : ℝ → ℝ) (x : ℝ)
    (hN : DifferentiableAt ℝ N x) (hM : DifferentiableAt ℝ M x)
    (hf : DifferentiableAt ℝ f x) :
    (N x*v x-deriv (fun y => N y*f y) x)*(M x*A x*p x) -
      (N x*A x*p x)*(M x*v x-deriv (fun y => M y*f y) x) =
    A x*p x*f x*(N x*deriv M x-M x*deriv N x) := by
  rw [(hN.hasDerivAt.mul hf.hasDerivAt).deriv, (hM.hasDerivAt.mul hf.hasDerivAt).deriv]
  ring

/-- Exact integrated scalar bracket for arbitrary differentiable lapse and flux
profiles on an interval, with coefficients and potential response fixed. -/
theorem integrated_matter_bracket (a b : ℝ) (N M f A p v : ℝ → ℝ)
    (hN : ∀ x ∈ Set.uIcc a b, DifferentiableAt ℝ N x)
    (hM : ∀ x ∈ Set.uIcc a b, DifferentiableAt ℝ M x)
    (hf : ∀ x ∈ Set.uIcc a b, DifferentiableAt ℝ f x) :
    (∫ x in a..b, (N x*v x-deriv (fun y => N y*f y) x)*(M x*A x*p x) -
      (N x*A x*p x)*(M x*v x-deriv (fun y => M y*f y) x)) =
    ∫ x in a..b, A x*p x*f x*(N x*deriv M x-M x*deriv N x) := by
  apply intervalIntegral.integral_congr
  intro x hx
  exact local_matter_bracket N M f A p v x (hN x hx) (hM x hx) (hf x hx)

/-- The local gravity-matter cross contribution cancels because both metric
and gravity momentum responses are ultralocal in their respective lapses. -/
theorem ultralocal_mixed_cancel (N M a b : ℝ) :
    N*a*(M*b)-M*a*(N*b)=0 := by ring

/-- Normal projection of the scalar stress tensor. -/
theorem stress_normal (u gradSq V : ℝ) :
    u^2+((-u^2+gradSq)/2+V)=(u^2+gradSq)/2+V := by ring

/-- With an unconstrained trace, the surface variation is not identically zero. -/
theorem boundary_flux_obstruction (c : ℝ) (hc : c ≠ 0) :
    ∃ hb ha : ℝ, c*hb-c*ha ≠ 0 := by
  refine ⟨1, 0, ?_⟩
  simpa using hc

end TFT.PhaseI.MatterConstraints

#print axioms TFT.PhaseI.MatterConstraints.density_expansion
#print axioms TFT.PhaseI.MatterConstraints.hamiltonian_expansion
#print axioms TFT.PhaseI.MatterConstraints.hamiltonian_path_deriv
#print axioms TFT.PhaseI.MatterConstraints.weighted_weak_variation
#print axioms TFT.PhaseI.MatterConstraints.local_matter_bracket
#print axioms TFT.PhaseI.MatterConstraints.integrated_matter_bracket
#print axioms TFT.PhaseI.MatterConstraints.ultralocal_mixed_cancel
#print axioms TFT.PhaseI.MatterConstraints.stress_normal
#print axioms TFT.PhaseI.MatterConstraints.boundary_flux_obstruction
