import Mathlib

/-! Reconstructed Phase I geometry, after merged P1-ADM and P1-YM.
The theorem scopes are chart calculus, finite tensor contraction, actual
scalar path derivatives, and test-function separation, not global bundle
construction or general ADM functional-Poisson kernel closure. -/
open ContinuousLinearMap MeasureTheory Filter Metric
open scoped Topology BigOperators ContDiff
namespace TFT.GeometryRebuild

section Duality
variable {V : Type*} [AddCommGroup V] [Module ℝ V] [FiniteDimensional ℝ V]

theorem raise_unique (g : V →ₗ[ℝ] Module.Dual ℝ V)
    (hg : Function.Injective g) (c : Module.Dual ℝ V) : ∃! v, g v = c := by
  have hs : Function.Surjective g :=
    (LinearMap.injective_iff_surjective_of_finrank_eq_finrank
      (Subspace.dual_finrank_eq (K := ℝ) (V := V)).symm).mp hg
  obtain ⟨v,hv⟩ := hs c
  exact ⟨v,hv,fun w hw => hg (hw.trans hv.symm)⟩
end Duality

section Chart
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

theorem eval_fderiv {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F]
    (A : E → E →L[ℝ] F) (x u v : E) (hA : DifferentiableAt ℝ A x) :
    fderiv ℝ (fun y => A y v) x u = fderiv ℝ A x u v := by
  have h := ((ContinuousLinearMap.apply ℝ F) v).hasFDerivAt.comp x hA.hasFDerivAt
  exact congrArg (fun L : E →L[ℝ] F => L u) h.fderiv

theorem eval_diff {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F]
    (A : E → E →L[ℝ] F) (x v : E) (hA : DifferentiableAt ℝ A x) :
    DifferentiableAt ℝ (fun y => A y v) x :=
  (((ContinuousLinearMap.apply ℝ F) v).hasFDerivAt.comp x hA.hasFDerivAt).differentiableAt

theorem pullback_metric_derivative
    (g : E → E →L[ℝ] E →L[ℝ] ℝ) (f : E → E) (J : E → E →L[ℝ] E)
    (x u v w : E) (hg : DifferentiableAt ℝ g (f x))
    (hf : DifferentiableAt ℝ f x) (hJ : DifferentiableAt ℝ J x)
    (h : fderiv ℝ f x = J x) :
    fderiv ℝ (fun y => g (f y) (J y v) (J y w)) x u =
      fderiv ℝ g (f x) (J x u) (J x v) (J x w) +
      g (f x) (fderiv ℝ J x u v) (J x w) +
      g (f x) (J x v) (fderiv ℝ J x u w) := by
  have hgf : DifferentiableAt ℝ (g ∘ f) x := hg.comp (g := g) (f := f) x hf
  have hjv := eval_diff J x v hJ
  have hjw := eval_diff J x w hJ
  change fderiv ℝ (fun y => (g ∘ f) y (J y v) (J y w)) x u = _
  rw [fderiv_clm_apply (hgf.clm_apply hjv) hjw, fderiv_clm_apply hgf hjv,
    fderiv_comp (g := g) (f := f) x hg hf]
  simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.comp_apply,
    ContinuousLinearMap.flip_apply]
  rw [eval_fderiv J x u v hJ, eval_fderiv J x u w hJ, h]
  simp only [Function.comp_apply]
  ring

theorem koszul_overlap
    (g : E → E → ℝ) (d : E → E → E → ℝ) (J : E → E) (H : E → E → E)
    (u v w : E) (hg : ∀ a b, g a b = g b a)
    (hh : ∀ a b, H a b = H b a) :
    let D := fun a b c => d (J a) (J b) (J c) + g (H a b) (J c) + g (J b) (H a c)
    (D u v w + D v u w - D w u v)/2 =
      (d (J u) (J v) (J w) + d (J v) (J u) (J w) - d (J w) (J u) (J v))/2 +
      g (H u v) (J w) := by
  dsimp
  rw [hh v u, hh w u, hh w v, hg (J v) (H u w), hg (J u) (H v w)]
  ring

theorem raised_overlap (g : E →L[ℝ] E →L[ℝ] ℝ)
    (J : E → E) (hJ : Function.Surjective J) (hinj : Function.Injective g)
    (a b : E) (heq : ∀ w, g a (J w) = g b (J w)) : a = b := by
  apply hinj
  ext w
  obtain ⟨z,rfl⟩ := hJ w
  exact heq z

theorem vector_overlap (f : E → E) (J : E → E →L[ℝ] E)
    (Y Z : E → E) (x u : E)
    (hf : DifferentiableAt ℝ f x) (hY : DifferentiableAt ℝ Y (f x))
    (hJ : DifferentiableAt ℝ J x) (hZ : DifferentiableAt ℝ Z x)
    (h : fderiv ℝ f x = J x)
    (heq : (fun y => Y (f y)) =ᶠ[𝓝 x] (fun y => J y (Z y))) :
    fderiv ℝ Y (f x) (J x u) =
      J x (fderiv ℝ Z x u) + fderiv ℝ J x u (Z x) := by
  have hd := heq.fderiv_eq (𝕜 := ℝ)
  change fderiv ℝ (Y ∘ f) x = _ at hd
  rw [fderiv_comp x hY hf, fderiv_clm_apply hJ hZ] at hd
  have e := congrArg (fun L : E →L[ℝ] E => L u) hd
  simpa only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.add_apply,
    ContinuousLinearMap.flip_apply, h] using e

/-- The lowered Koszul expression is an actual continuous covector. -/
noncomputable def koszulCovector
    (d : E →L[ℝ] E →L[ℝ] E →L[ℝ] ℝ) (u v : E) : E →L[ℝ] ℝ :=
  (1/2 : ℝ) • (d u v + d v u -
    ((ContinuousLinearMap.apply ℝ ℝ) v).comp
      (((ContinuousLinearMap.apply ℝ (E →L[ℝ] ℝ)) u).comp d))

theorem koszul_covector_eval
    (d : E →L[ℝ] E →L[ℝ] E →L[ℝ] ℝ) (u v w : E) :
    koszulCovector d u v w = (d u v w + d v u w - d w u v)/2 := by
  simp only [koszulCovector, ContinuousLinearMap.smul_apply,
    ContinuousLinearMap.sub_apply, ContinuousLinearMap.add_apply,
    ContinuousLinearMap.comp_apply, ContinuousLinearMap.apply_apply, smul_eq_mul]
  ring

/-- Curvature skew is forced by twice differentiated metric compatibility.
P and Q are first and second metric jets; dG is the connection jet.
The chart derivative identity for these jets is an analytical dependency. -/
theorem metric_curvature_skew
    (g : E →L[ℝ] E →L[ℝ] ℝ) (G : E → E → E)
    (P : E → E → E → ℝ) (Q : E → E → E → E → ℝ)
    (dG : E → E → E → E) (u v p q : E)
    (hc : ∀ x y z, P x y z = g (G x y) z + g y (G x z))
    (hQ : ∀ x y z w, Q x y z w = Q y x z w)
    (hd : ∀ x y z w, Q x y z w =
      P x (G y z) w + g (dG x y z) w + P x z (G y w) + g z (dG x y w)) :
    let R := fun x y z => dG x y z - dG y x z + G x (G y z) - G y (G x z)
    g (R u v p) q + g p (R u v q) = 0 := by
  dsimp
  have h1 := hd u v p q
  have h2 := hd v u p q
  rw [hQ u v p q] at h1
  rw [hc u (G v p) q, hc u p (G v q)] at h1
  rw [hc v (G u p) q, hc v p (G u q)] at h2
  simp only [map_sub,map_add,ContinuousLinearMap.add_apply,ContinuousLinearMap.sub_apply]
  linarith

end Chart

section Curvature
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
variable {R : Type*} [NormedRing R] [NormedAlgebra ℝ R]

def comm (x y : R) : R := x*y-y*x
noncomputable def curv (A : E → E →L[ℝ] R) (x u v : E) : R :=
  fderiv ℝ A x u v - fderiv ℝ A x v u + comm (A x u) (A x v)

theorem curvature_antisymm (A : E → E →L[ℝ] R) (x u v : E) :
    curv A x u v = -curv A x v u := by
  unfold curv comm
  abel

theorem curvature_fderiv (A : E → E →L[ℝ] R) (x u v w : E)
    (hdA : DifferentiableAt ℝ A x) (hddA : DifferentiableAt ℝ (fderiv ℝ A) x) :
    fderiv ℝ (fun y => curv A y v w) x u =
      fderiv ℝ (fderiv ℝ A) x u v w - fderiv ℝ (fderiv ℝ A) x u w v +
      comm (fderiv ℝ A x u v) (A x w) + comm (A x v) (fderiv ℝ A x u w) := by
  have h (a b : E) : DifferentiableAt ℝ (fun y => fderiv ℝ A y a b) x :=
    eval_diff (fun y => fderiv ℝ A y a) x b (eval_diff (fderiv ℝ A) x a hddA)
  have h2 (a b : E) : fderiv ℝ (fun y => fderiv ℝ A y a b) x u =
      fderiv ℝ (fderiv ℝ A) x u a b := by
    rw [eval_fderiv (fun y => fderiv ℝ A y a) x u b
      (eval_diff (fderiv ℝ A) x a hddA)]
    exact congrArg (fun L : E →L[ℝ] R => L b)
      (eval_fderiv (fderiv ℝ A) x u a hddA)
  have ha := eval_diff A x v hdA
  have hb := eval_diff A x w hdA
  unfold curv comm
  rw [fderiv_add ((h v w).sub (h w v)) ((ha.mul hb).sub (hb.mul ha)),
    fderiv_sub (h v w) (h w v), fderiv_sub (ha.mul hb) (hb.mul ha),
    fderiv_mul' ha hb, fderiv_mul' hb ha]
  simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.sub_apply,
    ContinuousLinearMap.smul_apply, ContinuousLinearMap.smulRight_apply, smul_eq_mul]
  rw [h2 v w,h2 w v, eval_fderiv A x u v hdA, eval_fderiv A x u w hdA]
  noncomm_ring

theorem differential_bianchi (A : E → E →L[ℝ] R) (x u v w : E)
    (hA : ContDiffAt ℝ 2 A x) :
    (fderiv ℝ (fun y => curv A y v w) x u + comm (A x u) (curv A x v w)) +
    (fderiv ℝ (fun y => curv A y w u) x v + comm (A x v) (curv A x w u)) +
    (fderiv ℝ (fun y => curv A y u v) x w + comm (A x w) (curv A x u v)) = 0 := by
  have hd := hA.differentiableAt (by norm_num : 1 ≤ (2 : WithTop ℕ∞))
  have hdd := (hA.fderiv_right (m := 1) (by norm_num)).differentiableAt (by norm_num)
  rw [curvature_fderiv A x u v w hd hdd, curvature_fderiv A x v w u hd hdd,
    curvature_fderiv A x w u v hd hdd]
  have sym (a b : E) : fderiv ℝ (fderiv ℝ A) x a b = fderiv ℝ (fderiv ℝ A) x b a :=
    (hA.isSymmSndFDerivAt (by simp)).eq a b
  rw [sym v u, sym w u, sym w v]
  unfold curv comm
  noncomm_ring

/-- Cyclic frame-slot corrections cancel for a torsion-free coefficient.
Combined with differential_bianchi this is the local covariant Bianchi identity. -/
theorem torsionfree_slot_cancellation (F : E → E → R) (G : E → E → E)
    (u v w : E) (hf : ∀ a b, F a b = -F b a)
    (hg : ∀ a b, G a b = G b a) :
    F (G u v) w + F v (G u w) +
    F (G v w) u + F w (G v u) +
    F (G w u) v + F u (G w v) = 0 := by
  rw [hg v u,hg w u,hg w v,hf v (G u w),hf w (G u v),hf u (G v w)]
  abel

/-- Actual parameter variation of the local curvature expression. X and Y
are the chart spatial derivatives along the parameter path. -/
theorem curvature_parameter_derivative (U V X Y : ℝ → R) (t : ℝ)
    (u' v' x' y' : R) (hU : HasDerivAt U u' t) (hV : HasDerivAt V v' t)
    (hX : HasDerivAt X x' t) (hY : HasDerivAt Y y' t) :
    HasDerivAt (fun s => X s - Y s + comm (U s) (V s))
      (x' - y' + comm u' (V t) + comm (U t) v') t := by
  have H := (hX.sub hY).add ((hU.mul hV).sub (hV.mul hU))
  unfold comm
  convert H using 1
  noncomm_ring

end Curvature

section Riemann
variable {E : Type*}
theorem riemann_pair_symmetry (R : E → E → E → E → ℝ) (a b c d : E)
    (hF : ∀ a b c d, R a b c d = -R b a c d)
    (hL : ∀ a b c d, R a b c d = -R a b d c)
    (hB : ∀ a b c d, R a b c d + R b c a d + R c a b d = 0) :
    R a b c d = R c d a b := by
  have h1 := hB a b c d
  have h2 := hB a b d c
  have h3 := hB a c d b
  have h4 := hB b c d a
  rw [hF c a b d] at h1
  rw [hL a b d c, hF d a b c] at h2
  rw [hL a c d b, hF d a c b, hL a d c b] at h3
  rw [hL b c d a, hL c d b a, hF d b c a, hL b d c a] at h4
  linarith
end Riemann

section Tensor
variable {ι : Type*} [Fintype ι]
/-- Pointwise pseudo-orthonormal contraction. The weights are arbitrary real
numbers; for a Lorentz frame they are -1,+1,+1,+1. -/
theorem contracted_bianchi (D : ι → ι → ι → ι → ι → ℝ)
    (e : ι → ℝ) (j : ι)
    (hF : ∀ u a b c d, D u a b c d = -D u b a c d)
    (hL : ∀ u a b c d, D u a b c d = -D u a b d c)
    (hB : ∀ u a b c d, D u a b c d + D a b u c d + D b u a c d = 0) :
    2 * (∑ a, ∑ b, e a * e b * D a b j a b) =
      ∑ a, ∑ b, e a * e b * D j a b b a := by
  classical
  have hsum : (∑ a, ∑ b, e a * e b * (D a b j a b + D b j a a b + D j a b a b)) = 0 := by
    simp only [hB, mul_zero, Finset.sum_const_zero]
  simp only [mul_add, Finset.sum_add_distrib] at hsum
  have hswap : (∑ a, ∑ b, e a * e b * D b j a a b) =
      ∑ a, ∑ b, e a * e b * D a b j a b := by
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro a _
    apply Finset.sum_congr rfl
    intro b _
    rw [hF a j b b a, hL a b j b a]
    ring
  have hn : (∑ a, ∑ b, e a * e b * D j a b a b) =
      -(∑ a, ∑ b, e a * e b * D j a b b a) := by
    rw [← Finset.sum_neg_distrib]
    apply Finset.sum_congr rfl
    intro a _
    rw [← Finset.sum_neg_distrib]
    apply Finset.sum_congr rfl
    intro b _
    rw [hL j a b a b]
    ring
  rw [hswap,hn] at hsum
  linarith
end Tensor

section Action
theorem dominated_action_derivative {X : Type*} [MeasurableSpace X]
    (μ : Measure X) (L L' : ℝ → X → ℝ) (t ε : ℝ) (bound : X → ℝ)
    (he : 0 < ε) (hm : ∀ᶠ s in 𝓝 t, AEStronglyMeasurable (L s) μ)
    (hi : Integrable (L t) μ) (hm' : AEStronglyMeasurable (L' t) μ)
    (hb : ∀ᵐ a ∂μ, ∀ s ∈ ball t ε, ‖L' s a‖ ≤ bound a)
    (hbi : Integrable bound μ)
    (hd : ∀ᵐ a ∂μ, ∀ s ∈ ball t ε, HasDerivAt (fun x => L x a) (L' s a) s) :
    HasDerivAt (fun s => ∫ a, L s a ∂μ) (∫ a, L' t a ∂μ) t :=
  (hasDerivAt_integral_of_dominated_loc_of_deriv_le he hm hi hm' hb hbi hd).2

theorem test_separation {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E]
    (μ : Measure E) [IsLocallyFiniteMeasure μ] [μ.IsOpenPosMeasure]
    (r : E → ℝ) (hr : Continuous r) (hi : LocallyIntegrable r μ)
    (h : ∀ v : E → ℝ, ContDiff ℝ ∞ v → HasCompactSupport v →
      ∫ x, v x * r x ∂μ = 0) : r = 0 := by
  have hae : ∀ᵐ x ∂μ, r x = 0 := by
    apply ae_eq_zero_of_integral_contDiff_smul_eq_zero hi
    intro v hv hc
    simpa only [smul_eq_mul] using h v hv hc
  exact (hr.ae_eq_iff_eq μ continuous_zero).mp hae

/-- The stationarity conclusion uses actual derivatives and smooth tests. -/
theorem stationarity_equation {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E]
    (μ : Measure E) [IsLocallyFiniteMeasure μ] [μ.IsOpenPosMeasure]
    (r : E → ℝ) (hr : Continuous r) (hi : LocallyIntegrable r μ)
    (S : (E → ℝ) → ℝ → ℝ)
    (h : ∀ v : E → ℝ, ContDiff ℝ ∞ v → HasCompactSupport v →
      HasDerivAt (S v) (∫ x, v x * r x ∂μ) 0) :
    (∀ v : E → ℝ, ContDiff ℝ ∞ v → HasCompactSupport v → HasDerivAt (S v) 0 0) ↔
      r = 0 := by
  constructor
  · intro hz
    apply test_separation μ r hr hi
    intro v hv hc
    exact (h v hv hc).unique (hz v hv hc)
  · intro hz v hv hc
    have H := h v hv hc
    simpa [hz] using H

theorem flrw_lapse_derivative (a v κ Λ N : ℝ) (hN : N ≠ 0) :
    HasDerivAt (fun n => (-3*a*v^2/κ)/n - (Λ*a^3/κ)*n)
      (3*a*v^2/(κ*N^2)-Λ*a^3/κ) N := by
  have H := ((hasDerivAt_const N (-3*a*v^2/κ)).div (hasDerivAt_id N) hN).sub
    ((hasDerivAt_id N).const_mul (Λ*a^3/κ))
  convert H using 1
  simp only [zero_mul, zero_sub, mul_one, id_eq]
  rw [div_mul_eq_div_div]
  ring

theorem volume_density_derivative (d : ℝ → ℝ) (t d' : ℝ)
    (hd : HasDerivAt d d' t) (hp : 0 < d t) :
    HasDerivAt (fun s => Real.sqrt (d s)) (d' / (2 * Real.sqrt (d t))) t := by
  have H := (Real.hasDerivAt_sqrt (ne_of_gt hp)).comp t hd
  convert H using 1
  rw [div_eq_mul_inv]
  ring

/-- The determinant path identity is supplied as a premise. The square-root
density trace variation is an actual derivative. -/
theorem volume_trace_derivative (d : ℝ → ℝ) (t tr : ℝ)
    (hd : HasDerivAt d (d t * tr) t) (hp : 0 < d t) :
    HasDerivAt (fun s => Real.sqrt (d s)) (Real.sqrt (d t) * tr / 2) t := by
  have H := volume_density_derivative d t (d t * tr) hd hp
  convert H using 1
  have hs : Real.sqrt (d t) ≠ 0 := ne_of_gt (Real.sqrt_pos.2 hp)
  field_simp [hs]
  linear_combination 2 * tr * (Real.sq_sqrt (le_of_lt hp))

theorem EH_density_derivative (ρ R : ℝ → ℝ) (t r' R' Λ κ : ℝ)
    (hρ : HasDerivAt ρ r' t) (hR : HasDerivAt R R' t) :
    HasDerivAt (fun s => (ρ s*(R s-2*Λ))/(2*κ))
      ((r'*(R t-2*Λ)+ρ t*R')/(2*κ)) t := by
  have H := (hρ.mul (hR.sub_const (2*Λ))).div_const (2*κ)
  convert H using 1
end Action

#print axioms koszul_covector_eval
#print axioms metric_curvature_skew
#print axioms riemann_pair_symmetry
#print axioms stationarity_equation
#print axioms curvature_parameter_derivative
#print axioms volume_trace_derivative
#print axioms raise_unique
#print axioms eval_fderiv
#print axioms eval_diff
#print axioms pullback_metric_derivative
#print axioms koszul_overlap
#print axioms raised_overlap
#print axioms vector_overlap
#print axioms curvature_antisymm
#print axioms curvature_fderiv
#print axioms differential_bianchi
#print axioms torsionfree_slot_cancellation
#print axioms contracted_bianchi
#print axioms dominated_action_derivative
#print axioms test_separation
#print axioms flrw_lapse_derivative
#print axioms volume_density_derivative
#print axioms EH_density_derivative
end TFT.GeometryRebuild
