import Mathlib
open MeasureTheory Set
open scoped ENNReal
set_option maxHeartbeats 1800000
set_option linter.unnecessarySeqFocus false
namespace TFT.Euclidean

noncomputable def timeMeasure : Measure ℝ := volume.restrict (Ioi 0)
noncomputable instance : SFinite timeMeasure := by unfold timeMeasure; infer_instance

theorem laplace_monomial (e : ℝ) (he : 0 < e) (k : ℕ) :
    (∫⁻ t, ENNReal.ofReal (t^k) * ENNReal.ofReal (Real.exp (-(e*t))) ∂timeMeasure) =
      ENNReal.ofReal ((k.factorial : ℝ)*(1/e)^(k+1)) := by
  have hi := Real.integral_rpow_mul_exp_neg_mul_Ioi (a := (k:ℝ)+1) (r := e) (by positivity) he
  have hsub : (k:ℝ)+1-1 = (k:ℝ) := by ring
  have hsum : (k:ℝ)+1 = ((k+1:ℕ):ℝ) := by push_cast; rfl
  simp only [hsub, Real.rpow_natCast, Real.Gamma_nat_eq_factorial] at hi
  simp only [hsum, Real.rpow_natCast] at hi
  rw [mul_comm] at hi
  have hpos : 0 < (k.factorial : ℝ)*(1/e)^(k+1) := by positivity
  have hint : Integrable (fun t : ℝ => t^k*Real.exp (-(e*t))) timeMeasure := by
    by_contra h
    have hz := integral_undef h
    change (∫ t : ℝ in Ioi 0, t^k*Real.exp (-(e*t))) = 0 at hz
    linarith
  have hnn : ∀ᵐ t ∂timeMeasure, 0 ≤ t^k*Real.exp (-(e*t)) := by
    filter_upwards [self_mem_ae_restrict (μ := (volume : Measure ℝ)) (measurableSet_Ioi : MeasurableSet (Ioi (0:ℝ)))] with t ht
    have ht' : 0 ≤ t := le_of_lt ht
    positivity
  calc
    _ = ∫⁻ t, ENNReal.ofReal (t^k*Real.exp (-(e*t))) ∂timeMeasure := by
      apply lintegral_congr_ae
      filter_upwards [self_mem_ae_restrict (μ := (volume : Measure ℝ)) measurableSet_Ioi] with t ht
      have ht' : 0 ≤ t := le_of_lt ht
      rw [ENNReal.ofReal_mul (by positivity)]
    _ = ENNReal.ofReal (∫ t, t^k*Real.exp (-(e*t)) ∂timeMeasure) :=
      (ofReal_integral_eq_lintegral_ofReal hint hnn).symm
    _ = _ := by congr 1

variable {α : Type*} [MeasurableSpace α]

noncomputable def euclideanCorrelation (μ : Measure α) (E : α → ℝ) (t : ℝ) : ℝ≥0∞ :=
  ∫⁻ x, ENNReal.ofReal (Real.exp (-(E x*t))) ∂μ

/-- Tonelli and the Gamma integral, valid even when the inverse moment is infinite. -/
theorem euclidean_inverse_moment (μ : Measure α) [SFinite μ] (E : α → ℝ)
    (hE : Measurable E) (hpos : ∀ᵐ x ∂μ, 0 < E x) (k : ℕ) :
    (∫⁻ t, ENNReal.ofReal (t^k) * euclideanCorrelation μ E t ∂timeMeasure) =
      ENNReal.ofReal (k.factorial : ℝ) *
        (∫⁻ x, (ENNReal.ofReal (1/E x))^(k+1) ∂μ) := by
  let H := fun (t : ℝ) (x : α) => ENNReal.ofReal (t^k) * ENNReal.ofReal (Real.exp (-(E x*t)))
  have hH : Measurable (Function.uncurry H) := by
    unfold H Function.uncurry
    exact (ENNReal.measurable_ofReal.comp (measurable_fst.pow_const k)).mul
      (ENNReal.measurable_ofReal.comp (Real.continuous_exp.measurable.comp
        (((hE.comp measurable_snd).mul measurable_fst).neg)))
  have heq : (∫⁻ t, ENNReal.ofReal (t^k)*euclideanCorrelation μ E t ∂timeMeasure) =
      ∫⁻ t, ∫⁻ x, H t x ∂μ ∂timeMeasure := by
    apply lintegral_congr
    intro t
    unfold euclideanCorrelation H
    have hm : Measurable (fun x => ENNReal.ofReal (Real.exp (-(E x*t)))) :=
      ENNReal.measurable_ofReal.comp (Real.continuous_exp.measurable.comp ((hE.mul_const t).neg))
    exact (lintegral_const_mul _ hm).symm
  rw [heq, lintegral_lintegral_swap hH.aemeasurable]
  have hm : Measurable (fun x => (ENNReal.ofReal (1/E x))^(k+1)) :=
    (ENNReal.measurable_ofReal.comp (measurable_const.div hE)).pow_const _
  rw [← lintegral_const_mul _ hm]
  apply lintegral_congr_ae
  filter_upwards [hpos] with x hx
  unfold H
  rw [laplace_monomial (E x) hx k, ENNReal.ofReal_mul (by positivity), ENNReal.ofReal_pow (by positivity)]

#print axioms laplace_monomial
#print axioms euclidean_inverse_moment
end TFT.Euclidean
