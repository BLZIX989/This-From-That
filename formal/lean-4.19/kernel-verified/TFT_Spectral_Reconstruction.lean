import Mathlib.MeasureTheory.Integral.Lebesgue.Markov
import Mathlib.MeasureTheory.Integral.MeanInequalities
import Mathlib.MeasureTheory.Function.EssSup
import Mathlib.Analysis.SpecialFunctions.Pow.Continuity
import Mathlib.Tactic

/- Kernel-level statewise spectral reconstruction for a positive probability measure.
   The self-adjoint operator spectral-measure construction is NOT postulated here.
   This file works on the inverse-energy random variable itself. -/
open MeasureTheory Filter Set
open scoped ENNReal NNReal Topology
set_option maxHeartbeats 1500000
namespace TFT.Spectral

variable {α : Type*} [MeasurableSpace α]

noncomputable def moment (μ : Measure α) (X : α → ℝ≥0∞) (n : ℕ) : ℝ≥0∞ :=
  ∫⁻ x, X x ^ n ∂μ

noncomputable def momentRoot (μ : Measure α) (X : α → ℝ≥0∞) (n : ℕ) : ℝ≥0∞ :=
  moment μ X n ^ ((n : ℝ)⁻¹)

theorem positive_rpow_root_tendsto_one (c : ℝ≥0∞) (hc : c ≠ 0) (hfin : c ≠ ⊤) :
    Tendsto (fun n : ℕ => c ^ ((n : ℝ)⁻¹)) atTop (𝓝 1) := by
  have hpos : 0 < c.toReal := ENNReal.toReal_pos hc hfin
  have hn : Tendsto (fun n : ℕ => (n : ℝ)⁻¹) atTop (𝓝 0) :=
    tendsto_inv_atTop_zero.comp tendsto_natCast_atTop_atTop
  have h := (Real.continuousAt_const_rpow (b := 0) hpos.ne').tendsto.comp hn
  have hh := ENNReal.continuous_ofReal.continuousAt.tendsto.comp h
  simp only [Function.comp_apply, Real.rpow_zero, ENNReal.ofReal_one] at hh
  change Tendsto (fun n : ℕ => ENNReal.ofReal (c.toReal ^ ((n : ℝ)⁻¹))) atTop (𝓝 1) at hh
  simpa only [← ENNReal.ofReal_rpow_of_pos hpos, ENNReal.ofReal_toReal hfin] using hh

theorem moment_upper (μ : Measure α) [IsProbabilityMeasure μ]
    (X : α → ℝ≥0∞) (R : ℝ≥0∞) (n : ℕ)
    (h : ∀ᵐ x ∂μ, X x ≤ R) :
    moment μ X n ≤ R ^ n := by
  unfold moment
  calc
    _ ≤ ∫⁻ x, (R ^ n : ℝ≥0∞) ∂μ := lintegral_mono_ae (h.mono fun _ hx => pow_le_pow_left' hx n)
    _ = _ := by simp

theorem moment_lower (μ : Measure α) (X : α → ℝ≥0∞) (hX : Measurable X)
    (a : ℝ≥0∞) (n : ℕ) :
    a ^ n * μ {x | a ≤ X x} ≤ moment μ X n := by
  unfold moment
  calc
    _ ≤ a ^ n * μ {x | a ^ n ≤ X x ^ n} := by
      apply mul_le_mul_left'
      apply measure_mono
      intro x hx
      exact pow_le_pow_left' (show a ≤ X x from hx) n
    _ ≤ _ := mul_meas_ge_le_lintegral (hX.pow_const n) _

theorem essSup_level_positive (μ : Measure α) (X : α → ℝ≥0∞)
    (a : ℝ≥0∞) (ha : a < essSup X μ) :
    0 < μ {x | a ≤ X x} := by
  by_contra! h
  have hz : μ {x | a ≤ X x} = 0 := le_antisymm h bot_le
  have hlt : ∀ᵐ x ∂μ, X x < a := by
    rw [ae_iff]
    simpa only [not_lt] using hz
  exact (not_le_of_gt ha) (essSup_le_of_ae_le a (hlt.mono fun _ hx => hx.le))

theorem momentRoot_upper (μ : Measure α) [IsProbabilityMeasure μ]
    (X : α → ℝ≥0∞) (R : ℝ≥0∞) (n : ℕ) (hn : n ≠ 0)
    (h : ∀ᵐ x ∂μ, X x ≤ R) :
    momentRoot μ X n ≤ R := by
  unfold momentRoot
  calc
    _ ≤ (R ^ n) ^ ((n : ℝ)⁻¹) :=
      ENNReal.rpow_le_rpow (moment_upper μ X R n h) (by positivity)
    _ = R := ENNReal.pow_rpow_inv_natCast hn R

theorem momentRoot_lower (μ : Measure α) (X : α → ℝ≥0∞) (hX : Measurable X)
    (a : ℝ≥0∞) (n : ℕ) (hn : n ≠ 0) :
    a * (μ {x | a ≤ X x}) ^ ((n : ℝ)⁻¹) ≤ momentRoot μ X n := by
  unfold momentRoot
  calc
    _ = (a ^ n * μ {x | a ≤ X x}) ^ ((n : ℝ)⁻¹) := by
      rw [ENNReal.mul_rpow_of_nonneg _ _ (by positivity), ENNReal.pow_rpow_inv_natCast hn]
    _ ≤ _ := ENNReal.rpow_le_rpow (moment_lower μ X hX a n) (by positivity)

/-- Statewise root theorem, including the unbounded-support case. -/
theorem spectral_root_limit (μ : Measure α) [IsProbabilityMeasure μ]
    (X : α → ℝ≥0∞) (hX : Measurable X) :
    Tendsto (momentRoot μ X) atTop (𝓝 (essSup X μ)) := by
  apply tendsto_order.mpr
  constructor
  · intro b hb
    obtain ⟨a, hba, ha⟩ := exists_between hb
    let c := μ {x | a ≤ X x}
    have hc : c ≠ 0 := (essSup_level_positive μ X a ha).ne'
    have hfin : c ≠ ⊤ := measure_ne_top μ _
    have hab : a ≠ ⊤ := ne_top_of_lt ha
    have hl := positive_rpow_root_tendsto_one c hc hfin
    have hmul : Tendsto (fun n : ℕ => a * c ^ ((n : ℝ)⁻¹)) atTop (𝓝 (a * 1)) :=
      (ENNReal.tendsto_mul (Or.inr ENNReal.one_ne_top) (Or.inl one_ne_zero)).comp
        (tendsto_const_nhds.prodMk_nhds hl)
    rw [mul_one] at hmul
    have he : ∀ᶠ n : ℕ in atTop, b < a * c ^ ((n : ℝ)⁻¹) :=
      (tendsto_order.mp hmul).1 b hba
    filter_upwards [he, eventually_ne_atTop 0] with n hbn hn
    exact hbn.trans_le (momentRoot_lower μ X hX a n hn)
  · intro b hb
    filter_upwards [eventually_ne_atTop 0] with n hn
    exact (momentRoot_upper μ X (essSup X μ) n hn (ENNReal.ae_le_essSup X)).trans_lt hb

/-- The sharp uniform moment criterion needs all positive integer orders. -/
theorem all_orders_support_iff (μ : Measure α) [IsProbabilityMeasure μ]
    (X : α → ℝ≥0∞) (hX : Measurable X) (R : ℝ≥0∞) :
    (∀ n : ℕ, 0 < n → moment μ X n ≤ R ^ n) ↔
    (∀ᵐ x ∂μ, X x ≤ R) := by
  constructor
  · intro h
    have hl : essSup X μ ≤ R := by
      apply le_of_tendsto (spectral_root_limit μ X hX)
      filter_upwards [eventually_ne_atTop 0] with n hn
      change moment μ X n ^ ((n : ℝ)⁻¹) ≤ R
      calc
        _ ≤ (R ^ n) ^ ((n : ℝ)⁻¹) :=
          ENNReal.rpow_le_rpow (h n (Nat.pos_of_ne_zero hn)) (by positivity)
        _ = R := ENNReal.pow_rpow_inv_natCast hn R
    exact (ENNReal.ae_le_essSup X).mono fun _ hx => hx.trans hl
  · intro h n _
    exact moment_upper μ X R n h

/-- Reconstruct reciprocal essential supremum, i.e. the bottom energy in the
    spectral measure, with extended-value conventions at zero and infinity. -/
theorem spectral_energy_edge_limit (μ : Measure α) [IsProbabilityMeasure μ]
    (E : α → ℝ≥0∞) (hE : Measurable E) :
    Tendsto (fun n => (momentRoot μ (fun x => (E x)⁻¹) n)⁻¹) atTop
      (𝓝 ((essSup (fun x => (E x)⁻¹) μ)⁻¹)) := by
  exact ENNReal.tendsto_inv_iff.2 (spectral_root_limit μ _ ((continuous_inv : Continuous (fun x : ℝ≥0∞ => x⁻¹)).measurable.comp hE))

theorem energy_gap_criterion (μ : Measure α) [IsProbabilityMeasure μ]
    (E : α → ℝ≥0∞) (hE : Measurable E) (d : ℝ≥0∞) :
    (∀ n : ℕ, 0 < n → moment μ (fun x => (E x)⁻¹) n ≤ (d⁻¹) ^ n) ↔
    (∀ᵐ x ∂μ, d ≤ E x) := by
  have hm : Measurable (fun x => (E x)⁻¹) := (continuous_inv : Continuous (fun x : ℝ≥0∞ => x⁻¹)).measurable.comp hE
  rw [all_orders_support_iff μ (fun x => (E x)⁻¹) hm (d⁻¹)]
  exact ⟨fun h => h.mono fun _ hx => ENNReal.inv_le_inv.mp hx,
         fun h => h.mono fun _ hx => ENNReal.inv_le_inv.mpr hx⟩

/-- Cauchy-Schwarz gives the inverse-moment log-convexity inequality. -/
theorem moment_logconvex (μ : Measure α) (X : α → ℝ≥0∞) (hX : Measurable X)
    (n : ℕ) :
    moment μ X (n+1)^2 ≤ moment μ X n * moment μ X (n+2) := by
  let f := fun x => X x ^ ((n : ℝ)/2)
  let g := fun x => X x ^ (((n : ℝ)+2)/2)
  have hf : Measurable f := ENNReal.continuous_rpow_const.measurable.comp hX
  have hg : Measurable g := ENNReal.continuous_rpow_const.measurable.comp hX
  have hh := ENNReal.lintegral_mul_le_Lp_mul_Lq μ Real.HolderConjugate.two_two hf.aemeasurable hg.aemeasurable
  have hfg : (fun x => (f*g) x) = fun x => X x ^ (n+1) := by
    funext x
    change X x ^ ((n : ℝ)/2) * X x ^ (((n : ℝ)+2)/2) = X x ^ (n+1)
    rw [← ENNReal.rpow_add_of_nonneg _ _ (by positivity) (by positivity)]
    rw [show (n : ℝ)/2+((n : ℝ)+2)/2 = ((n+1 : ℕ) : ℝ) by push_cast; ring, ENNReal.rpow_natCast]
  have hf2 : (fun x => f x ^ (2:ℝ)) = fun x => X x ^ n := by
    funext x
    change (X x ^ ((n : ℝ)/2)) ^ (2:ℝ) = X x ^ n
    rw [← ENNReal.rpow_mul, show (n : ℝ)/2*2 = n by ring, ENNReal.rpow_natCast]
  have hg2 : (fun x => g x ^ (2:ℝ)) = fun x => X x ^ (n+2) := by
    funext x
    change (X x ^ (((n : ℝ)+2)/2)) ^ (2:ℝ) = X x ^ (n+2)
    rw [← ENNReal.rpow_mul, show ((n : ℝ)+2)/2*2 = ((n+2 : ℕ) : ℝ) by push_cast; ring, ENNReal.rpow_natCast]
  change (∫⁻ a, (f*g) a ∂μ) ≤ (∫⁻ a, f a ^ (2:ℝ) ∂μ) ^ (1/(2:ℝ)) *
      (∫⁻ a, g a ^ (2:ℝ) ∂μ) ^ (1/(2:ℝ)) at hh
  rw [hfg, hf2, hg2] at hh
  change moment μ X (n+1) ≤ moment μ X n ^ (1/(2:ℝ)) * moment μ X (n+2) ^ (1/(2:ℝ)) at hh
  calc
    _ ≤ (moment μ X n ^ (1/(2:ℝ)) * moment μ X (n+2) ^ (1/(2:ℝ))) ^ (2:ℕ) :=
      pow_le_pow_left' hh 2
    _ = _ := by
      rw [mul_pow, ← ENNReal.rpow_natCast, ← ENNReal.rpow_natCast, ← ENNReal.rpow_mul, ← ENNReal.rpow_mul]
      norm_num

noncomputable def ratio (μ : Measure α) (X : α → ℝ≥0∞) (n : ℕ) : ℝ≥0∞ :=
  moment μ X (n+1) / moment μ X n

theorem ratio_monotone (μ : Measure α) (X : α → ℝ≥0∞) (hX : Measurable X)
    (h0 : ∀ n, moment μ X n ≠ 0) (hfin : ∀ n, moment μ X n ≠ ⊤) :
    Monotone (ratio μ X) := by
  apply monotone_nat_of_le_succ
  intro n
  unfold ratio
  apply (ENNReal.div_le_iff (h0 n) (hfin n)).2
  have h := moment_logconvex μ X hX n
  have hl : moment μ X (n+1) * moment μ X (n+1) ≤ moment μ X n * moment μ X (n+2) := by
    simpa [pow_two] using h
  have hl' : moment μ X (n+1) * moment μ X (n+1) ≤
      (moment μ X (n+1+1) / moment μ X (n+1) * moment μ X n) * moment μ X (n+1) := by
    rw [mul_assoc, mul_comm (moment μ X n) (moment μ X (n+1)), ← mul_assoc,
      ENNReal.div_mul_cancel (h0 (n+1)) (hfin (n+1)), mul_comm]
    simpa [mul_comm] using hl
  exact (ENNReal.mul_le_mul_right (h0 (n+1)) (hfin (n+1))).mp hl'

theorem ratio_limit (μ : Measure α) [IsProbabilityMeasure μ] (X : α → ℝ≥0∞)
    (hX : Measurable X) (h0 : ∀ n, moment μ X n ≠ 0)
    (hfin : ∀ n, moment μ X n ≠ ⊤) :
    Tendsto (ratio μ X) atTop (𝓝 (essSup X μ)) := by
  let R := essSup X μ
  let S := ⨆ n, ratio μ X n
  have hup : ∀ n, ratio μ X n ≤ R := by
    intro n
    apply (ENNReal.div_le_iff (h0 n) (hfin n)).2
    unfold moment
    rw [← lintegral_const_mul _ (hX.pow_const n)]
    apply lintegral_mono_ae
    filter_upwards [ENNReal.ae_le_essSup X] with x hx
    rw [pow_succ, mul_comm R]
    exact mul_le_mul_left' hx _
  have hSR : S ≤ R := iSup_le hup
  have hbound : ∀ n : ℕ, moment μ X n ≤ S^n := by
    intro n
    induction n with
    | zero => simp [moment]
    | succ n ih =>
      have hn : ratio μ X n ≤ S := le_iSup (ratio μ X) n
      have hm := (ENNReal.div_le_iff (h0 n) (hfin n)).mp hn
      calc
        _ ≤ S * moment μ X n := hm
        _ ≤ S * S^n := mul_le_mul_left' ih S
        _ = _ := by rw [pow_succ, mul_comm]
  have hRS : R ≤ S := essSup_le_of_ae_le S ((all_orders_support_iff μ X hX S).mp (fun n _ => hbound n))
  have heq : S = R := le_antisymm hSR hRS
  change Tendsto (ratio μ X) atTop (𝓝 R)
  rw [← heq]
  exact tendsto_atTop_iSup (ratio_monotone μ X hX h0 hfin)

/-- The reciprocal of the inverse-energy essential supremum is the essential infimum of energy. -/
theorem reciprocal_essSup_eq_essInf (μ : Measure α) (E : α → ℝ≥0∞) :
    (essSup (fun x => (E x)⁻¹) μ)⁻¹ = essInf E μ := by
  apply le_antisymm
  · apply le_essInf_of_ae_le
    filter_upwards [ENNReal.ae_le_essSup (μ := μ) (fun x => (E x)⁻¹)] with x hx
    simpa only [inv_inv] using (ENNReal.inv_le_inv.mpr hx)
  · apply ENNReal.inv_le_inv.mp
    rw [inv_inv]
    apply essSup_le_of_ae_le
    exact (ae_essInf_le (μ := μ) (f := E)).mono fun x hx => ENNReal.inv_le_inv.mpr hx

theorem energy_edge_root (μ : Measure α) [IsProbabilityMeasure μ]
    (E : α → ℝ≥0∞) (hE : Measurable E) :
    Tendsto (fun n => (momentRoot μ (fun x => (E x)⁻¹) n)⁻¹)
      atTop (𝓝 (essInf E μ)) := by
  rw [← reciprocal_essSup_eq_essInf μ E]
  exact spectral_energy_edge_limit μ E hE

theorem energy_edge_ratio (μ : Measure α) [IsProbabilityMeasure μ]
    (E : α → ℝ≥0∞) (hE : Measurable E)
    (h0 : ∀ n, moment μ (fun x => (E x)⁻¹) n ≠ 0)
    (hfin : ∀ n, moment μ (fun x => (E x)⁻¹) n ≠ ⊤) :
    Tendsto (fun n => (ratio μ (fun x => (E x)⁻¹) n)⁻¹)
      atTop (𝓝 (essInf E μ)) := by
  rw [← reciprocal_essSup_eq_essInf μ E]
  have hm : Measurable (fun x => (E x)⁻¹) := continuous_inv.measurable.comp hE
  exact ENNReal.tendsto_inv_iff.2 (ratio_limit μ _ hm h0 hfin)

/-- Uniform reconstruction across any indexed family of probability measures. -/
theorem uniform_energy_gap {ι : Type*} (μ : ι → Measure α)
    [∀ i, IsProbabilityMeasure (μ i)] (E : α → ℝ≥0∞) (hE : Measurable E) (d : ℝ≥0∞) :
    (∀ i n, 0 < n → moment (μ i) (fun x => (E x)⁻¹) n ≤ (d⁻¹)^n) ↔
      d ≤ ⨅ i, essInf E (μ i) := by
  constructor
  · intro h
    apply le_iInf
    intro i
    exact le_essInf_of_ae_le d ((energy_gap_criterion (μ i) E hE d).mp (h i))
  · intro h i
    apply (energy_gap_criterion (μ i) E hE d).mpr
    exact (ae_essInf_le (μ := μ i) (f := E)).mono fun _ hx => (h.trans (iInf_le _ i)).trans hx

/-- Dense-probe implication once the spectral projection/measure relation
    has been supplied. This theorem does not construct the spectral measure. -/
theorem dense_probe_projection_criterion {ι H : Type*} [TopologicalSpace H] [T2Space H] [Zero H]
    (f : ι → H) (hdense : DenseRange f) (P : H → H) (hP : Continuous P)
    (μ : ι → Measure α) [∀ i, IsProbabilityMeasure (μ i)]
    (E : α → ℝ≥0∞) (hE : Measurable E) (d : ℝ≥0∞)
    (hbridge : ∀ i, (∀ᵐ x ∂μ i, d ≤ E x) ↔ P (f i) = 0) :
    (∀ i n, 0 < n → moment (μ i) (fun x => (E x)⁻¹) n ≤ (d⁻¹)^n) ↔
      ∀ z, P z = 0 := by
  constructor
  · intro h z
    have heq : P = fun _ => 0 := Continuous.ext_on hdense hP continuous_const (by
      rintro _ ⟨i,rfl⟩
      exact (hbridge i).mp ((energy_gap_criterion (μ i) E hE d).mp (h i)))
    exact congrFun heq z
  · intro h i
    exact (energy_gap_criterion (μ i) E hE d).mpr ((hbridge i).mpr (h (f i)))

#print axioms dense_probe_projection_criterion
#print axioms reciprocal_essSup_eq_essInf
#print axioms energy_edge_root
#print axioms energy_edge_ratio
#print axioms uniform_energy_gap
#print axioms moment_logconvex
#print axioms ratio_monotone
#print axioms ratio_limit
#print axioms positive_rpow_root_tendsto_one
#print axioms moment_upper
#print axioms moment_lower
#print axioms essSup_level_positive
#print axioms momentRoot_upper
#print axioms momentRoot_lower
#print axioms spectral_root_limit
#print axioms all_orders_support_iff
#print axioms spectral_energy_edge_limit
#print axioms energy_gap_criterion
end TFT.Spectral
