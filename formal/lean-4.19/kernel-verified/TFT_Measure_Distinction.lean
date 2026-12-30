import Mathlib
open MeasureTheory Filter
open scoped Topology
set_option maxHeartbeats 2000000
set_option linter.unnecessarySeqFocus false
namespace TFT.MeasureDistinction

variable {α : Type*} [MeasurableSpace α]

noncomputable def F (μ : Measure α) (X : α → ℝ) (t : ℝ) : ℝ :=
  ∫ x, 1/(1+t*X x) ∂μ
noncomputable def Q (μ : Measure α) (X : α → ℝ) (t : ℝ) : ℝ := (F μ X t)⁻¹

theorem u_range (t x : ℝ) (ht : 0 ≤ t) (hx : 0 ≤ x) :
    0 < 1/(1+t*x) ∧ 1/(1+t*x) ≤ 1 := by
  have hp : 0 < 1+t*x := by positivity
  exact ⟨div_pos one_pos hp, (div_le_iff₀ hp).2 (by nlinarith [mul_nonneg ht hx])⟩

theorem u_integrable (μ : Measure α) [IsFiniteMeasure μ] (X : α → ℝ)
    (hX : Measurable X) (hx : ∀ᵐ x ∂μ, 0 ≤ X x) (t : ℝ) (ht : 0 ≤ t) :
    Integrable (fun x => 1/(1+t*X x)) μ := by
  apply (integrable_const (1:ℝ)).mono'
  · exact (measurable_const.div (measurable_const.add (measurable_const.mul hX))).aestronglyMeasurable
  · filter_upwards [hx] with x h
    have h := u_range t (X x) ht h
    rw [Real.norm_eq_abs, abs_of_nonneg h.1.le]
    exact h.2

theorem F_zero (μ : Measure α) [IsProbabilityMeasure μ] (X : α → ℝ) : F μ X 0 = 1 := by
  simp [F]

theorem F_range (μ : Measure α) [IsProbabilityMeasure μ] (X : α → ℝ)
    (hX : Measurable X) (hx : ∀ᵐ x ∂μ, 0 ≤ X x) (t : ℝ) (ht : 0 ≤ t) :
    0 < F μ X t ∧ F μ X t ≤ 1 := by
  have hi := u_integrable μ X hX hx t ht
  have hp : ∀ᵐ x ∂μ, 0 < 1/(1+t*X x) := hx.mono fun x h => (u_range t (X x) ht h).1
  have hn : ∀ᵐ x ∂μ, 0 ≤ 1/(1+t*X x) := hp.mono fun _ h => h.le
  have hle : ∀ᵐ x ∂μ, 1/(1+t*X x) ≤ 1 := hx.mono fun x h => (u_range t (X x) ht h).2
  constructor
  · unfold F
    have hnn := integral_nonneg_of_ae hn
    by_contra! h
    have hz := (integral_eq_zero_iff_of_nonneg_ae hn hi).mp (le_antisymm h hnn)
    have hf : ∀ᵐ x ∂μ, False := by
      filter_upwards [hz, hp] with x h1 h2
      exact (ne_of_gt h2) h1
    have hz : μ = 0 := by simpa using hf
    have hm : μ Set.univ = 1 := measure_univ
    simp [hz] at hm
  · unfold F
    simpa using integral_mono_ae hi (integrable_const (1:ℝ)) hle

theorem tangent_identity (u a : ℝ) (hu : u ≤ 1) (ha : a ≤ 1) :
    u/(2-u) - a/(2-a) - 2/(2-a)^2*(u-a) =
      2*(u-a)^2/((2-u)*(2-a)^2) := by
  have h1 : 0 < 2-u := by linarith
  have h2 : 0 < 2-a := by linarith
  field_simp
  <;> ring

theorem transform_identity (t x : ℝ) (ht : 0 ≤ t) (hx : 0 ≤ x) :
    (1/(1+t*x))/(2-1/(1+t*x)) = 1/(1+2*t*x) := by
  have h1 : 0 < 1+t*x := by positivity
  have h2 : 0 < 1+2*t*x := by positivity
  have h3 : 0 < 2-1/(1+t*x) := by linarith [(u_range t x ht hx).2]
  apply (div_eq_div_iff h3.ne' h2.ne').2
  field_simp [h1.ne']
  <;> ring

/-- The original resolvent response has a strictly positive midpoint defect
    for every nonconstant spectrum, not just for finite atomic measures. -/
theorem general_raw_distinction (μ : Measure α) [IsProbabilityMeasure μ] (X : α → ℝ)
    (hX : Measurable X) (hx : ∀ᵐ x ∂μ, 0 ≤ X x) (t : ℝ) (ht : 0 < t)
    (hvar : ¬ ∃ k : ℝ, ∀ᵐ x ∂μ, X x = k) :
    0 < Q μ X t-(Q μ X 0+Q μ X (2*t))/2 := by
  let u := fun x => 1/(1+t*X x)
  let a := F μ X t
  let c := F μ X (2*t)
  have ha : 0 < a := (F_range μ X hX hx t ht.le).1
  have ha1 : a ≤ 1 := (F_range μ X hX hx t ht.le).2
  have hc : 0 < c := (F_range μ X hX hx (2*t) (by positivity)).1
  have hu := u_integrable μ X hX hx t ht.le
  change Integrable u μ at hu
  have hv := u_integrable μ X hX hx (2*t) (by positivity)
  let r := fun x => 1/(1+(2*t)*X x)-a/(2-a)-2/(2-a)^2*(u x-a)
  have hr : Integrable r μ := (hv.sub (integrable_const _)).sub
    ((hu.sub (integrable_const _)).const_mul _)
  have hpos : ∀ᵐ x ∂μ, 0 ≤ r x := by
    filter_upwards [hx] with x h
    have hu1 : u x ≤ 1 := (u_range t (X x) ht.le h).2
    have hp : 0 < 2-u x := by linarith
    have hpa : 0 < 2-a := by linarith
    have hh := tangent_identity (u x) a hu1 ha1
    rw [show u x/(2-u x) = 1/(1+2*t*X x) from transform_identity t (X x) ht.le h] at hh
    change 0 ≤ 1/(1+2*t*X x)-a/(2-a)-2/(2-a)^2*(u x-a)
    rw [hh]
    positivity
  have hstrict : 0 < ∫ x, r x ∂μ := by
    have hn := integral_nonneg_of_ae hpos
    by_contra! h
    have hzero := (integral_eq_zero_iff_of_nonneg_ae hpos hr).mp (le_antisymm h hn)
    have hconst : ∀ᵐ x ∂μ, X x = (1/a-1)/t := by
      filter_upwards [hzero, hx] with x hz h
      have hu1 : u x ≤ 1 := (u_range t (X x) ht.le h).2
      have hp : 0 < 2-u x := by linarith
      have hpa : 0 < 2-a := by linarith
      have he := tangent_identity (u x) a hu1 ha1
      rw [show u x/(2-u x) = 1/(1+2*t*X x) from transform_identity t (X x) ht.le h] at he
      change 1/(1+2*t*X x)-a/(2-a)-2/(2-a)^2*(u x-a) = 0 at hz
      rw [hz] at he
      have hsq : (u x-a)^2 = 0 := by
        have hnum := (div_eq_zero_iff.mp he.symm).resolve_right (by positivity)
        nlinarith
      have hea : u x = a := by nlinarith [sq_nonneg (u x-a)]
      have hd : 0 < 1+t*X x := by positivity
      change 1/(1+t*X x) = a at hea
      have hax := (div_eq_iff hd.ne').mp hea
      apply (eq_div_iff ht.ne').2
      apply (eq_sub_iff_add_eq).2
      apply (eq_div_iff ha.ne').2
      nlinarith
    exact hvar ⟨_, hconst⟩
  have heq : (∫ x, r x ∂μ) = c-a/(2-a) := by
    calc
      _ = (∫ x, 1/(1+2*t*X x)-a/(2-a) ∂μ) -
          (∫ x, 2/(2-a)^2*(u x-a) ∂μ) :=
        integral_sub (hv.sub (integrable_const _)) ((hu.sub (integrable_const _)).const_mul _)
      _ = ((∫ x, 1/(1+2*t*X x) ∂μ) - (∫ _ : α, a/(2-a) ∂μ)) -
          2/(2-a)^2*((∫ x, u x ∂μ)-(∫ _ : α, a ∂μ)) := by
        congr 1
        · exact integral_sub hv (integrable_const _)
        · rw [integral_const_mul]
          congr 1
          exact integral_sub hu (integrable_const _)
      _ = _ := by
        simp only [integral_const, measureReal_univ_eq_one, one_smul]
        change c-a/(2-a)-2/(2-a)^2*(a-a)=c-a/(2-a)
        ring
  rw [heq] at hstrict
  have hmul := (div_lt_iff₀ (show 0 < 2-a by linarith)).mp (sub_pos.mp hstrict)
  unfold Q
  rw [F_zero, inv_one]
  change 0 < a⁻¹-(1+c⁻¹)/2
  rw [show a⁻¹-(1+c⁻¹)/2 = ((2-a)*c-a)/(2*a*c) by field_simp <;> ring]
  exact div_pos (by linarith) (by positivity)

/-- Exact minimax value for three equally spaced response samples. -/
theorem midpoint_minimax_exact (q0 q1 q2 t : ℝ) (ht : 0 < t)
    (hd : 0 ≤ q1-(q0+q2)/2) :
    let D := q1-(q0+q2)/2
    (∀ A B M : ℝ, |q0-A| ≤ M → |q1-(A+B*t)| ≤ M →
      |q2-(A+B*(2*t))| ≤ M → D/2 ≤ M) ∧
    (∃ A B : ℝ, |q0-A| = D/2 ∧ |q1-(A+B*t)| = D/2 ∧
      |q2-(A+B*(2*t))| = D/2) := by
  dsimp only
  constructor
  · intro A B M h0 h1 h2
    have h0' := (abs_le.mp h0).1
    have h1' := (abs_le.mp h1).2
    have h2' := (abs_le.mp h2).1
    linarith
  · let D := q1-(q0+q2)/2
    let A := q0+D/2
    let B := (q2-q0)/(2*t)
    have h0 : q0-A = -D/2 := by dsimp [A]; ring
    have h1 : q1-(A+B*t) = D/2 := by dsimp [A,B,D]; field_simp; ring
    have h2 : q2-(A+B*(2*t)) = -D/2 := by dsimp [A,B,D]; field_simp; ring
    refine ⟨A,B,?_,?_,?_⟩
    · rw [h0, abs_of_nonpos (by linarith [show 0 ≤ D from hd])]
      ring
    · rw [h1, abs_of_nonneg (by linarith [show 0 ≤ D from hd])]
    · rw [h2, abs_of_nonpos (by linarith [show 0 ≤ D from hd])]
      ring

/-- A constant spectrum is exactly affine, completing the zero-defect characterization. -/
theorem constant_response (μ : Measure α) [IsProbabilityMeasure μ] (X : α → ℝ)
    (k t : ℝ) (hconst : ∀ᵐ x ∂μ, X x = k) :
    Q μ X t = 1+t*k := by
  have he : F μ X t = 1/(1+t*k) := by
    unfold F
    calc
      _ = ∫ _ : α, 1/(1+t*k) ∂μ := integral_congr_ae
        (hconst.mono fun x hx => by rw [hx])
      _ = _ := by simp
  unfold Q
  rw [he, inv_div, div_one]

theorem raw_zero_defect_iff (μ : Measure α) [IsProbabilityMeasure μ] (X : α → ℝ)
    (hX : Measurable X) (hx : ∀ᵐ x ∂μ, 0 ≤ X x) (t : ℝ) (ht : 0 < t) :
    Q μ X t-(Q μ X 0+Q μ X (2*t))/2 = 0 ↔
      ∃ k : ℝ, ∀ᵐ x ∂μ, X x = k := by
  constructor
  · intro hd
    by_contra hn
    have hp := general_raw_distinction μ X hX hx t ht hn
    linarith
  · rintro ⟨k,hk⟩
    rw [constant_response μ X k t hk, constant_response μ X k 0 hk,
      constant_response μ X k (2*t) hk]
    ring

theorem general_raw_minimax (μ : Measure α) [IsProbabilityMeasure μ] (X : α → ℝ)
    (hX : Measurable X) (hx : ∀ᵐ x ∂μ, 0 ≤ X x) (t : ℝ) (ht : 0 < t)
    (hvar : ¬ ∃ k : ℝ, ∀ᵐ x ∂μ, X x = k) :
    let D := Q μ X t-(Q μ X 0+Q μ X (2*t))/2
    0 < D/2 ∧
    (∀ A B M : ℝ, |Q μ X 0-A| ≤ M → |Q μ X t-(A+B*t)| ≤ M →
      |Q μ X (2*t)-(A+B*(2*t))| ≤ M → D/2 ≤ M) ∧
    (∃ A B : ℝ, |Q μ X 0-A| = D/2 ∧ |Q μ X t-(A+B*t)| = D/2 ∧
      |Q μ X (2*t)-(A+B*(2*t))| = D/2) := by
  have hd := general_raw_distinction μ X hX hx t ht hvar
  exact ⟨half_pos hd, midpoint_minimax_exact _ _ _ t ht hd.le⟩

#print axioms constant_response
#print axioms raw_zero_defect_iff
#print axioms general_raw_minimax
/-- Positive slope and intercept: the minimax chord is itself a physical
    positive-coefficient one-pole affine response. -/
theorem positive_affine_minimax (μ : Measure α) [IsProbabilityMeasure μ] (X : α → ℝ)
    (hX : Measurable X) (hx : ∀ᵐ x ∂μ, 0 ≤ X x) (t : ℝ) (ht : 0 < t)
    (hvar : ¬ ∃ k : ℝ, ∀ᵐ x ∂μ, X x = k) :
    let D := Q μ X t-(Q μ X 0+Q μ X (2*t))/2
    ∃ A B : ℝ, 0 < A ∧ 0 < B ∧ |Q μ X 0-A| = D/2 ∧
      |Q μ X t-(A+B*t)| = D/2 ∧ |Q μ X (2*t)-(A+B*(2*t))| = D/2 := by
  dsimp only
  let q0 := Q μ X 0
  let q1 := Q μ X t
  let q2 := Q μ X (2*t)
  let D := q1-(q0+q2)/2
  have hd : 0 < D := general_raw_distinction μ X hX hx t ht hvar
  have hq0 : q0 = 1 := by simp [q0,Q,F_zero]
  have hf : 0 < F μ X (2*t) := (F_range μ X hX hx (2*t) (by positivity)).1
  have hlt : F μ X (2*t) < 1 := by
    have hu := u_integrable μ X hX hx (2*t) (by positivity)
    have hle : ∀ᵐ x ∂μ, 1/(1+2*t*X x) ≤ 1 :=
      hx.mono fun x h => (u_range (2*t) (X x) (by positivity) h).2
    have hn := (F_range μ X hX hx (2*t) (by positivity)).2
    by_contra! h
    have he : F μ X (2*t) = 1 := le_antisymm hn h
    have he' : (∫ x, 1/(1+2*t*X x) ∂μ) = (∫ _ : α, (1:ℝ) ∂μ) := by simpa [F] using he
    have hae := (integral_eq_iff_of_ae_le hu (integrable_const (1:ℝ)) hle).mp he'
    apply hvar
    refine ⟨0, ?_⟩
    filter_upwards [hae, hx] with x hh hxx
    have hp : 0 < 1+2*t*X x := by positivity
    have hh' := (div_eq_iff hp.ne').mp hh
    have hm : (2*t)*X x = 0 := by linarith
    exact (mul_eq_zero.mp hm).resolve_left (by positivity)
  have hq2 : q0 < q2 := by
    rw [hq0]
    change 1 < (F μ X (2*t))⁻¹
    simpa [one_div] using (one_div_lt_one_div_of_lt hf hlt)
  let A := q0 + D/2
  let B := (q2-q0)/(2*t)
  have ha : 0 < A := add_pos (by rw [hq0]; norm_num) (half_pos hd)
  have hb : 0 < B := div_pos (sub_pos.mpr hq2) (by positivity)
  have he0 : q0-A = -D/2 := by dsimp [A]; ring
  have he1 : q1-(A+B*t) = D/2 := by dsimp [A,B,D]; field_simp; ring
  have he2 : q2-(A+B*(2*t)) = -D/2 := by dsimp [A,B,D]; field_simp; ring
  change ∃ A B : ℝ, 0 < A ∧ 0 < B ∧ |q0-A| = D/2 ∧ |q1-(A+B*t)| = D/2 ∧ |q2-(A+B*(2*t))| = D/2
  refine ⟨A,B,ha,hb,?_,?_,?_⟩
  · rw [he0, abs_of_nonpos (div_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr hd.le) (by norm_num))]
    ring
  · rw [he1, abs_of_nonneg (by positivity)]
  · rw [he2, abs_of_nonpos (div_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr hd.le) (by norm_num))]
    ring

#print axioms positive_affine_minimax
noncomputable def phi (t x : ℝ) := 1/((1+t*x)*(1+2*t*x))
noncomputable def slope (t b : ℝ) := -(3*t+4*t^2*b)/((1+t*b)^2*(1+2*t*b)^2)

theorem phi_tangent_remainder (t b x : ℝ) (ht : 0 ≤ t) (hb : 0 ≤ b) (hx : 0 ≤ x) :
    phi t x-phi t b-slope t b*(x-b) =
      t^2*(x-b)^2*(4*b^2*t^2+8*b*t^2*x+12*b*t+6*t*x+7)/
      ((1+t*b)^2*(1+2*t*b)^2*(1+t*x)*(1+2*t*x)) := by
  have h1 : 0 < 1+t*b := by positivity
  have h2 : 0 < 1+2*t*b := by positivity
  have h3 : 0 < 1+t*x := by positivity
  have h4 : 0 < 1+2*t*x := by positivity
  unfold phi slope
  field_simp
  <;> ring

theorem phi_tangent_lower (t b x : ℝ) (ht : 0 ≤ t) (hb : 0 ≤ b) (hx : 0 ≤ x) :
    phi t b+slope t b*(x-b) ≤ phi t x := by
  have h := phi_tangent_remainder t b x ht hb hx
  have hn : 0 ≤ t^2*(x-b)^2*(4*b^2*t^2+8*b*t^2*x+12*b*t+6*t*x+7)/
      ((1+t*b)^2*(1+2*t*b)^2*(1+t*x)*(1+2*t*x)) := by positivity
  linarith

theorem phi_tangent_strict (t b x : ℝ) (ht : 0 < t) (hb : 0 ≤ b) (hx : 0 ≤ x)
    (hne : x ≠ b) : phi t b+slope t b*(x-b) < phi t x := by
  have h := phi_tangent_remainder t b x ht.le hb hx
  have hs : 0 < (x-b)^2 := sq_pos_of_ne_zero (sub_ne_zero.mpr hne)
  have hn : 0 < t^2*(x-b)^2*(4*b^2*t^2+8*b*t^2*x+12*b*t+6*t*x+7)/
      ((1+t*b)^2*(1+2*t*b)^2*(1+t*x)*(1+2*t*x)) := by positivity
  linarith

theorem phi_integrable (μ : Measure α) [IsFiniteMeasure μ] (X : α → ℝ)
    (hX : Measurable X) (hx : ∀ᵐ x ∂μ, 0 ≤ X x) (t : ℝ) (ht : 0 ≤ t) :
    Integrable (fun x => phi t (X x)) μ := by
  apply (integrable_const (1:ℝ)).mono'
  · unfold phi
    exact (measurable_const.div ((measurable_const.add (measurable_const.mul hX)).mul
      (measurable_const.add (measurable_const.mul hX)))).aestronglyMeasurable
  · filter_upwards [hx] with x h
    have h1 : 0 < 1+t*X x := by positivity
    have h2 : 0 < 1+2*t*X x := by positivity
    have hp : 0 < phi t (X x) := by unfold phi; positivity
    rw [Real.norm_eq_abs, abs_of_nonneg hp.le]
    unfold phi
    apply (div_le_iff₀ (mul_pos h1 h2)).2
    have ha : 1 ≤ 1+t*X x := by nlinarith [mul_nonneg ht h]
    have hb : 1 ≤ 1+2*t*X x := by nlinarith [mul_nonneg ht h]
    nlinarith [mul_le_mul ha hb (by norm_num : 0 ≤ (1:ℝ)) h1.le]

/-- Jensen's bound for a general positive reduced spectral measure. -/
theorem measure_phi_bound (μ : Measure α) [IsProbabilityMeasure μ] (X : α → ℝ)
    (hX : Measurable X) (hi : Integrable X μ) (hx : ∀ᵐ x ∂μ, 0 ≤ X x)
    (t : ℝ) (ht : 0 ≤ t) :
    phi t (∫ x, X x ∂μ) ≤ ∫ x, phi t (X x) ∂μ := by
  let b := ∫ x, X x ∂μ
  have hb : 0 ≤ b := integral_nonneg_of_ae hx
  have hT : Integrable (fun x => phi t b+slope t b*(X x-b)) μ :=
    (integrable_const _).add ((hi.sub (integrable_const _)).const_mul _)
  have he : (∫ x, phi t b+slope t b*(X x-b) ∂μ) = phi t b := by
    calc
      _ = (∫ _ : α, phi t b ∂μ)+(∫ x, slope t b*(X x-b) ∂μ) :=
        integral_add (integrable_const _) ((hi.sub (integrable_const _)).const_mul _)
      _ = _ := by
        rw [integral_const_mul, integral_sub hi (integrable_const _)]
        simp only [integral_const, measureReal_univ_eq_one, one_smul]
        change phi t b+slope t b*(b-b)=phi t b
        ring
  change phi t b ≤ _
  rw [← he]
  exact integral_mono_ae hT (phi_integrable μ X hX hx t ht)
    (hx.mono fun x h => phi_tangent_lower t b (X x) ht hb h)

noncomputable def reducedQ (μ : Measure α) (X : α → ℝ) (v t : ℝ) :=
  1+t-t^2*v*F μ X t

theorem reduced_kernel_identity (t x : ℝ) (ht : 0 ≤ t) (hx : 0 ≤ x) :
    2/(1+2*t*x)-1/(1+t*x) = phi t x := by
  have h1 : 0 < 1+t*x := by positivity
  have h2 : 0 < 1+2*t*x := by positivity
  unfold phi
  field_simp
  <;> ring

theorem reduced_measure_defect (μ : Measure α) [IsProbabilityMeasure μ] (X : α → ℝ)
    (hX : Measurable X) (hx : ∀ᵐ x ∂μ, 0 ≤ X x) (v t : ℝ) (ht : 0 ≤ t) :
    reducedQ μ X v t-(reducedQ μ X v 0+reducedQ μ X v (2*t))/2 =
      t^2*v*(∫ x, phi t (X x) ∂μ) := by
  have hi1 := u_integrable μ X hX hx t ht
  have hi2 := u_integrable μ X hX hx (2*t) (by positivity)
  have he : (∫ x, phi t (X x) ∂μ) = 2*F μ X (2*t)-F μ X t := by
    calc
      _ = ∫ x, 2/(1+2*t*X x)-1/(1+t*X x) ∂μ :=
        integral_congr_ae (hx.mono fun x h => (reduced_kernel_identity t (X x) ht h).symm)
      _ = (∫ x, 2*(1/(1+2*t*X x)) ∂μ)-(∫ x, 1/(1+t*X x) ∂μ) := by
        simp_rw [show ∀ x : α, 2/(1+2*t*X x) = 2*(1/(1+2*t*X x)) from fun x => by ring]
        exact integral_sub (hi2.const_mul 2) hi1
      _ = _ := by rw [integral_const_mul]; rfl
  rw [he]
  unfold reducedQ
  ring

/-- Sharp three-sample affine obstruction for every reduced positive measure. -/
theorem reduced_measure_irreducible (μ : Measure α) [IsProbabilityMeasure μ] (X : α → ℝ)
    (hX : Measurable X) (hi : Integrable X μ) (hx : ∀ᵐ x ∂μ, 0 ≤ X x)
    (v t A B M : ℝ) (hv : 0 ≤ v) (ht : 0 < t)
    (h0 : |reducedQ μ X v 0-A| ≤ M)
    (h1 : |reducedQ μ X v t-(A+B*t)| ≤ M)
    (h2 : |reducedQ μ X v (2*t)-(A+B*(2*t))| ≤ M) :
    t^2*v*phi t (∫ x, X x ∂μ)/2 ≤ M := by
  have hb := measure_phi_bound μ X hX hi hx t ht.le
  have hd := reduced_measure_defect μ X hX hx v t ht.le
  have hmul := mul_le_mul_of_nonneg_left hb (show 0 ≤ t^2*v by positivity)
  have h0' := (abs_le.mp h0).1
  have h1' := (abs_le.mp h1).2
  have h2' := (abs_le.mp h2).1
  linarith

/-- The exact interface still needed for the sharp moment bound of the raw
    response: a positive reduced measure and its first moment. Only three
    response identities are needed. The representation is a hypothesis here. -/
theorem sharp_raw_from_reduced {β : Type*} [MeasurableSpace β]
    (μ : Measure α) (X : α → ℝ) (ν : Measure β) [IsProbabilityMeasure ν]
    (Y : β → ℝ) (hY : Measurable Y) (hi : Integrable Y ν)
    (hy : ∀ᵐ y ∂ν, 0 ≤ Y y) (v b t A B M : ℝ) (hv : 0 ≤ v) (ht : 0 < t)
    (hmean : (∫ y, Y y ∂ν) = b)
    (hr0 : Q μ X 0 = reducedQ ν Y v 0)
    (hr1 : Q μ X t = reducedQ ν Y v t)
    (hr2 : Q μ X (2*t) = reducedQ ν Y v (2*t))
    (h0 : |Q μ X 0-A| ≤ M)
    (h1 : |Q μ X t-(A+B*t)| ≤ M)
    (h2 : |Q μ X (2*t)-(A+B*(2*t))| ≤ M) :
    t^2*v*phi t b/2 ≤ M := by
  rw [hr0] at h0
  rw [hr1] at h1
  rw [hr2] at h2
  have h := reduced_measure_irreducible ν Y hY hi hy v t A B M hv ht h0 h1 h2
  rwa [hmean] at h

#print axioms sharp_raw_from_reduced
#print axioms phi_tangent_remainder
#print axioms phi_tangent_lower
#print axioms phi_tangent_strict
#print axioms phi_integrable
#print axioms measure_phi_bound
#print axioms reduced_kernel_identity
#print axioms reduced_measure_defect
#print axioms reduced_measure_irreducible
#print axioms u_range
#print axioms u_integrable
#print axioms F_zero
#print axioms F_range
#print axioms tangent_identity
#print axioms transform_identity
#print axioms general_raw_distinction
#print axioms midpoint_minimax_exact
end TFT.MeasureDistinction
