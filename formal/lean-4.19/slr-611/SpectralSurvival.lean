import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Finite positive spectral measures. All physical and uniform hypotheses remain explicit.
No custom axioms; no asserted electronic limit. -/
open scoped BigOperators
namespace TFT.SLR611
noncomputable section

def filter (L E : ℝ) : ℝ := L^2 / (E^2 + L^2)

theorem filter_nonneg (L E : ℝ) : 0 ≤ filter L E := by
  unfold filter
  positivity

theorem filter_le_one (L E : ℝ) (hL : 0 < L) : filter L E ≤ 1 := by
  have h : 0 < E^2 + L^2 := by positivity
  unfold filter
  apply (div_le_iff₀ h).2
  nlinarith [sq_nonneg E]

theorem filter_third_pointwise (L E : ℝ) (hL : 0 < L) :
    E^2 * filter L E ^ 2 ≤ L^2 / 4 := by
  have hd : 0 < E^2 + L^2 := by positivity
  have hd2 : 0 < (E^2 + L^2)^2 := by positivity
  unfold filter
  rw [div_pow, ← mul_div_assoc]
  apply (div_le_iff₀ hd2).2
  have h := mul_nonneg (sq_nonneg L) (sq_nonneg (E^2-L^2))
  nlinarith only [h]

theorem filter_error_pointwise (L E : ℝ) (hL : 0 < L) :
    1 - filter L E ^ 2 ≤ 2 * E^2 / L^2 := by
  have hl : 0 < L^2 := by positivity
  have hd : 0 < (E^2+L^2)^2 := by positivity
  unfold filter
  rw [div_pow]
  have heq : 1-(L^2)^2/(E^2+L^2)^2 =
      ((E^2+L^2)^2-(L^2)^2)/(E^2+L^2)^2 := by
    field_simp [hd.ne'] <;> ring
  rw [heq]
  apply (div_le_div_iff₀ hd hl).2
  nlinarith only [mul_nonneg (show 0 ≤ E^4 by positivity) (show 0 ≤ 2*E^2+3*L^2 by positivity)]

theorem filter_monotone_nonneg (L E R : ℝ) (hL : 0 < L)
    (hE : 0 ≤ E) (hER : E ≤ R) : filter L R ≤ filter L E := by
  have hd : 0 < E^2 + L^2 := by positivity
  have hd' : 0 < R^2 + L^2 := by positivity
  unfold filter
  apply (div_le_div_iff₀ hd' hd).2
  have hs : E^2 ≤ R^2 := by nlinarith [mul_nonneg (sub_nonneg.mpr hER) (show 0 ≤ R+E by linarith)]
  exact mul_le_mul_of_nonneg_left (by linarith) (sq_nonneg L)

theorem response_kernel_error (L E z : ℝ) (hL : 0 < L) (hE : 0 < E) :
    2*E*(1-filter L E^2)/(E^2+z^2) ≤ 4*E/L^2 := by
  have hd : 0 < E^2+z^2 := by positivity
  have hl : 0 < L^2 := by positivity
  apply (div_le_div_iff₀ hd hl).2
  have h := filter_error_pointwise L E hL
  have h' := (le_div_iff₀ hl).1 h
  have hm := mul_le_mul_of_nonneg_left h' (show 0 ≤ 2*E by positivity)
  nlinarith only [hm, mul_nonneg (show 0 ≤ 4*E by positivity) (sq_nonneg z)]

variable {ι : Type*} [DecidableEq ι]
def mass (s : Finset ι) (w : ι → ℝ) : ℝ := ∑ i ∈ s, w i
def first (s : Finset ι) (w E : ι → ℝ) : ℝ := ∑ i ∈ s, w i * E i
def inverse (s : Finset ι) (w E : ι → ℝ) : ℝ := ∑ i ∈ s, w i / E i

theorem finite_cs (s : Finset ι) (w E : ι → ℝ)
    (hw : ∀ i, 0 ≤ w i) (he : ∀ i, 0 < E i) :
    mass s w ^ 2 ≤ inverse s w E * first s w E := by
  unfold mass inverse first
  apply Finset.sum_sq_le_sum_mul_sum_of_sq_eq_mul
  · intro i hi
    exact div_nonneg (hw i) (he i).le
  · intro i hi
    exact mul_nonneg (hw i) (he i).le
  · intro i hi
    field_simp [(he i).ne']
    <;> ring

theorem finite_filtered_third (s : Finset ι) (w E : ι → ℝ) (L : ℝ)
    (hw : ∀ i, 0 ≤ w i) (he : ∀ i, 0 < E i) (hL : 0 < L) :
    (∑ i ∈ s, w i * E i * (E i ^ 2 * filter L (E i)^2)) ≤
       L^2/4 * first s w E := by
  unfold first
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  calc
    _ ≤ w i * E i * (L^2/4) :=
      mul_le_mul_of_nonneg_left (filter_third_pointwise L (E i) hL)
        (mul_nonneg (hw i) (he i).le)
    _ = _ := by ring

theorem finite_filtered_first (s : Finset ι) (w E : ι → ℝ) (L R : ℝ)
    (hw : ∀ i, 0 ≤ w i) (he : ∀ i, 0 < E i) (hL : 0 < L) :
    filter L R ^2 * first (s.filter (fun i => E i ≤ R)) w E ≤
      ∑ i ∈ s, w i*E i * filter L (E i)^2 := by
  classical
  unfold first
  rw [Finset.mul_sum]
  calc
    _ ≤ ∑ i ∈ s.filter (fun i => E i ≤ R), w i*E i*filter L (E i)^2 := by
      apply Finset.sum_le_sum
      intro i hi
      have hm := filter_monotone_nonneg L (E i) R hL (he i).le (Finset.mem_filter.1 hi).2
      have hp := pow_le_pow_left₀ (filter_nonneg L R) hm 2
      calc
        _ = w i*E i*filter L R^2 := by ring
        _ ≤ _ := mul_le_mul_of_nonneg_left hp (mul_nonneg (hw i) (he i).le)
    _ ≤ _ := Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _)
      (fun i _ _ => mul_nonneg (mul_nonneg (hw i) (he i).le) (sq_nonneg _))

theorem fractional_overlap_from_cs (M0 F G Mm : ℝ) (hm0 : 0 < M0)
    (hf : 0 ≤ F) (hg : 0 ≤ G) (hcs : M0^2 ≤ F*G)
    (hcs2 : G^2 ≤ M0*Mm) : M0^3 ≤ F^2*Mm := by
  have h1 := pow_le_pow_left₀ (sq_nonneg M0) hcs 2
  have h2 := mul_le_mul_of_nonneg_left hcs2 (sq_nonneg F)
  have h3 : M0^3*M0 ≤ (F^2*Mm)*M0 := by nlinarith only [h1,h2]
  exact le_of_mul_le_mul_right h3 hm0

theorem finite_response_error (s : Finset ι) (w E : ι → ℝ) (L z : ℝ)
    (hw : ∀ i, 0 ≤ w i) (he : ∀ i, 0 < E i) (hL : 0 < L) :
    (∑ i ∈ s, w i * (2*E i*(1-filter L (E i)^2)/(E i^2+z^2))) ≤
      (4/L^2) * first s w E := by
  unfold first
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  calc
    _ ≤ w i * (4*E i/L^2) :=
      mul_le_mul_of_nonneg_left (response_kernel_error L (E i) z hL (he i)) (hw i)
    _ = _ := by ring

theorem finite_tail_mass (s : Finset ι) (w E : ι → ℝ) (R : ℝ)
    (hw : ∀ i, 0 ≤ w i) (he : ∀ i, 0 < E i) (hR : 0 < R) :
    mass (s.filter (fun i => R < E i)) w ≤ first s w E / R := by
  classical
  unfold mass first
  apply (le_div_iff₀ hR).2
  rw [Finset.sum_mul]
  calc
    _ ≤ ∑ i ∈ s.filter (fun i => R < E i), w i * E i := by
      apply Finset.sum_le_sum
      intro i hi
      exact mul_le_mul_of_nonneg_left (Finset.mem_filter.1 hi).2.le (hw i)
    _ ≤ _ := Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _) (fun i _ _ => mul_nonneg (hw i) (he i).le)

theorem finite_low_mass (s : Finset ι) (w E : ι → ℝ) (R : ℝ)
    (hw : ∀ i, 0 ≤ w i) (he : ∀ i, 0 < E i) (hR : 0 < R) :
    max 0 (mass s w - first s w E / R) ≤ mass (s.filter (fun i => E i ≤ R)) w := by
  classical
  have hsplit : mass (s.filter (fun i => E i ≤ R)) w +
      mass (s.filter (fun i => R < E i)) w = mass s w := by
    unfold mass
    simpa only [not_le] using s.sum_filter_add_sum_filter_not (fun i => E i ≤ R) w
  have htail := finite_tail_mass s w E R hw he hR
  apply max_le
  · exact Finset.sum_nonneg (fun i _ => hw i)
  · linarith

theorem finite_direct_survival (s : Finset ι) (w E : ι → ℝ) (R : ℝ)
    (hw : ∀ i, 0 ≤ w i) (he : ∀ i, 0 < E i) (hR : 0 < R) :
    (max 0 (mass s w - first s w E/R))^2 ≤
      inverse s w E * first (s.filter (fun i => E i ≤ R)) w E := by
  classical
  let lo := s.filter (fun i => E i ≤ R)
  have hmass := finite_low_mass s w E R hw he hR
  have hcs := finite_cs lo w E hw he
  have hminv : inverse lo w E ≤ inverse s w E := by
    unfold inverse lo
    exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _) (fun i _ _ => div_nonneg (hw i) (he i).le)
  have hfirst : 0 ≤ first lo w E := Finset.sum_nonneg (fun i _ => mul_nonneg (hw i) (he i).le)
  calc
    _ ≤ mass lo w ^ 2 := by
      exact pow_le_pow_left₀ (le_max_left _ _) hmass 2
    _ ≤ inverse lo w E * first lo w E := hcs
    _ ≤ _ := mul_le_mul_of_nonneg_right hminv hfirst

theorem finite_probability_survival (s : Finset ι) (w E : ι → ℝ) (R : ℝ)
    (hw : ∀ i, 0 ≤ w i) (he : ∀ i, 0 < E i) (hR : 0 < R)
    (hm1 : 0 < first s w E) (hmi : 0 < inverse s w E) :
    (max 0 (mass s w - first s w E/R))^2 / (inverse s w E * first s w E)
      ≤ first (s.filter (fun i => E i ≤ R)) w E / first s w E := by
  apply (div_le_div_iff₀ (mul_pos hmi hm1) hm1).2
  have h := finite_direct_survival s w E R hw he hR
  calc
    _ ≤ (inverse s w E * first (s.filter (fun i => E i ≤ R)) w E)*first s w E :=
      mul_le_mul_of_nonneg_right h hm1.le
    _ = _ := by ring

theorem direct_cutoff (M0 M1 Mm El S p : ℝ)
    (hm0 : 0 < M0) (hm1 : 0 < M1) (hmm : 0 < Mm) (he : 0 < El) (hs : 0 < S)
    (hmean : M1 / M0 ≤ El) (hcoh : S ≤ M0^2/(Mm*M1))
    (hp : (max 0 (M0-M1/(2*El)))^2/(Mm*M1) ≤ p) :
    0 < S/4 ∧ S/4 ≤ p := by
  have hb := (div_le_iff₀ hm0).1 hmean
  have ht : M1/(2*El) ≤ M0/2 := by
    apply (div_le_iff₀ (by positivity : 0 < 2*El)).2
    nlinarith only [hb]
  have hh : M0/2 ≤ max 0 (M0-M1/(2*El)) := by
    exact le_trans (by linarith) (le_max_right _ _)
  have hsq := pow_le_pow_left₀ (by positivity : 0 ≤ M0/2) hh 2
  have hc := (le_div_iff₀ (mul_pos hmm hm1)).1 hcoh
  have hpp := (div_le_iff₀ (mul_pos hmm hm1)).1 hp
  refine ⟨by positivity, (div_le_iff₀ (by norm_num : 0 < (4:ℝ))).2 ?_⟩
  have hres : S/4*(Mm*M1) ≤ p*(Mm*M1) := by nlinarith only [hc, hsq, hpp]
  have := le_of_mul_le_mul_right hres (mul_pos hmm hm1)
  linarith

/-- The positive-frequency kernel is decreasing with positive excitation energy. -/
theorem resolvent_kernel_monotone (E R z : ℝ) (hE : 0 ≤ E) (hER : E ≤ R)
    (hz : 0 < z) : 1/(R^2+z^2) ≤ 1/(E^2+z^2) := by
  have h1 : 0 < R^2+z^2 := by positivity
  have h2 : 0 < E^2+z^2 := by positivity
  apply (div_le_div_iff₀ h1 h2).2
  nlinarith only [mul_nonneg (sub_nonneg.mpr hER) (show 0 ≤ R+E by linarith)]

/-- Lower resolvent bound by the energy-weighted mass in a finite window. -/
theorem finite_resolvent_lower (s : Finset ι) (w E : ι → ℝ) (R z : ℝ)
    (hw : ∀ i, 0 ≤ w i) (he : ∀ i, 0 < E i) (hz : 0 < z) :
    first (s.filter (fun i => E i ≤ R)) w E / (R^2+z^2) ≤
      ∑ i ∈ s, w i*E i/(E i^2+z^2) := by
  unfold first
  simp only [div_eq_mul_inv, Finset.sum_mul]
  calc
    _ ≤ ∑ i ∈ s.filter (fun i => E i ≤ R), w i*E i/(E i^2+z^2) := by
      apply Finset.sum_le_sum
      intro i hi
      have hm := resolvent_kernel_monotone (E i) R z (he i).le (Finset.mem_filter.1 hi).2 hz
      simpa only [div_eq_mul_inv, one_mul] using
        mul_le_mul_of_nonneg_left hm (mul_nonneg (hw i) (he i).le)
    _ ≤ _ := Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _)
      (fun i _ _ => div_nonneg (mul_nonneg (hw i) (he i).le) (by positivity))

/-- Upper resolvent bound with the full low and high energy sums separated. -/
theorem finite_resolvent_upper (s : Finset ι) (w E : ι → ℝ) (R z : ℝ)
    (hw : ∀ i, 0 ≤ w i) (he : ∀ i, 0 < E i) (hR : 0 ≤ R) (hz : 0 < z) :
    (∑ i ∈ s, w i*E i/(E i^2+z^2)) ≤
      first (s.filter (fun i => E i ≤ R)) w E / z^2 +
      first (s.filter (fun i => R < E i)) w E / (R^2+z^2) := by
  classical
  have hsplit : (∑ i ∈ s.filter (fun i => E i ≤ R), w i*E i/(E i^2+z^2)) +
      (∑ i ∈ s.filter (fun i => R < E i), w i*E i/(E i^2+z^2)) =
      ∑ i ∈ s, w i*E i/(E i^2+z^2) := by
    simpa only [not_le] using s.sum_filter_add_sum_filter_not (fun i => E i ≤ R)
      (fun i => w i*E i/(E i^2+z^2))
  rw [← hsplit]
  unfold first
  simp only [div_eq_mul_inv, Finset.sum_mul]
  apply add_le_add
  · apply Finset.sum_le_sum
    intro i hi
    have hm := resolvent_kernel_monotone 0 (E i) z (le_refl 0) (he i).le hz
    simp only [zero_pow (by decide : 2 ≠ 0), zero_add] at hm
    simpa only [div_eq_mul_inv, one_mul] using
      mul_le_mul_of_nonneg_left hm (mul_nonneg (hw i) (he i).le)
  · apply Finset.sum_le_sum
    intro i hi
    have hm := resolvent_kernel_monotone R (E i) z hR (Finset.mem_filter.1 hi).2.le hz
    simpa only [div_eq_mul_inv, one_mul] using
      mul_le_mul_of_nonneg_left hm (mul_nonneg (hw i) (he i).le)

/-- Scalar survival implication from a normalized resolvent upper bound. -/
theorem resolvent_survival (p T z R δ : ℝ) (hp : 0 ≤ p) (hp1 : p ≤ 1)
    (hz : 0 < z) (hδ : 0 < δ)
    (hT : δ ≤ T) (hupper : T ≤ p/z^2+(1-p)/(R^2+z^2))
    (hcut : 1/(R^2+z^2) ≤ δ/2) : 0 < z^2*δ/2 ∧ z^2*δ/2 ≤ p := by
  have h0 : 0 ≤ 1/(R^2+z^2) := by positivity
  have htail : (1-p)/(R^2+z^2) ≤ δ/2 := by
    calc
      _ = (1-p)*(1/(R^2+z^2)) := by ring
      _ ≤ 1*(1/(R^2+z^2)) := mul_le_mul_of_nonneg_right (by linarith) h0
      _ ≤ δ/2 := by simpa using hcut
  have hb : δ/2 ≤ p/z^2 := by linarith
  have hres := (le_div_iff₀ (by positivity : 0 < z^2)).1 hb
  exact ⟨by positivity, by nlinarith only [hres]⟩

theorem reference_phase_density (chi D k hbar omega : ℝ)
    (hc : 0 < chi) (hD : 0 < D) (hk : k ≠ 0) :
    hbar^2*chi*omega^2+D*k^2 =
      chi*D*k^2*(1/chi+hbar^2*omega^2/(D*k^2)) := by
  field_simp [hc.ne', hD.ne', hk]
  <;> ring

theorem single_pole_saturation (w E : ℝ) (hE : E ≠ 0) :
    w^2=(w/E)*(w*E) := by
  field_simp
  <;> ring

theorem reference_stiffness (chi hbar v : ℝ) (hc : chi ≠ 0) (hh : hbar ≠ 0) :
    (hbar^2*v^2*chi)/(hbar^2*chi)=v^2 := by
  field_simp
  <;> ring

theorem uv_escape_counterexample (N : ℝ) (hN : 0 < N) :
    ((1/N^2)*N)/(1/N)=1 ∧ (1/N^2)/(1/N)=1/N ∧ ((1/N^2)/N)/(1/N)=1/N^2 := by
  have hn := hN.ne'
  constructor
  · field_simp [hn] <;> ring
  constructor <;> field_simp [hn] <;> ring

end
end TFT.SLR611
#print axioms TFT.SLR611.filter_nonneg
#print axioms TFT.SLR611.filter_le_one
#print axioms TFT.SLR611.filter_third_pointwise
#print axioms TFT.SLR611.filter_error_pointwise
#print axioms TFT.SLR611.filter_monotone_nonneg
#print axioms TFT.SLR611.response_kernel_error
#print axioms TFT.SLR611.finite_cs
#print axioms TFT.SLR611.finite_filtered_third
#print axioms TFT.SLR611.finite_filtered_first
#print axioms TFT.SLR611.fractional_overlap_from_cs
#print axioms TFT.SLR611.finite_response_error
#print axioms TFT.SLR611.finite_tail_mass
#print axioms TFT.SLR611.finite_low_mass
#print axioms TFT.SLR611.finite_direct_survival
#print axioms TFT.SLR611.finite_probability_survival
#print axioms TFT.SLR611.direct_cutoff
#print axioms TFT.SLR611.resolvent_kernel_monotone
#print axioms TFT.SLR611.finite_resolvent_lower
#print axioms TFT.SLR611.finite_resolvent_upper
#print axioms TFT.SLR611.resolvent_survival
#print axioms TFT.SLR611.reference_phase_density
#print axioms TFT.SLR611.single_pole_saturation
#print axioms TFT.SLR611.reference_stiffness
#print axioms TFT.SLR611.uv_escape_counterexample
