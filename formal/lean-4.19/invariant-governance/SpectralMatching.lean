import Mathlib

open Finset
open scoped BigOperators
namespace TFT.UG.Spectral

/-! Finite positive weighted spectra: w represents E⁻¹ dμ, x represents E⁻².
All statements are finite/algebraic. The physical source dictionary, continuum
limit, and existence of actual interacting relativistic sectors are not assumed. -/

theorem centered_term (w x m : ℝ) :
    w*(x-m)^2 = w*x^2 - 2*m*(w*x) + m^2*w := by ring

theorem centered_sum {ι : Type*} (F : Finset ι) (w x : ι → ℝ) (m : ℝ) :
    (∑ i ∈ F, w i*(x i-m)^2) =
      (∑ i ∈ F, w i*x i^2) - 2*m*(∑ i ∈ F, w i*x i) + m^2*(∑ i ∈ F, w i) := by
  simp_rw [centered_term, sum_add_distrib, sum_sub_distrib, ← mul_sum]

noncomputable def total {ι : Type*} (F : Finset ι) (w : ι → ℝ) :=
  ∑ i ∈ F, w i

noncomputable def first {ι : Type*} (F : Finset ι) (w x : ι → ℝ) :=
  ∑ i ∈ F, w i*x i

noncomputable def second {ι : Type*} (F : Finset ι) (w x : ι → ℝ) :=
  ∑ i ∈ F, w i*x i^2

theorem variance_identity {ι : Type*} (F : Finset ι) (w x : ι → ℝ)
    (h : total F w ≠ 0) :
    total F w * second F w x - (first F w x)^2 =
      total F w * (∑ i ∈ F, w i*(x i-first F w x/total F w)^2) := by
  rw [centered_sum]
  change total F w * second F w x - (first F w x)^2 =
    total F w * (second F w x - 2*(first F w x/total F w)*first F w x +
      (first F w x/total F w)^2*total F w)
  field_simp [h] <;> ring

theorem positive_total {ι : Type*} (F : Finset ι) (w : ι → ℝ)
    (hw : ∀ i ∈ F, 0 ≤ w i) (hp : ∃ i ∈ F, 0 < w i) :
    0 < total F w := by
  unfold total
  exact sum_pos' hw hp

theorem spectral_residual_nonnegative {ι : Type*} (F : Finset ι)
    (w x : ι → ℝ) (hw : ∀ i ∈ F, 0 ≤ w i)
    (hp : ∃ i ∈ F, 0 < w i) :
    0 ≤ total F w * second F w x - (first F w x)^2 := by
  have ht := positive_total F w hw hp
  rw [variance_identity F w x ht.ne']
  apply mul_nonneg ht.le
  exact sum_nonneg (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _))

theorem spectral_residual_strict {ι : Type*} (F : Finset ι)
    (w x : ι → ℝ) (hw : ∀ i ∈ F, 0 ≤ w i)
    (hvar : ∃ i ∈ F, ∃ j ∈ F, 0 < w i ∧ 0 < w j ∧ x i ≠ x j) :
    0 < total F w * second F w x - (first F w x)^2 := by
  obtain ⟨i,hi,j,hj,hwi,hwj,hij⟩ := hvar
  have ht := positive_total F w hw ⟨i,hi,hwi⟩
  rw [variance_identity F w x ht.ne']
  apply mul_pos ht
  apply sum_pos'
  · exact fun k hk => mul_nonneg (hw k hk) (sq_nonneg _)
  · by_cases h : x i = first F w x / total F w
    · have hj' : x j ≠ first F w x / total F w := fun h' => hij (h.trans h'.symm)
      exact ⟨j,hj,mul_pos hwj (sq_pos_of_ne_zero (sub_ne_zero.mpr hj'))⟩
    · exact ⟨i,hi,mul_pos hwi (sq_pos_of_ne_zero (sub_ne_zero.mpr h))⟩

theorem two_atom_residual (a b x y : ℝ) :
    (a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2 = a*b*(x-y)^2 := by ring

theorem inverse_energy_injective (E F : ℝ) (hE : 0 < E) (hF : 0 < F)
    (h : 1/E^2 = 1/F^2) : E = F := by
  have h' := (div_eq_div_iff (pow_ne_zero 2 hE.ne') (pow_ne_zero 2 hF.ne')).1 h
  have hz : (E-F)*(E+F) = 0 := by nlinarith
  exact sub_eq_zero.mp ((mul_eq_zero.mp hz).resolve_right (by positivity : E+F ≠ 0))

theorem response_residual (m1 m3 m5 h : ℝ) :
    (2*m1)*(2*h^4*m5)-(2*h^2*m3)^2 = 4*h^4*(m1*m5-m3^2) := by ring

theorem relative_variance (m1 m3 m5 : ℝ) (h1 : m1 ≠ 0) (h3 : m3 ≠ 0) :
    m1*m5/m3^2-1 = (m5/m1-(m3/m1)^2)/(m3/m1)^2 := by
  field_simp [h1,h3] <;> ring

/-- Exact two-atom spectra approach the degenerate boundary: no universal floor. -/
theorem no_positive_residual_floor (ε : ℝ) (hε : 0 < ε) :
    ∃ d : ℝ, 0 < d ∧ 0 < (1+(1+d)^2)/2-((2+d)/2)^2 ∧
      (1+(1+d)^2)/2-((2+d)/2)^2 < ε := by
  refine ⟨min ε 1, lt_min hε zero_lt_one, ?_, ?_⟩
  · have hd : 0 < min ε (1:ℝ) := lt_min hε zero_lt_one
    nlinarith [mul_pos hd hd]
  · have hd : 0 < min ε (1:ℝ) := lt_min hε zero_lt_one
    have h1 : min ε (1:ℝ) ≤ 1 := min_le_right _ _
    have h2 : min ε (1:ℝ) ≤ ε := min_le_left _ _
    nlinarith [mul_nonneg hd.le (sub_nonneg.mpr h1)]

/-- Relative matching (scalar polarization); an absolute defect alone is not enough. -/
theorem normalized_defect (I C V : ℝ) (hI : 0 < I) :
    |C/I-V| = |C-V*I|/I := by
  rw [show C/I-V = (C-V*I)/I by field_simp [hI.ne'] <;> ring]
  rw [abs_div, abs_of_pos hI]

theorem relative_bound (I C V m δ : ℝ) (hm : 0 < m) (hI : m ≤ I)
    (hδ : 0 ≤ δ) (h : |C-V*I| ≤ m*δ) : |C/I-V| ≤ δ := by
  have hp : 0 < I := lt_of_lt_of_le hm hI
  rw [normalized_defect I C V hp]
  apply (div_le_iff₀ hp).2
  exact le_trans h (by simpa [mul_comm] using mul_le_mul_of_nonneg_right hI hδ)

theorem collapse_without_matching (h v : ℝ) (hh : 0 < h) :
    (2*h*v)/h-v = v := by field_simp [hh.ne'] <;> ring

theorem scalar_field_redefinition (I C a : ℝ) (hI : I ≠ 0) (ha : a ≠ 0) :
    (a^2*C)/(a^2*I) = C/I := by field_simp [hI,ha] <;> ring

theorem offdiagonal_polarization (A B C : ℝ) :
    (A+2*B+C)/2-A/2-C/2 = B := by ring

theorem common_speed_not_from_positivity :
    ∃ I₁ I₂ C₁ C₂ : ℝ, 0 < I₁ ∧ 0 < I₂ ∧ 0 < C₁ ∧ 0 < C₂ ∧ C₁/I₁ ≠ C₂/I₂ := by
  exact ⟨1,1,1,4,by norm_num,by norm_num,by norm_num,by norm_num,by norm_num⟩

/-- Discrete, anchored contraction, independent of a hypothesized microscopic RG. -/
theorem contraction_bound (x : ℕ → ℝ) (ρ : ℝ) (hρ : 0 ≤ ρ)
    (h : ∀ n, |x (n+1)| ≤ ρ*|x n|) (n : ℕ) :
    |x n| ≤ ρ^n*|x 0| := by
  induction n with
  | zero => simp
  | succ n ih =>
    calc
      |x (n+1)| ≤ ρ*|x n| := h n
      _ ≤ ρ*(ρ^n*|x 0|) := mul_le_mul_of_nonneg_left ih hρ
      _ = ρ^(n+1)*|x 0| := by rw [pow_succ]; ring

open Filter Topology in
theorem contraction_limit (x : ℕ → ℝ) (ρ : ℝ) (hρ : 0 ≤ ρ) (hρ1 : ρ < 1)
    (h : ∀ n, |x (n+1)| ≤ ρ*|x n|) :
    Tendsto x atTop (𝓝 0) := by
  apply squeeze_zero_norm (fun n => by simpa [Real.norm_eq_abs] using contraction_bound x ρ hρ h n)
  simpa using (tendsto_pow_atTop_nhds_zero_of_lt_one hρ hρ1).mul
    (tendsto_const_nhds (x := |x 0|))

#print axioms contraction_bound
#print axioms contraction_limit
#print axioms centered_term
#print axioms centered_sum
#print axioms variance_identity
#print axioms positive_total
#print axioms spectral_residual_nonnegative
#print axioms spectral_residual_strict
#print axioms two_atom_residual
#print axioms inverse_energy_injective
#print axioms response_residual
#print axioms relative_variance
#print axioms no_positive_residual_floor
#print axioms normalized_defect
#print axioms relative_bound
#print axioms collapse_without_matching
#print axioms scalar_field_redefinition
#print axioms offdiagonal_polarization
#print axioms common_speed_not_from_positivity
end TFT.UG.Spectral
