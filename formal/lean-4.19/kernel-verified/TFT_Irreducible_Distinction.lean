import Mathlib
open Finset
open scoped BigOperators
set_option maxHeartbeats 2000000
set_option linter.unnecessarySeqFocus false
namespace TFT.Distinction

noncomputable def response {ι : Type*} (s : Finset ι) (w x : ι → ℝ) (t : ℝ) : ℝ :=
  ∑ i ∈ s, w i / (1+t*x i)
noncomputable def reciprocal {ι : Type*} (s : Finset ι) (w x : ι → ℝ) (t : ℝ) : ℝ :=
  (response s w x t)⁻¹

theorem response_zero {ι : Type*} (s : Finset ι) (w x : ι → ℝ)
    (hmass : ∑ i ∈ s, w i = 1) : response s w x 0 = 1 := by
  simpa [response] using hmass

theorem response_pos {ι : Type*} (s : Finset ι) (w x : ι → ℝ) (t : ℝ)
    (ht : 0 ≤ t) (hw : ∀ i ∈ s, 0 ≤ w i) (hx : ∀ i ∈ s, 0 ≤ x i)
    (hmass : ∑ i ∈ s, w i = 1) : 0 < response s w x t := by
  classical
  unfold response
  apply Finset.sum_pos'
  · intro i hi
    exact div_nonneg (hw i hi) (by have := hx i hi; positivity)
  · have h : ∃ i ∈ s, 0 < w i := by
      by_contra! hn
      have hh : ∑ i ∈ s, w i ≤ 0 := Finset.sum_nonpos hn
      linarith
    obtain ⟨i, hi, hwi⟩ := h
    exact ⟨i, hi, div_pos hwi (by have := hx i hi; positivity)⟩

theorem response_le_one {ι : Type*} (s : Finset ι) (w x : ι → ℝ) (t : ℝ)
    (ht : 0 ≤ t) (hw : ∀ i ∈ s, 0 ≤ w i) (hx : ∀ i ∈ s, 0 ≤ x i)
    (hmass : ∑ i ∈ s, w i = 1) : response s w x t ≤ 1 := by
  unfold response
  calc
    _ ≤ ∑ i ∈ s, w i := by
      apply Finset.sum_le_sum
      intro i hi
      apply (div_le_iff₀ (show 0 < 1+t*x i by have := hx i hi; positivity)).2
      nlinarith [mul_nonneg (hw i hi) (mul_nonneg ht (hx i hi))]
    _ = 1 := hmass

theorem rational_tangent (u a : ℝ) (hu : u ≤ 1) (ha : a ≤ 1) :
    u/(2-u) - a/(2-a) - 2/(2-a)^2*(u-a) =
      2*(u-a)^2/((2-u)*(2-a)^2) := by
  have h1 : 0 < 2-u := by linarith
  have h2 : 0 < 2-a := by linarith
  field_simp
  <;> ring

theorem resolvent_transform (t x : ℝ) (ht : 0 ≤ t) (hx : 0 ≤ x) :
    (1/(1+t*x))/(2-1/(1+t*x)) = 1/(1+2*t*x) := by
  have h1 : 0 < 1+t*x := by positivity
  have h2 : 0 < 1+2*t*x := by positivity
  have hu : 1/(1+t*x) ≤ 1 := (div_le_iff₀ h1).2 (by nlinarith)
  have h3 : 0 < 2-1/(1+t*x) := by linarith
  apply (div_eq_div_iff h3.ne' h2.ne').2
  field_simp [h1.ne']
  <;> ring

/-- Direct positive remainder for the original Stieltjes response. -/
theorem raw_response_remainder {ι : Type*} (s : Finset ι) (w x : ι → ℝ)
    (t : ℝ) (ht : 0 ≤ t) (hw : ∀ i ∈ s, 0 ≤ w i) (hx : ∀ i ∈ s, 0 ≤ x i)
    (hmass : ∑ i ∈ s, w i = 1) :
    let a := response s w x t
    let u := fun i => 1/(1+t*x i)
    response s w x (2*t) - a/(2-a) =
      ∑ i ∈ s, w i * (2*(u i-a)^2/((2-u i)*(2-a)^2)) := by
  classical
  dsimp only
  let a := response s w x t
  let u := fun i => 1/(1+t*x i)
  change response s w x (2*t) - a/(2-a) =
      ∑ i ∈ s, w i * (2*(u i-a)^2/((2-u i)*(2-a)^2))
  have ha := response_le_one s w x t ht hw hx hmass
  have hu : ∀ i ∈ s, u i ≤ 1 := by
    intro i hi
    dsimp [u]
    exact (div_le_iff₀ (by have := hx i hi; positivity)).2 (by nlinarith [mul_nonneg ht (hx i hi)])
  have hmean : ∑ i ∈ s, w i*u i = a := by
    unfold a response
    apply Finset.sum_congr rfl
    intro i hi
    simp [u, div_eq_mul_inv]
  have hsum : ∑ i ∈ s, w i*(u i-a) = 0 := by
    simp_rw [mul_sub]
    rw [sum_sub_distrib, hmean, ← sum_mul, hmass, one_mul, sub_self]
  calc
    _ = ∑ i ∈ s, w i*(u i/(2-u i)-a/(2-a)-2/(2-a)^2*(u i-a)) := by
      simp_rw [mul_sub]
      rw [sum_sub_distrib, sum_sub_distrib, ← sum_mul]
      have htrans : (∑ i ∈ s, w i*(u i/(2-u i))) = response s w x (2*t) := by
        unfold response
        apply sum_congr rfl
        intro i hi
        rw [show u i/(2-u i) = 1/(1+2*t*x i) from resolvent_transform t (x i) ht (hx i hi)]
        ring
      have hlinear : (∑ i ∈ s, w i*(2/(2-a)^2*(u i-a))) = 0 := by
        simp_rw [← mul_assoc, mul_comm (w _) (2/(2-a)^2), mul_assoc]
        rw [← mul_sum, hsum, mul_zero]
      simp_rw [mul_sub] at hlinear
      rw [htrans, hmass, one_mul, hlinear, sub_zero]
    _ = _ := by
      apply sum_congr rfl
      intro i hi
      rw [rational_tangent (u i) a (hu i hi) ha]

theorem raw_response_strict {ι : Type*} (s : Finset ι) (w x : ι → ℝ)
    (t : ℝ) (ht : 0 < t) (hw : ∀ i ∈ s, 0 ≤ w i) (hx : ∀ i ∈ s, 0 ≤ x i)
    (hmass : ∑ i ∈ s, w i = 1)
    (hvar : ∃ i ∈ s, ∃ j ∈ s, 0 < w i ∧ 0 < w j ∧ x i ≠ x j) :
    0 < reciprocal s w x t -
        (reciprocal s w x 0 + reciprocal s w x (2*t))/2 := by
  classical
  let a := response s w x t
  let c := response s w x (2*t)
  let u := fun i => 1/(1+t*x i)
  have ha : 0 < a := response_pos s w x t ht.le hw hx hmass
  have hc : 0 < c := response_pos s w x (2*t) (by positivity) hw hx hmass
  have ha1 : a ≤ 1 := response_le_one s w x t ht.le hw hx hmass
  have hu : ∀ i ∈ s, u i ≤ 1 := by
    intro i hi
    dsimp [u]
    exact (div_le_iff₀ (by have := hx i hi; positivity)).2 (by nlinarith [mul_nonneg ht.le (hx i hi)])
  have hdiff : ∃ i ∈ s, 0 < w i ∧ u i ≠ a := by
    obtain ⟨i, hi, j, hj, hwi, hwj, hij⟩ := hvar
    have hneq : u i ≠ u j := by
      intro he
      have hi1 : 0 < 1+t*x i := by have := hx i hi; positivity
      have hj1 : 0 < 1+t*x j := by have := hx j hj; positivity
      dsimp [u] at he
      have he' := (div_eq_div_iff (ne_of_gt hi1) (ne_of_gt hj1)).mp he
      have hmul : t*(x i-x j) = 0 := by linarith
      exact hij (sub_eq_zero.mp ((mul_eq_zero.mp hmul).resolve_left ht.ne'))
    by_cases hi' : u i = a
    · exact ⟨j, hj, hwj, fun hj' => hneq (hi'.trans hj'.symm)⟩
    · exact ⟨i, hi, hwi, hi'⟩
  have hs : 0 < ∑ i ∈ s, w i * (2*(u i-a)^2/((2-u i)*(2-a)^2)) := by
    apply sum_pos'
    · intro i hi
      have h1 : 0 < 2-u i := by linarith [hu i hi]
      have h2 : 0 < 2-a := by linarith
      have := hw i hi
      positivity
    · obtain ⟨i, hi, hwi, hne⟩ := hdiff
      have h1 : 0 < 2-u i := by linarith [hu i hi]
      have h2 : 0 < 2-a := by linarith
      have hsq : 0 < (u i-a)^2 := sq_pos_of_ne_zero (sub_ne_zero.mpr hne)
      exact ⟨i, hi, by positivity⟩
  have hrem := raw_response_remainder s w x t ht.le hw hx hmass
  change c-a/(2-a) = _ at hrem
  have hca : a/(2-a) < c := by linarith
  have hmul := (div_lt_iff₀ (show 0 < 2-a by linarith)).mp hca
  unfold reciprocal
  rw [response_zero s w x hmass, inv_one]
  change 0 < a⁻¹ - (1+c⁻¹)/2
  rw [show a⁻¹ - (1+c⁻¹)/2 = ((2-a)*c-a)/(2*a*c) by field_simp <;> ring]
  exact div_pos (by linarith) (by positivity)

theorem raw_irreducible_distinction {ι : Type*} (s : Finset ι) (w x : ι → ℝ)
    (t A B M : ℝ) (ht : 0 < t) (hw : ∀ i ∈ s, 0 ≤ w i) (hx : ∀ i ∈ s, 0 ≤ x i)
    (hmass : ∑ i ∈ s, w i = 1)
    (hvar : ∃ i ∈ s, ∃ j ∈ s, 0 < w i ∧ 0 < w j ∧ x i ≠ x j)
    (h0 : |reciprocal s w x 0-A| ≤ M)
    (h1 : |reciprocal s w x t-(A+B*t)| ≤ M)
    (h2 : |reciprocal s w x (2*t)-(A+B*(2*t))| ≤ M) :
    0 < (reciprocal s w x t-(reciprocal s w x 0+reciprocal s w x (2*t))/2)/2 ∧
    (reciprocal s w x t-(reciprocal s w x 0+reciprocal s w x (2*t))/2)/2 ≤ M := by
  constructor
  · exact half_pos (raw_response_strict s w x t ht hw hx hmass hvar)
  · have h0' := (abs_le.mp h0).1
    have h1' := (abs_le.mp h1).2
    have h2' := (abs_le.mp h2).1
    linarith

/-- Exact two-atom relation, with mean one enforced by parametrization. -/
theorem two_atom_exact (p d t : ℝ) (hp : 0 ≤ p) (hp1 : p ≤ 1)
    (ht : 0 ≤ t) (hx : 0 ≤ 1+(1-p)*d) (hy : 0 ≤ 1-p*d) :
    (p/(1+t*(1+(1-p)*d))+(1-p)/(1+t*(1-p*d)))⁻¹ =
      1+t-t^2*(p*(1-p)*d^2)/(1+t*(1+(1-2*p)*d)) := by
  have h1 : 0 < 1+t*(1+(1-p)*d) := by positivity
  have h2 : 0 < 1+t*(1-p*d) := by positivity
  have hb : 0 ≤ 1+(1-2*p)*d := by
    have hh := add_nonneg (mul_nonneg (sub_nonneg.mpr hp1) hx) (mul_nonneg hp hy)
    nlinarith
  have h3 : 0 < 1+t*(1+(1-2*p)*d) := by positivity
  have hs : 0 < p/(1+t*(1+(1-p)*d))+(1-p)/(1+t*(1-p*d)) := by
    rcases eq_or_lt_of_le hp with h | h
    · rw [← h]
      norm_num
      positivity
    · exact add_pos_of_pos_of_nonneg (div_pos h h1) (div_nonneg (sub_nonneg.mpr hp1) h2.le)
  have hre : p/(1+t*(1+(1-p)*d))+(1-p)/(1+t*(1-p*d)) =
    (1+t*(1+(1-2*p)*d))/((1+t*(1+(1-p)*d))*(1+t*(1-p*d))) := by
    field_simp
    <;> ring
  rw [hre, inv_div]
  field_simp
  <;> ring

theorem two_atom_moments (p d : ℝ) :
    p*(1+(1-p)*d)+(1-p)*(1-p*d)=1 ∧
    p*((1+(1-p)*d)-1)^2+(1-p)*((1-p*d)-1)^2=p*(1-p)*d^2 ∧
    p*(1+(1-p)*d)*((1+(1-p)*d)-1)^2+
      (1-p)*(1-p*d)*((1-p*d)-1)^2 =
        p*(1-p)*d^2*(1+(1-2*p)*d) := by
  constructor
  · ring
  constructor <;> ring

/-- The moment bound is attained by a two-atom mean-one probability spectrum. -/
theorem two_atom_sharp_defect (p d t : ℝ) (hp : 0 ≤ p) (hp1 : p ≤ 1)
    (ht : 0 ≤ t) (hx : 0 ≤ 1+(1-p)*d) (hy : 0 ≤ 1-p*d) :
    let q := fun z : ℝ =>
      (p/(1+z*(1+(1-p)*d))+(1-p)/(1+z*(1-p*d)))⁻¹
    let v := p*(1-p)*d^2
    let b := 1+(1-2*p)*d
    q t-(q 0+q (2*t))/2 = t^2*v/((1+t*b)*(1+2*t*b)) := by
  dsimp only
  rw [two_atom_exact p d t hp hp1 ht hx hy,
    two_atom_exact p d 0 hp hp1 (by norm_num) hx hy,
    two_atom_exact p d (2*t) hp hp1 (by positivity) hx hy]
  have hb : 0 ≤ 1+(1-2*p)*d := by
    have hh := add_nonneg (mul_nonneg (sub_nonneg.mpr hp1) hx) (mul_nonneg hp hy)
    nlinarith
  have h1 : 0 < 1+t*(1+(1-2*p)*d) := by positivity
  have h2 : 0 < 1+2*t*(1+(1-2*p)*d) := by positivity
  field_simp
  <;> ring

#print axioms two_atom_sharp_defect
#print axioms response_zero
#print axioms response_pos
#print axioms response_le_one
#print axioms rational_tangent
#print axioms resolvent_transform
#print axioms raw_response_remainder
#print axioms raw_response_strict
#print axioms raw_irreducible_distinction
#print axioms two_atom_exact
#print axioms two_atom_moments
end TFT.Distinction
