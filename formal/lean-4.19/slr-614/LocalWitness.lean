import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-! Scalar and finite-spectral components only. Local graph representation,
commutator counting and exponential-moment compactness are analytical. -/
namespace TFT.SLR614
noncomputable section
open scoped BigOperators

def lower (y t p : ℝ) : ℝ := 2*p-(y+t)*p^2
def upper (y t p : ℝ) : ℝ := (1-2*y*p+y*(y+t)*p^2)/t

theorem lower_deficit (y t p : ℝ) (hy : 0 ≤ y) (ht : 0 < t) :
    1/(y+t)-lower y t p = (y+t)*(p-1/(y+t))^2 := by
  have h : y+t ≠ 0 := by positivity
  unfold lower
  field_simp [h]
  ring

theorem upper_deficit (y t p : ℝ) (hy : 0 ≤ y) (ht : 0 < t) :
    upper y t p-1/(y+t) = y*(y+t)*(p-1/(y+t))^2/t := by
  have h : y+t ≠ 0 := by positivity
  unfold upper
  field_simp [h, ne_of_gt ht]
  ring

theorem pointwise_bracket (y t p q : ℝ) (hy : 0 ≤ y) (ht : 0 < t) :
    lower y t p ≤ 1/(y+t) ∧ 1/(y+t) ≤ upper y t q := by
  have h1 := lower_deficit y t p hy ht
  have h2 := upper_deficit y t q hy ht
  have h3 : 0 ≤ (y+t)*(p-1/(y+t))^2 := by positivity
  have h4 : 0 ≤ y*(y+t)*(q-1/(y+t))^2/t := by positivity
  constructor <;> linarith

theorem finite_bracket {ι : Type*} (s : Finset ι) (w y p q : ι → ℝ)
    (t : ℝ) (ht : 0 < t) (hw : ∀ i, 0 ≤ w i) (hy : ∀ i, 0 ≤ y i) :
    (∑ i ∈ s, w i * lower (y i) t (p i)) ≤ (∑ i ∈ s, w i * (1/(y i+t))) ∧
    (∑ i ∈ s, w i * (1/(y i+t))) ≤ (∑ i ∈ s, w i * upper (y i) t (q i)) := by
  constructor
  · exact Finset.sum_le_sum fun i _ =>
      mul_le_mul_of_nonneg_left (pointwise_bracket (y i) t (p i) (q i) (hy i) ht).1 (hw i)
  · exact Finset.sum_le_sum fun i _ =>
      mul_le_mul_of_nonneg_left (pointwise_bracket (y i) t (p i) (q i) (hy i) ht).2 (hw i)

theorem lower_normal_equation (a b c d : ℝ) (h : a*c=b) :
    (2*b*c-a*c^2)-(2*b*d-a*d^2)=a*(d-c)^2 := by
  rw [← h]
  ring

theorem upper_normal_equation (a b c d t : ℝ) (h : a*c=b) :
    (1-2*b*d+a*d^2)/t-(1-2*b*c+a*c^2)/t=a*(d-c)^2/t := by
  rw [← h]
  ring

theorem constant_lower (a A t : ℝ) (ha : a ≤ A) (hA : 0 ≤ A) (ht : 0 < t) :
    lower a t (1/(A+t)) ≥ 1/(A+t) := by
  have h : A+t ≠ 0 := by positivity
  have hh : 0 ≤ (A-a)/(A+t)^2 := div_nonneg (sub_nonneg.mpr ha) (sq_nonneg _)
  have he : lower a t (1/(A+t))-1/(A+t)=(A-a)/(A+t)^2 := by
    unfold lower
    field_simp [h]
    <;> ring
  linarith

theorem paired_approximation (Fv Fs Lv Us ε δ : ℝ)
    (hv : Fv-Lv ≤ ε) (hs : Us-Fs ≤ ε)
    (hm : Fv-16*Fs ≥ 36/425+δ) :
    Lv-16*Us ≥ 36/425+δ-17*ε := by linarith

theorem paired_positive (Fv Fs Lv Us δ : ℝ)
    (_hδ : 0 < δ) (hv : Fv-Lv ≤ δ/34) (hs : Us-Fs ≤ δ/34)
    (hm : Fv-16*Fs ≥ 36/425+δ) :
    Lv-16*Us ≥ 36/425+δ/2 := by linarith

theorem equal_energy_obstruction :
    (1 : ℝ)/(16+(5/6)^2)-16/(16+(5/6)^2)-36/425 < 0 := by norm_num

#print axioms lower_deficit
#print axioms upper_deficit
#print axioms pointwise_bracket
#print axioms finite_bracket
#print axioms lower_normal_equation
#print axioms upper_normal_equation
#print axioms constant_lower
#print axioms paired_approximation
#print axioms paired_positive
#print axioms equal_energy_obstruction
end
end TFT.SLR614
