import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-! Exact scalar/finite-spectral components of SLR-613.
The integer orbit construction, tree gap and microscopic trial vectors
are independently certified, not asserted in Lean. -/
namespace TFT.SLR613
noncomputable section
open scoped BigOperators

def kernel (E z : ℝ) : ℝ := E / (E^2+z^2)
def trial (E z f y : ℝ) : ℝ := 2*E*f*y-E*(E^2+z^2)*y^2
def residual (E z f y : ℝ) : ℝ := f-(E^2+z^2)*y

theorem quadratic_identity (E z f y : ℝ) (hz : 0 < z) :
    kernel E z * f^2 - trial E z f y = kernel E z * residual E z f y ^ 2 := by
  have hd : E^2+z^2 ≠ 0 := by positivity
  unfold kernel trial residual
  field_simp [hd]
  <;> ring

theorem kernel_upper (E z : ℝ) (hE : 0 ≤ E) (hz : 0 < z) :
    0 ≤ kernel E z ∧ kernel E z ≤ 1/(2*z) := by
  unfold kernel
  have hd : 0 < E^2+z^2 := by positivity
  refine ⟨div_nonneg hE hd.le, ?_⟩
  apply (div_le_div_iff₀ hd (by positivity : 0 < 2*z)).2
  nlinarith [sq_nonneg (E-z)]

theorem quadratic_error (E z f y : ℝ) (hE : 0 ≤ E) (hz : 0 < z) :
    0 ≤ kernel E z * f^2 - trial E z f y ∧
      kernel E z * f^2 - trial E z f y ≤ residual E z f y^2/(2*z) := by
  rw [quadratic_identity E z f y hz]
  have hk := kernel_upper E z hE hz
  refine ⟨mul_nonneg hk.1 (sq_nonneg _), ?_⟩
  calc
    _ ≤ (1/(2*z))*residual E z f y^2 :=
      mul_le_mul_of_nonneg_right hk.2 (sq_nonneg _)
    _ = _ := by ring

theorem finite_quadratic_error {ι : Type*} (s : Finset ι) (E f y : ι → ℝ) (z : ℝ)
    (hE : ∀ i, 0 ≤ E i) (hz : 0 < z) :
    (∑ i ∈ s, trial (E i) z (f i) (y i)) ≤
      (∑ i ∈ s, kernel (E i) z * (f i)^2) ∧
    (∑ i ∈ s, kernel (E i) z * (f i)^2) ≤
      (∑ i ∈ s, trial (E i) z (f i) (y i)) +
        (∑ i ∈ s, residual (E i) z (f i) (y i)^2/(2*z)) := by
  constructor
  · apply Finset.sum_le_sum
    intro i hi
    have h := (quadratic_error (E i) z (f i) (y i) (hE i) hz).1
    linarith
  · rw [← Finset.sum_add_distrib]
    apply Finset.sum_le_sum
    intro i hi
    have h := (quadratic_error (E i) z (f i) (y i) (hE i) hz).2
    linarith

theorem kernel_difference (x y z : ℝ) (hz : 0 < z) :
    kernel x z - kernel y z =
      (x-y)*(z^2-x*y)/((x^2+z^2)*(y^2+z^2)) := by
  have hx : x^2+z^2 ≠ 0 := by positivity
  have hy : y^2+z^2 ≠ 0 := by positivity
  unfold kernel
  field_simp [hx,hy]
  <;> ring

theorem ratio_lower (a b q m ea em : ℝ)
    (hm : 0 < m-em) (hem : 0 ≤ em) (ha : 0 ≤ a)
    (hla : q-ea ≤ a) (hub : b ≤ m+em) (hb : 0 < b)
    (hq : 0 ≤ q-ea) : (q-ea)/(m+em) ≤ a/b := by
  have hh : 0 < m+em := by linarith
  apply (div_le_div_iff₀ hh hb).2
  calc
    (q-ea)*b ≤ (q-ea)*(m+em) := mul_le_mul_of_nonneg_left hub hq
    _ ≤ a*(m+em) := mul_le_mul_of_nonneg_right hla hh.le

theorem ratio_upper (a b q m ea em : ℝ)
    (hm : 0 < m-em) (ha : 0 ≤ a)
    (hua : a ≤ q+ea) (hlb : m-em ≤ b) (hb : 0 < b) :
    a/b ≤ (q+ea)/(m-em) := by
  apply (div_le_div_iff₀ hb hm).2
  have hq : 0 ≤ q+ea := le_trans ha hua
  calc
    a*(m-em) ≤ (q+ea)*(m-em) := mul_le_mul_of_nonneg_right hua hm.le
    _ ≤ (q+ea)*b := mul_le_mul_of_nonneg_left hlb hq

/-- Weighted path Cauchy--Schwarz, the scalar step in the tree certificate. -/
theorem path_cs {ι : Type*} (s : Finset ι) (c dx : ι → ℝ)
    (hc : ∀ i, 0 < c i) :
    (∑ i ∈ s, dx i)^2 ≤ (∑ i ∈ s, 1/c i)*(∑ i ∈ s, c i*(dx i)^2) := by
  apply Finset.sum_sq_le_sum_mul_sum_of_sq_eq_mul
  · intro i hi
    exact div_nonneg (by norm_num) (hc i).le
  · intro i hi
    exact mul_nonneg (hc i).le (sq_nonneg _)
  · intro i hi
    field_simp [(hc i).ne']
    <;> ring

/-- Spectral residual controls excited-state weight if the comparison gap is positive. -/
theorem residual_gap {ι : Type*} (s : Finset ι) (w E : ι → ℝ) (e g : ℝ)
    (hw : ∀ i, 0 ≤ w i) (hg : 0 ≤ g) (hgap : ∀ i ∈ s, g ≤ E i-e) :
    g^2*(∑ i ∈ s, w i) ≤ ∑ i ∈ s, (E i-e)^2*w i := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hg (hgap i hi) 2) (hw i)

theorem paired_margin (v s lv us δ : ℝ)
    (hv : lv ≤ v) (hs : s ≤ us)
    (h : 36/425+δ ≤ lv-16*us) :
    36/425+δ ≤ v-16*s := by linarith

theorem cutoff_conversion (v s pv ps δ : ℝ)
    (hv : v ≤ (36/425)+(36/25-36/425)*pv)
    (hs : (36/425)*ps ≤ s)
    (hm : 36/425+δ ≤ v-16*s) :
    (425/576)*δ ≤ pv-ps := by linarith

theorem strict_cutoff (pv ps δ : ℝ)
    (h : 0 < δ) (hp : (425/576)*δ ≤ pv-ps) : 0 < pv-ps := by
  linarith
end
end TFT.SLR613
#print axioms TFT.SLR613.quadratic_identity
#print axioms TFT.SLR613.kernel_upper
#print axioms TFT.SLR613.quadratic_error
#print axioms TFT.SLR613.finite_quadratic_error
#print axioms TFT.SLR613.kernel_difference
#print axioms TFT.SLR613.ratio_lower
#print axioms TFT.SLR613.ratio_upper
#print axioms TFT.SLR613.path_cs
#print axioms TFT.SLR613.residual_gap
#print axioms TFT.SLR613.paired_margin
#print axioms TFT.SLR613.cutoff_conversion
#print axioms TFT.SLR613.strict_cutoff
