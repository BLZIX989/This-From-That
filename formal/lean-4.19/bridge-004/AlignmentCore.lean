import Mathlib.Analysis.SpecialFunctions.Gaussian.FourierTransform
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic

open scoped BigOperators
open Finset
namespace TFT.Bridge004

theorem gaussian_completion (k l m p q : ℝ) (hn : k+l ≠ 0) :
    k*(m-p)^2/2+l*(m-q)^2/2 =
    (k+l)*(m-(k*p+l*q)/(k+l))^2/2+k*l*(p-q)^2/(2*(k+l)) := by
  field_simp [hn]
  ring

theorem two_column_discrepancy (k l s : ℝ) :
    (k+l)^2-4*k*l*s = (k-l)^2+4*k*l*(1-s) := by ring

theorem anisotropy_nonnegative (k l s : ℝ) (hk : 0 ≤ k) (hl : 0 ≤ l) (hs : s ≤ 1) :
    0 ≤ (k+l)^2-4*k*l*s := by
  rw [two_column_discrepancy]
  exact add_nonneg (sq_nonneg _) (mul_nonneg (mul_nonneg (mul_nonneg (by norm_num) hk) hl) (sub_nonneg.mpr hs))

theorem finite_partition_antitone {ι : Type*} [Fintype ι]
    (p R : ι → ℝ) (c s t : ℝ) (hc : 0 ≤ c) (hst : s ≤ t)
    (hp : ∀ i, 0 ≤ p i) (hR : ∀ i, 0 ≤ R i) :
    (∑ i, p i * Real.exp (-c*t*R i)) ≤ ∑ i, p i * Real.exp (-c*s*R i) := by
  apply sum_le_sum
  intro i _
  apply mul_le_mul_of_nonneg_left _ (hp i)
  apply Real.exp_le_exp.mpr
  have h₁ : 0 ≤ c*R i := mul_nonneg hc (hR i)
  have h₂ := mul_le_mul_of_nonneg_left hst h₁
  nlinarith

theorem normalized_mean_bounds {ι : Type*} [Fintype ι]
    (p R : ι → ℝ) (lo hi : ℝ) (hp : ∀ i, 0 ≤ p i)
    (hn : ∑ i, p i = 1) (hlo : ∀ i, lo ≤ R i) (hhi : ∀ i, R i ≤ hi) :
    lo ≤ (∑ i, p i * R i) ∧ (∑ i, p i * R i) ≤ hi := by
  constructor
  · calc
      lo = (∑ i, p i) * lo := by rw [hn, one_mul]
      _ = ∑ i, p i * lo := sum_mul _ _ _
      _ ≤ ∑ i, p i * R i := sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hlo i) (hp i)
  · calc
      _ ≤ ∑ i, p i * hi := sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hhi i) (hp i)
      _ = (∑ i, p i) * hi := (sum_mul _ _ _).symm
      _ = hi := by rw [hn, one_mul]

theorem variance_concavity {ι : Type*} [Fintype ι]
    (p R : ι → ℝ) (a m : ℝ) (hp : ∀ i, 0 ≤ p i) :
    -4*a^2*(∑ i, p i*(R i-m)^2) ≤ 0 := by
  have hv : 0 ≤ ∑ i, p i*(R i-m)^2 := sum_nonneg fun i _ => mul_nonneg (hp i) (sq_nonneg _)
  have hh := mul_nonneg (sq_nonneg a) hv
  nlinarith

theorem mixed_cumulant_identity (r x y rx ry rx2 x2 μ : ℝ) (_hμ : μ=x) :
    (ry-r*y)+(rx2-r*x2)-2*μ*(rx-r*x) =
      (ry+rx2-2*μ*rx+μ^2*r)-r*(y+x2-2*μ*x+μ^2) := by ring

theorem cycle_determinant (tau w u : ℝ) :
    (tau+2*w)^3-3*w^2*(tau+2*w)-2*w^3*(2*u^2-1) =
      tau*(tau+3*w)^2+4*w^3*(1-u^2) := by ring

theorem angular_moments :
    (1:ℚ)/9+1/10=19/90 ∧ (7:ℚ)/18-1/10=13/45 := by norm_num

theorem quartic_sphere_covariances :
    (1:ℚ)/8-(1/4)^2=1/16 ∧ (1:ℚ)/24-(1/4)^2= -1/48 := by norm_num

theorem leading_covariance_constants :
    2*((7:ℚ)/3*(1/16)-1/48)=1/4 ∧
    2*(-(7:ℚ)/3*(1/48)+1/16)=1/36 := by norm_num

theorem mixed_leading_coefficient (a : ℝ) :
    a/2*(1/36-1/4) = -a/9 := by ring

theorem negative_small_parameter_mixed (a beta w tau : ℝ)
    (ha : 0 < a) (hb : 0 < beta) (hw : 0 < w) (ht : 0 < tau) :
    -a*beta^2*w^3/(9*tau^4) < 0 := by
  have h : 0 < a*beta^2*w^3/(9*tau^4) := by positivity
  convert neg_lt_zero.mpr h using 1 <;> ring

theorem exact_illustrative_bounds :
    (1:ℚ)/50000^2/((13/20)^2*(9/25)^2*(3/8)*(1/8)*(4/50000)) = 80/41067 ∧
    (1:ℚ)/50000^2/((13/20)^2*(9/25)^2*(3/8)*(1/8)*(2/50000)) = 160/41067 := by norm_num

#print axioms gaussian_completion
#print axioms two_column_discrepancy
#print axioms anisotropy_nonnegative
#print axioms finite_partition_antitone
#print axioms normalized_mean_bounds
#print axioms variance_concavity
#print axioms mixed_cumulant_identity
#print axioms cycle_determinant
#print axioms angular_moments
#print axioms quartic_sphere_covariances
#print axioms leading_covariance_constants
#print axioms mixed_leading_coefficient
#print axioms negative_small_parameter_mixed
#print axioms exact_illustrative_bounds
end TFT.Bridge004
