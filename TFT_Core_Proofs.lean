import Mathlib
/- Proof series I, algebraic and finite-measure layer.
   Lean 4.19.0 / Mathlib v4.19.0. No user axioms, sorry, or native_decide.
   Analytic infinite-dimensional results are separately proved in the manuscripts. -/
open Finset
open scoped BigOperators
set_option maxHeartbeats 2000000
set_option linter.unnecessarySeqFocus false
namespace TFT.Core

theorem inverse_response_remainder (t x a : ℝ)
    (ht : 0 ≤ t) (hx : 0 ≤ x) (ha : 0 ≤ a) :
    1/(1+t*x) - 1/(1+t*a) + t*(x-a)/(1+t*a)^2 =
      t^2*(x-a)^2/((1+t*a)^2*(1+t*x)) := by
  have h1 : 0 < 1+t*x := by positivity
  have h2 : 0 < 1+t*a := by positivity
  field_simp
  <;> ring

theorem midpoint_kernel_identity (t x : ℝ) (ht : 0 ≤ t) (hx : 0 ≤ x) :
    2/(1+2*t*x)-1/(1+t*x)=1/((1+t*x)*(1+2*t*x)) := by
  have h1 : 0 < 1+t*x := by positivity
  have h2 : 0 < 1+2*t*x := by positivity
  field_simp
  <;> ring

noncomputable def phi (t x : ℝ) : ℝ := 1/((1+t*x)*(1+2*t*x))
noncomputable def tangentSlope (t b : ℝ) : ℝ :=
  -(3*t+4*t^2*b)/((1+t*b)^2*(1+2*t*b)^2)

theorem tangent_remainder_identity (t b x : ℝ) (ht : 0 ≤ t)
    (hb : 0 ≤ b) (hx : 0 ≤ x) :
    phi t x - phi t b - tangentSlope t b*(x-b) =
    t^2*(x-b)^2*(4*b^2*t^2+8*b*t^2*x+12*b*t+6*t*x+7)/
      ((1+t*b)^2*(1+2*t*b)^2*(1+t*x)*(1+2*t*x)) := by
  have h1 : 0 < 1+t*b := by positivity
  have h2 : 0 < 1+2*t*b := by positivity
  have h3 : 0 < 1+t*x := by positivity
  have h4 : 0 < 1+2*t*x := by positivity
  unfold phi tangentSlope
  field_simp
  <;> ring

theorem tangent_lower (t b x : ℝ) (ht : 0 ≤ t)
    (hb : 0 ≤ b) (hx : 0 ≤ x) :
    phi t b + tangentSlope t b*(x-b) ≤ phi t x := by
  have h := tangent_remainder_identity t b x ht hb hx
  have hpos : 0 ≤ t^2*(x-b)^2*(4*b^2*t^2+8*b*t^2*x+12*b*t+6*t*x+7)/
      ((1+t*b)^2*(1+2*t*b)^2*(1+t*x)*(1+2*t*x)) := by positivity
  linarith

theorem tangent_strict (t b x : ℝ) (ht : 0 < t)
    (hb : 0 ≤ b) (hx : 0 ≤ x) (hne : x ≠ b) :
    phi t b + tangentSlope t b*(x-b) < phi t x := by
  have h := tangent_remainder_identity t b x ht.le hb hx
  have hs : 0 < (x-b)^2 := sq_pos_of_ne_zero (sub_ne_zero.mpr hne)
  have hpos : 0 < t^2*(x-b)^2*(4*b^2*t^2+8*b*t^2*x+12*b*t+6*t*x+7)/
      ((1+t*b)^2*(1+2*t*b)^2*(1+t*x)*(1+2*t*x)) := by positivity
  linarith

theorem finite_spectral_lower {ι : Type*} (s : Finset ι) (w x : ι → ℝ)
    (t b v : ℝ) (ht : 0 ≤ t) (hb : 0 ≤ b)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hx : ∀ i ∈ s, 0 ≤ x i)
    (hmass : ∑ i ∈ s, w i = v)
    (hmean : ∑ i ∈ s, w i*x i = v*b) :
    v*phi t b ≤ ∑ i ∈ s, w i*phi t (x i) := by
  classical
  calc
    v*phi t b = ∑ i ∈ s, w i*(phi t b + tangentSlope t b*(x i-b)) := by
      simp only [mul_add, mul_sub, Finset.sum_add_distrib, Finset.sum_sub_distrib]
      simp_rw [← mul_assoc, mul_comm (w _) (tangentSlope t b), mul_assoc]
      rw [← Finset.sum_mul, ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.sum_mul, hmass, hmean]
      ring
    _ ≤ ∑ i ∈ s, w i*phi t (x i) := by
      apply Finset.sum_le_sum
      intro i hi
      exact mul_le_mul_of_nonneg_left (tangent_lower t b (x i) ht hb (hx i hi)) (hw i hi)

theorem finite_hankel_gram {ι : Type*} (s : Finset ι) (w x p : ι → ℝ)
    (r : ℕ) (hw : ∀ i ∈ s, 0 ≤ w i) (hx : ∀ i ∈ s, 0 ≤ x i) :
    0 ≤ ∑ i ∈ s, w i*(x i)^r*(p i)^2 := by
  apply Finset.sum_nonneg
  intro i hi
  exact mul_nonneg (mul_nonneg (hw i hi) (pow_nonneg (hx i hi) _)) (sq_nonneg _)

theorem midpoint_minimax (e0 e1 e2 M : ℝ)
    (h0 : -M ≤ e0) (h1 : e1 ≤ M) (h2 : -M ≤ e2) :
    e1-(e0+e2)/2 ≤ 2*M := by linarith

theorem shifted_chord_errors (q0 q1 q2 : ℝ) :
    let D := q1-(q0+q2)/2
    let L0 := q0 + D/2
    let L1 := (q0+q2)/2 + D/2
    let L2 := q2 + D/2
    q0-L0 = -D/2 ∧ q1-L1 = D/2 ∧ q2-L2 = -D/2 := by
  dsimp
  constructor
  · ring
  constructor <;> ring

theorem schur_scalar (A C D x y : ℝ) (hD : D ≠ 0) :
    A*x^2+2*C*x*y+D*y^2 =
    (A-C^2/D)*x^2 + D*(y+C*x/D)^2 := by
  field_simp
  <;> ring

theorem affine_dispersion (A B C t : ℝ) (hC : C ≠ 0) :
    A+2*B*t+C*t^2=C*(t+B/C)^2+A-B^2/C := by
  field_simp
  <;> ring

theorem landau_square (a m : ℝ) :
    a*m^2/2+m^4/4+a^2/4=(m^2+a)^2/4 := by ring

theorem anomaly_factor (q u : ℝ) :
    6*q^3+3*u^3+3*(-2*q-u)^3+2*(-3*q)^3+(6*q)^3 =
      -18*q*(u-2*q)*(u+4*q) := by ring

theorem anomaly_SM :
    2*(1:ℤ)+(-4)+2=0 ∧ 3*(1:ℤ)-3=0 ∧
      6*(1:ℤ)+3*(-4)+3*2+2*(-3)+6=0 ∧
      6*(1:ℤ)^3+3*(-4)^3+3*2^3+2*(-3)^3+6^3=0 := by norm_num

theorem thermal_counterexample (q : ℝ) (hq : 0 < q) (hsmall : q < 7/11) :
    2*q/(1-q) < 9*q/(1+q) := by
  have h1 : 0 < 1-q := by linarith
  have h2 : 0 < 1+q := by positivity
  apply (div_lt_div_iff₀ h1 h2).2
  nlinarith

theorem thermal_mixture_bound (r a b M : ℝ)
    (hr : 0 ≤ r) (ha : |a| ≤ M) (hb : |b| ≤ M) :
    |r/(1+r)*(a-b)| ≤ 2*M*r/(1+r) := by
  have hp : 0 ≤ r/(1+r) := by positivity
  rw [abs_mul, abs_of_nonneg hp]
  have h : |a-b| ≤ 2*M := by
    calc
      |a-b| ≤ |a| + |b| := abs_sub_le a 0 b |>.trans_eq (by simp)
      _ ≤ 2*M := by linarith
  calc
    _ ≤ (r/(1+r))*(2*M) := mul_le_mul_of_nonneg_left h hp
    _ = _ := by ring

theorem exact_plaquette_pivots :
    (1 : ℚ) - (18/5)/(-2) = 14/5 ∧
    (6-9/23 : ℚ)-(18/5)/(14/5)=696/161 ∧ (0:ℚ)<696/161 := by norm_num

theorem exact_plaquette_gap_enclosure :
    let lo : ℚ := 4746282104319/1099511627776
    let hi : ℚ := 2373141052163/549755813888
    0<lo ∧ lo<hi ∧ hi<7 ∧ lo^2-14*lo+209/5>0 ∧ hi^2-14*hi+209/5<0 := by
  norm_num

theorem exact_distinction :
    let v : ℚ := 1184771294784/117132588573961
    let b : ℚ := 2315093/10822781
    let q1 : ℚ := 141595947460202/71094166553797
    let q2 : ℚ := 165664382581515/55748025880409
    0<v ∧ v<b ∧ q1-(1+q2)/2=v/((1+b)*(1+2*b)) ∧
      v/((1+b)*(1+2*b))=197461882464/33836522228693 := by norm_num

theorem exact_three_energy :
    (37/1222 : ℚ)-1/36=55/21996 ∧ (0:ℚ)<55/21996 := by norm_num

theorem exact_rg_floor :
    let A : ℚ := 420642322595922638335849/979031250000000000000
    let B : ℚ := -47340139836871/497812500000
    let C : ℚ := 85819/4050
    A-B^2/C=3222427286232997486494601/1120259771250000000000000 ∧ 0<A-B^2/C := by norm_num

theorem thermal_rational_example : (9/11 : ℚ) > 2/9 := by norm_num


theorem log_loss_bound (q qstar : ℝ) (hq : 0 ≤ q)
    (hcap : q ≤ qstar) (hstar : qstar < 1) :
    -q/(1-qstar) ≤ Real.log (1-q) := by
  have hq1 : 0 < 1-q := by linarith
  have hs1 : 0 < 1-qstar := by linarith
  have h := Real.log_le_sub_one_of_pos (show 0 < (1-q)⁻¹ by positivity)
  rw [Real.log_inv] at h
  have hEq : (1-q)⁻¹ - 1 = q/(1-q) := by field_simp
  rw [hEq] at h
  have hcomp : q/(1-q) ≤ q/(1-qstar) := by
    apply (div_le_div_iff₀ hq1 hs1).2
    nlinarith [mul_nonneg hq (sub_nonneg.mpr hcap)]
  rw [neg_div]
  linarith

theorem wrong_exponential_bound (q : ℝ) (hq : 0<q) :
    1-q < Real.exp (-q) := by
  have hne : -q ≠ 0 := by linarith
  have h := Real.add_one_lt_exp hne
  linarith

theorem localizing_diagonal_step (R m n : ℝ) (h : 0 ≤ R*m-n) :
    n ≤ R*m := by linarith

theorem graph_cycle_rank (N : ℕ) (h : 0<N) : 2*N-N+1=N+1 := by omega


noncomputable def reducedResponse {ι : Type*} (s : Finset ι)
    (w x : ι → ℝ) (t : ℝ) : ℝ :=
  1+t-t^2*(∑ i ∈ s, w i/(1+t*x i))

theorem reducedResponse_defect {ι : Type*} (s : Finset ι)
    (w x : ι → ℝ) (t : ℝ) (ht : 0 ≤ t)
    (hx : ∀ i ∈ s, 0 ≤ x i) :
    reducedResponse s w x t -
      (reducedResponse s w x 0 + reducedResponse s w x (2*t))/2 =
    t^2 * ∑ i ∈ s, w i*phi t (x i) := by
  classical
  have hs : (∑ i ∈ s, w i*phi t (x i)) =
      2*(∑ i ∈ s, w i/(1+2*t*x i)) - (∑ i ∈ s, w i/(1+t*x i)) := by
    rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro i hi
    change w i * (1 / ((1+t*x i)*(1+2*t*x i))) = _
    rw [← midpoint_kernel_identity t (x i) ht (hx i hi)]
    ring
  rw [hs]
  unfold reducedResponse
  ring

theorem finite_irreducible_distinction {ι : Type*} (s : Finset ι)
    (w x : ι → ℝ) (t b v A B M : ℝ)
    (ht : 0 < t) (hb : 0 ≤ b)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hx : ∀ i ∈ s, 0 ≤ x i)
    (hmass : ∑ i ∈ s, w i = v)
    (hmean : ∑ i ∈ s, w i*x i = v*b)
    (h0 : |reducedResponse s w x 0-A| ≤ M)
    (h1 : |reducedResponse s w x t-(A+B*t)| ≤ M)
    (h2 : |reducedResponse s w x (2*t)-(A+B*(2*t))| ≤ M) :
    t^2*v*phi t b/2 ≤ M := by
  have hl := finite_spectral_lower s w x t b v ht.le hb hw hx hmass hmean
  have hd := reducedResponse_defect s w x t ht.le hx
  have he := midpoint_minimax
     (reducedResponse s w x 0-A)
     (reducedResponse s w x t-(A+B*t))
     (reducedResponse s w x (2*t)-(A+B*(2*t))) M
     (abs_le.mp h0).1 (abs_le.mp h1).2 (abs_le.mp h2).1
  have hmul := mul_le_mul_of_nonneg_left hl (sq_nonneg t)
  linarith

#print axioms inverse_response_remainder
#print axioms midpoint_kernel_identity
#print axioms tangent_remainder_identity
#print axioms tangent_lower
#print axioms tangent_strict
#print axioms finite_spectral_lower
#print axioms finite_hankel_gram
#print axioms midpoint_minimax
#print axioms shifted_chord_errors
#print axioms schur_scalar
#print axioms affine_dispersion
#print axioms landau_square
#print axioms anomaly_factor
#print axioms anomaly_SM
#print axioms thermal_counterexample
#print axioms thermal_mixture_bound
#print axioms exact_plaquette_pivots
#print axioms exact_plaquette_gap_enclosure
#print axioms exact_distinction
#print axioms exact_three_energy
#print axioms exact_rg_floor
#print axioms thermal_rational_example
#print axioms log_loss_bound
#print axioms wrong_exponential_bound
#print axioms localizing_diagonal_step
#print axioms graph_cycle_rank
#print axioms reducedResponse_defect
#print axioms finite_irreducible_distinction
end TFT.Core
