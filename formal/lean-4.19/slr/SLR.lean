import Mathlib.Tactic.Abel
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Algebra.Order.BigOperators.Group.Finset
namespace TFT.SLR
open Finset
theorem gaugeDifference (d A a : ℝ) : (d+a)-(A+a)=d-A := by ring
theorem inverseDifference {R : Type} [Ring R] (x y a b : R)
    (ha : a*x=1) (hb : y*b=1) : a-b = a*(y-x)*b := by
  rw [mul_sub, sub_mul, ha, one_mul, mul_assoc, hb, mul_one]
theorem inverseDerivative {R : Type} [Ring R] (k x dk dx : R)
    (hk : x*k=1) (hd : dk*x+k*dx=0) : dk = -(k*dx*k) := by
  have h := congrArg (fun z => z*k) hd
  simp only [add_mul, mul_assoc dk, hk, mul_one, zero_mul] at h
  exact eq_neg_of_add_eq_zero_left h

theorem filterThird (x : ℝ) : 4*x^2 ≤ (1+x^2)^2 := by
  nlinarith [sq_nonneg (1-x^2)]
theorem filterLoss (x : ℝ) : (1+x^2)^2-1 ≤ 2*x^2*(1+x^2)^2 := by
  nlinarith [sq_nonneg (x^2),sq_nonneg (x^3)]
theorem twoSite (a b : ℝ) (h : a=b) : a-b=0 := sub_eq_zero.mpr h
theorem vectorAlias (n : ℕ) (h : n=2) : n/2=1 := by subst n; decide
theorem scaling (e : ℝ) :
    36 * (1 / ((6*e)^2+5^2)) = 1/(e^2+(5/6)^2) := by
  have h : 0 < (6*e)^2+5^2 := by nlinarith [sq_nonneg (6*e)]
  have k : 0 < e^2+(5/6)^2 := by nlinarith [sq_nonneg e]
  field_simp
  ring

theorem amgmKernel (j l e : ℝ) : 2*j*l*e ≤ (j*e)^2+l^2 := by
  nlinarith [sq_nonneg (j*e-l)]

variable {ι : Type} (s : Finset ι) (w f p : ι → ℝ)
theorem integrateAffine (a b : ℝ) (hw : ∀ i ∈ s, 0 ≤ w i)
    (hn : ∑ i ∈ s, w i = 1)
    (h : ∀ i ∈ s, f i ≤ a+b*p i) :
    ∑ i ∈ s, w i*f i ≤ a+b*(∑ i ∈ s, w i*p i) := by
  calc
    _ ≤ ∑ i ∈ s, (w i*a+b*(w i*p i)) := by
      apply sum_le_sum
      intro i hi
      simpa only [mul_add, mul_left_comm b] using mul_le_mul_of_nonneg_left (h i hi) (hw i hi)
    _ = _ := by rw [sum_add_distrib, ← sum_mul, ← mul_sum, hn, one_mul]

theorem splitKernel (g c e l : ℝ) (hc : 0 ≤ c) (hg : 0 ≤ g) (he : g ≤ e)
    (hl : 0 < l) :
    1/(e^2+l^2) ≤ 1/(c^2+l^2) +
      (1/(g^2+l^2)-1/(c^2+l^2))*(if e ≤ c then 1 else 0) := by
  have h : 0 < l^2 := sq_pos_of_pos hl
  split
  · rw [mul_one, add_sub_cancel]
    exact one_div_le_one_div_of_le (by nlinarith [sq_nonneg g]) (by nlinarith)
  · rename_i hn
    rw [mul_zero, add_zero]
    exact one_div_le_one_div_of_le (by nlinarith [sq_nonneg c]) (by nlinarith)

theorem supportMargin (v u a b pv ps : ℝ) (ha : 0<a) (hb : a<b)
    (hv : v ≤ a+(b-a)*pv) (hs : a*ps ≤ u) :
    (v-a)/(b-a) - u/a ≤ pv-ps := by
  have h1 : (v-a)/(b-a) ≤ pv := (div_le_iff₀ (by linarith : 0<b-a)).2 (by nlinarith)
  have h2 : ps ≤ u/a := (le_div_iff₀ ha).2 (by nlinarith)
  exact sub_le_sub h1 h2

theorem obstruction (p B : ℕ → ℝ) (C α δ : ℝ) (hc : 0<C)
    (hp : ∀ n, δ ≤ p n) (ha : 0 < α)
    (h : ∀ n, α*n*p n ≤ C*B n) (n : ℕ) :
    (α*n*δ)/C ≤ B n := by
  apply (div_le_iff₀ hc).2
  rw [mul_comm (B n)]
  exact le_trans (mul_le_mul_of_nonneg_left (hp n)
    (mul_nonneg ha.le (Nat.cast_nonneg n))) (h n)

theorem persistence (pv ps : ℕ → ℝ) (N : ℕ) (δ : ℝ) (hd : 0 < δ)
    (hv : ∀ n ≥ N, ∃ v u a b : ℝ, 0<a ∧ a<b ∧ v ≤ a+(b-a)*pv n ∧
      a*ps n ≤ u ∧ δ ≤ (v-a)/(b-a)-u/a) :
    ∃ d : ℝ, 0<d ∧ ∀ n ≥ N, d ≤ pv n - ps n := by
  refine ⟨δ,hd,?_⟩
  intro n hn
  obtain ⟨v,u,a,b,ha,hb,h1,h2,h3⟩ := hv n hn
  exact le_trans h3 (supportMargin v u a b _ _ ha hb h1 h2)

theorem scalarKernel (c e l : ℝ) (he : 0 ≤ e) (hl : 0 < l) :
    (1/(c^2+l^2))*(if e ≤ c then (1:ℝ) else 0) ≤ 1/(e^2+l^2) := by
  have h := sq_pos_of_pos hl
  split
  · rw [mul_one]
    exact one_div_le_one_div_of_le (by nlinarith [sq_nonneg e]) (by nlinarith)
  · rw [mul_zero]
    exact (one_div_pos.mpr (by nlinarith [sq_nonneg e] : 0 < e^2+l^2)).le

theorem gapless (v u pv ps : ℝ)
    (hv : v ≤ (36:ℝ)/425+(36/25-36/425)*pv)
    (hs : (36:ℝ)/425*ps ≤ u) :
    ((425:ℝ)/36*v-1700/9*u-1)/16 ≤ pv-ps := by linarith

theorem uniformGapless (v u pv ps : ℕ → ℝ) (N : ℕ) (δ : ℝ) (hd : 0<δ)
    (hv : ∀ n ≥ N, v n ≤ (36:ℝ)/425+(36/25-36/425)*pv n)
    (hs : ∀ n ≥ N, (36:ℝ)/425*ps n ≤ u n)
    (h : ∀ n ≥ N, 36/425+δ ≤ v n-16*u n) :
    ∃ d : ℝ, 0<d ∧ ∀ n ≥ N, d ≤ pv n - ps n := by
  refine ⟨425/576*δ, by linarith, ?_⟩
  intro n hn
  linarith [gapless _ _ _ _ (hv n hn) (hs n hn), h n hn]

theorem markovMargin (A B c pv ps : ℝ) (hc : 0<c)
    (h : c^2*(1-pv) ≤ A) (k : ps ≤ c*B) :
    1-A/c^2-c*B ≤ pv-ps := by
  have t := (le_div_iff₀ (sq_pos_of_pos hc)).2
    (show (1-pv)*c^2 ≤ A by rw [mul_comm]; exact h)
  linarith

theorem momentThreshold (A B : ℝ) (hb : 0<B) (h : A*B^2 < 4/27) :
    0 < 1-A/(2/(3*B))^2-(2/(3*B))*B := by
  have h1 : A/(2/(3*B))^2 = A*9*B^2/4 := by field_simp; ring
  have h2 : (2/(3*B))*B = 2/3 := by field_simp; ring
  rw [h1,h2]
  linarith

theorem survival (m b r c y z : ℝ) (_hr : 0<r) (hc : 0<c)
    (hy : m-b/r ≤ y) (hm : 0 ≤ m-b/r) (hz : y^2 ≤ c*z) :
    (m-b/r)^2/c ≤ z := by
  apply (div_le_iff₀ hc).2
  nlinarith

theorem nearSaturation (y : ℝ) :
    (1+y^2)-2*y = (y-1)^2 := by ring

theorem twoBand (y : ℝ) (hy : y ≤ 1/2 ∨ 2 ≤ y) :
    1+y^2 ≤ 5*(y-1)^2 := by
  rcases hy with h|h <;> nlinarith

theorem schurEliminate {R : Type} [Ring R] (a b c d e x y f g : R)
    (hinv : e*d=1) (hf : a*x+b*y=f) (hg : c*x+d*y=g) :
    (a-b*e*c)*x=f-b*e*g := by
  rw [← hf, ← hg, mul_add, sub_mul]
  simp only [mul_assoc, ← mul_assoc e d, hinv, one_mul]
  abel

theorem normRecovery (t r j l m : ℝ) (hr : r ≠ 0) (hj : j ≠ 0)
    (hl : l ≠ 0) (hm : m ≠ 0) :
    (t*r/(j*l*m))*j*l*m/r=t := by field_simp; ring

theorem mixingExpansion (x : ℝ) :
    32/9*x*(x-4)*(x+3)*(x+5) = 32/9*(x^4+4*x^3-17*x^2-60*x) := by ring

theorem mixingSpectrum (x : ℝ) (h : x = -6 ∨ x = -5 ∨ x = -3 ∨ x = 0 ∨ x = 4) :
    32/9*x*(x-4)*(x+3)*(x+5) = if x = -6 then 640 else 0 := by
  rcases h with rfl|rfl|rfl|rfl|rfl <;> norm_num

theorem projectionVariance {R : Type} [Ring R] (P X : R) (h : P*P=P) :
    P*X*(1-P)*X*P=P*X*X*P-(P*X*P)*(P*X*P) := by
  rw [mul_sub, mul_one, sub_mul, sub_mul]
  simp only [mul_assoc, ← mul_assoc P P, h]

theorem tangent (y : ℝ) (hy : 0 ≤ y) :
    y^2/(1+y^2) ≤ 12/25 + 4/25*y := by
  apply (div_le_iff₀ (by nlinarith [sq_nonneg y] : 0<1+y^2)).2
  nlinarith [mul_nonneg (sq_nonneg (y-2)) (show 0 ≤ 4*y+3 by linarith)]

theorem tangentBand (y : ℝ) (hy : 0 ≤ y) :
    y^2/(1+y^2) ≤ 1/17 + (12/25-1/17)*(if 1/4 ≤ y then (1:ℝ) else 0) + 4/25*y := by
  split
  · linarith [tangent y hy]
  · have h : y^2/(1+y^2) ≤ 1/17 := by
      apply (div_le_iff₀ (by nlinarith [sq_nonneg y] : 0<1+y^2)).2
      nlinarith
    linarith

theorem tangentMean (y : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i)
    (hn : ∑ i ∈ s, w i = 1) (hy : ∀ i ∈ s, 0 ≤ y i) :
    ∑ i ∈ s, w i*(y i^2/(1+y i^2)) ≤ 1/17 +
      (12/25-1/17)*(∑ i ∈ s, w i*(if 1/4 ≤ y i then (1:ℝ) else 0)) +
      4/25*(∑ i ∈ s, w i*y i) := by
  have h := integrateAffine s w (fun i => y i^2/(1+y i^2)-4/25*y i)
    (fun i => if 1/4 ≤ y i then (1:ℝ) else 0) (1/17) (12/25-1/17)
    hw hn (fun i hi => sub_le_iff_le_add.mpr (tangentBand _ (hy i hi)))
  simp only [mul_sub, sum_sub_distrib, mul_left_comm _ (4/25 : ℝ), ← mul_sum] at h
  exact sub_le_iff_le_add.mp h

theorem tangentMargin (v u B pv ps : ℝ)
    (hv : 25/36*v ≤ 1/17+(12/25-1/17)*pv+2/15*B)
    (hs : 36/425*ps ≤ u) :
    (25/36*v-1/17-2/15*B)/(12/25-1/17)-425/36*u ≤ pv-ps := by norm_num at *; linarith

theorem finiteVariance (x : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i)
    (ha : 0 < ∑ i ∈ s, w i) :
    (∑ i ∈ s, w i*x i)^2 ≤ (∑ i ∈ s, w i)*(∑ i ∈ s, w i*x i^2) := by
  let a := ∑ i ∈ s, w i
  let b := ∑ i ∈ s, w i*x i
  have h : 0 ≤ ∑ i ∈ s, (a^2*(w i*x i^2)-2*a*b*(w i*x i)+b^2*w i) := by
    apply sum_nonneg
    intro i hi
    convert mul_nonneg (hw i hi) (sq_nonneg (a*x i-b)) using 1
    ring
  rw [sum_add_distrib,sum_sub_distrib, ← mul_sum, ← mul_sum, ← mul_sum] at h
  change 0 ≤ a^2*_ - 2*a*b*b + b^2*a at h
  apply le_of_mul_le_mul_left _ ha
  change a*b^2 ≤ a*(a*_)
  linarith

theorem reciprocalMean (x : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i)
    (hn : ∑ i ∈ s, w i = 1) (hx : ∀ i ∈ s, 0 < x i)
    (ha : 0 < ∑ i ∈ s, w i*x i) :
    1/(∑ i ∈ s, w i*x i) ≤ ∑ i ∈ s, w i/x i := by
  let a := ∑ i ∈ s, w i*x i
  have h : 0 ≤ ∑ i ∈ s, (w i*x i-2*a*w i+a^2*(w i/x i)) := by
    apply sum_nonneg
    intro i hi
    have hh := hx i hi
    convert div_nonneg (mul_nonneg (hw i hi) (sq_nonneg (x i-a))) hh.le using 1
    field_simp
    ring
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hn] at h
  apply (div_le_iff₀ ha).2
  apply le_of_mul_le_mul_left _ ha
  change 0 ≤ a-2*a*1+a^2*_ at h
  change a*1 ≤ a*(_*a)
  linarith

theorem schurResponse {R : Type} [Ring R] (l r e c x y g : R)
    (h : y=e*(g-c*x)) :
    l*x+r*y=(l-r*e*c)*x+r*e*g := by
  rw [h,mul_sub,sub_mul,mul_sub]
  simp only [mul_assoc]
  abel

theorem uniformTangent (v u B pv ps : ℕ → ℝ) (N : ℕ) (d : ℝ) (hd : 0<d)
    (hv : ∀ n ≥ N, 25/36*v n ≤ 1/17+(12/25-1/17)*pv n+2/15*B n)
    (hs : ∀ n ≥ N, 36/425*ps n ≤ u n)
    (h : ∀ n ≥ N, 1/17+d ≤ 25/36*v n-2/15*B n-(12/25-1/17)*(425/36)*u n) :
    ∀ n ≥ N, 0 < d/(12/25-1/17) ∧ d/(12/25-1/17) ≤ pv n-ps n := by
  intro n hn
  constructor
  · exact div_pos hd (by norm_num)
  · apply (div_le_iff₀ (by norm_num : (0:ℝ)<12/25-1/17)).2; linarith [hv n hn,hs n hn,h n hn]
theorem twoPole (x : ℝ) :
    (1/(1+x^2)+2/(4+x^2))*((1+x^2)*(4+x^2)/(6+3*x^2)) = 1 := by
  have ha : 0 < 1+x^2 := by nlinarith [sq_nonneg x]
  have hb : 0 < 4+x^2 := by nlinarith [sq_nonneg x]
  have hc : 0 < 6+3*x^2 := by nlinarith [sq_nonneg x]
  field_simp
  ring

theorem taylorRemainder (x : ℝ) :
    (1+x^2)*(4+x^2)/(6+3*x^2) = 2/3+x^2/2-x^4/12+x^6/(4*(6+3*x^2)) := by
  have hc : 0 < 6+3*x^2 := by nlinarith [sq_nonneg x]
  field_simp
  ring

theorem invariantRange {R : Type} [Ring R] (p h x : R) (hc : p*h=h*p)
    (hx : p*x=x) : p*(h*x)=h*x := by rw [← mul_assoc, hc, mul_assoc, hx]

theorem quarticSign (a b c h : ℝ) (ha : 0<a) (hk : b^2 ≤ a*c) :
    -(h^4)*(a*c-b^2)/(2*a^3) ≤ 0 := by
  exact div_nonpos_of_nonpos_of_nonneg
    (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr (by positivity)) (sub_nonneg.mpr hk))
    (by positivity)

theorem scalarMean (y : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i)
    (hy : ∀ i ∈ s, 0 ≤ y i) :
    (1/17:ℝ)*(∑ i ∈ s, w i*(if 1/4 ≤ y i then (1:ℝ) else 0)) ≤
      ∑ i ∈ s, w i*(y i^2/(1+y i^2)) := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [mul_left_comm]
  apply mul_le_mul_of_nonneg_left _ (hw i hi)
  have h := hy i hi
  have hp : 0 < 1+y i^2 := by nlinarith [sq_nonneg (y i)]
  apply (le_div_iff₀ hp).2
  split <;> nlinarith [sq_nonneg (y i)]

noncomputable def mass (z : ι → ℝ) := ∑ i ∈ s, w i*(if 1/4 ≤ z i then (1:ℝ) else 0)
noncomputable def response (z : ι → ℝ) := ∑ i ∈ s, w i*(z i^2/(1+z i^2))

theorem finiteComparison {κ : Type} (t : Finset κ) (q x : κ → ℝ) (y : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hn : ∑ i ∈ s, w i = 1)
    (hy : ∀ i ∈ s, 0 ≤ y i) (hq : ∀ i ∈ t, 0 ≤ q i)
    (hx : ∀ i ∈ t, 0 ≤ x i) (v u B : ℝ)
    (hv : 25/36*v ≤ response s w y) (hs : response t q x ≤ 25/36*u)
    (hB : ∑ i ∈ s, w i*y i ≤ 5/6*B) :
    (25/36*v-1/17-2/15*B)/(12/25-1/17)-425/36*u ≤ mass s w y-mass t q x := by
  apply tangentMargin
  · unfold mass
    unfold response at hv
    linarith [tangentMean s w y hw hn hy]
  · unfold mass
    unfold response at hs
    linarith [scalarMean t q x hq hx]

theorem witness (q r x : ℝ) (h : q ≤ x+r) (hx : 0 ≤ x) :
    (max (q-r) 0)^2 ≤ x^2 := by
  have h1 : max (q-r) 0 ≤ x := max_le (by linarith) hx
  nlinarith [le_max_right (q-r) 0]

theorem scaledResponse (j l e : ℝ) (hj : 0<j) (hl : 0<l) :
    j^2 * (1/((j*e)^2+l^2)) = 1/(e^2+(l/j)^2) := by
  have h : 0 < (j*e)^2+l^2 := by positivity
  have k : 0 < e^2+(l/j)^2 := by positivity
  field_simp
  ring

theorem normalizedWeight (e : ι → ℝ) (h : ∑ i ∈ s, w i*e i ≠ 0) :
    ∑ i ∈ s, (w i*e i)/(∑ k ∈ s, w k*e k) = 1 := by
  simp only [div_eq_mul_inv, ← Finset.sum_mul, mul_inv_cancel₀ h]

theorem phaseSquare (n n₀ k t : ℝ) (h : 0 < k) :
    n*t-(n-n₀)^2/(2*k)=n₀*t+k*t^2/2-(n-n₀-k*t)^2/(2*k) := by
  field_simp
  ring

theorem relativeOrder (a b e : ℝ) (h : |b-a| ≤ e*a) :
    (1-e)*a ≤ b ∧ b ≤ (1+e)*a := by
  obtain ⟨hl,hr⟩ := abs_le.mp h
  constructor <;> linarith

theorem ward (a b j l : ℝ) (h : a*b=l*j) : a^2*b^2=l^2*j^2 := by
  rw [← mul_pow,h,mul_pow]

theorem probeDifference (pv ps lo hi : ℝ) (h : lo ≤ pv) (k : ps ≤ hi) :
    lo-hi ≤ pv-ps := sub_le_sub h k
end TFT.SLR
#print axioms TFT.SLR.gaugeDifference
#print axioms TFT.SLR.inverseDifference
#print axioms TFT.SLR.inverseDerivative
#print axioms TFT.SLR.filterThird
#print axioms TFT.SLR.filterLoss
#print axioms TFT.SLR.twoSite
#print axioms TFT.SLR.vectorAlias
#print axioms TFT.SLR.scaling
#print axioms TFT.SLR.amgmKernel
#print axioms TFT.SLR.integrateAffine
#print axioms TFT.SLR.splitKernel
#print axioms TFT.SLR.supportMargin
#print axioms TFT.SLR.obstruction
#print axioms TFT.SLR.persistence
#print axioms TFT.SLR.scalarKernel
#print axioms TFT.SLR.gapless
#print axioms TFT.SLR.uniformGapless
#print axioms TFT.SLR.markovMargin
#print axioms TFT.SLR.momentThreshold
#print axioms TFT.SLR.survival
#print axioms TFT.SLR.nearSaturation
#print axioms TFT.SLR.twoBand
#print axioms TFT.SLR.schurEliminate
#print axioms TFT.SLR.normRecovery
#print axioms TFT.SLR.mixingExpansion
#print axioms TFT.SLR.mixingSpectrum
#print axioms TFT.SLR.projectionVariance
#print axioms TFT.SLR.tangent
#print axioms TFT.SLR.tangentBand
#print axioms TFT.SLR.tangentMean
#print axioms TFT.SLR.tangentMargin
#print axioms TFT.SLR.finiteVariance
#print axioms TFT.SLR.reciprocalMean
#print axioms TFT.SLR.schurResponse
#print axioms TFT.SLR.uniformTangent
#print axioms TFT.SLR.twoPole
#print axioms TFT.SLR.taylorRemainder
#print axioms TFT.SLR.invariantRange
#print axioms TFT.SLR.quarticSign
#print axioms TFT.SLR.scalarMean
#print axioms TFT.SLR.finiteComparison
#print axioms TFT.SLR.witness
#print axioms TFT.SLR.scaledResponse
#print axioms TFT.SLR.normalizedWeight
#print axioms TFT.SLR.phaseSquare
#print axioms TFT.SLR.relativeOrder
#print axioms TFT.SLR.ward
#print axioms TFT.SLR.probeDifference
