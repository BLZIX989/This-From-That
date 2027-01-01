import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

namespace TFT.SLR613
open Finset

theorem square (e z f x : ℝ) (hz : 0 < z) :
    e*f^2/(e^2+z^2) - e*(2*f*x-(e^2+z^2)*x^2) =
    e*(f-(e^2+z^2)*x)^2/(e^2+z^2) := by
  have h : 0 < e^2+z^2 := by nlinarith [sq_nonneg e]
  field_simp
  ring

theorem penalty (e z r : ℝ) (he : 0 ≤ e) (hz : 0 < z) :
    0 ≤ e*r^2/(e^2+z^2) ∧ e*r^2/(e^2+z^2) ≤ r^2/(2*z) := by
  have h : 0 < e^2+z^2 := by nlinarith [sq_nonneg e]
  constructor
  · exact div_nonneg (mul_nonneg he (sq_nonneg r)) h.le
  · apply (div_le_div_iff₀ h (by linarith : 0<2*z)).2
    nlinarith [mul_nonneg (sq_nonneg r) (sq_nonneg (e-z))]

theorem finiteBracket {ι : Type} (s : Finset ι) (e f x : ι → ℝ) (z : ℝ)
    (he : ∀ i ∈ s, 0 ≤ e i) (hz : 0 < z) :
    let T := ∑ i ∈ s, e i*f i^2/(e i^2+z^2)
    let Q := ∑ i ∈ s, e i*(2*f i*x i-(e i^2+z^2)*x i^2)
    Q ≤ T ∧ T-Q ≤ ∑ i ∈ s, (f i-(e i^2+z^2)*x i)^2/(2*z) := by
  dsimp only
  constructor
  · apply sub_nonneg.mp
    rw [← sum_sub_distrib]
    apply sum_nonneg
    intro i hi
    rw [square _ _ _ _ hz]
    exact (penalty _ _ _ (he i hi) hz).1
  · rw [← sum_sub_distrib]
    apply sum_le_sum
    intro i hi
    rw [square _ _ _ _ hz]
    exact (penalty _ _ _ (he i hi) hz).2

theorem paired (v s qv qs w pv ps : ℝ)
    (hv : qv ≤ v) (hs : s ≤ qs+w)
    (h1 : v ≤ 36/425+(36/25-36/425)*pv) (h2 : 36/425*ps ≤ s) :
    425/576*(qv-16*(qs+w)-36/425) ≤ pv-ps := by linarith

theorem persistence (v s qv qs w pv ps : ℕ → ℝ) (N : ℕ) (d : ℝ) (hd : 0<d)
    (hv : ∀ n ≥ N, qv n ≤ v n) (hs : ∀ n ≥ N, s n ≤ qs n+w n)
    (h1 : ∀ n ≥ N, v n ≤ 36/425+(36/25-36/425)*pv n)
    (h2 : ∀ n ≥ N, 36/425*ps n ≤ s n)
    (h : ∀ n ≥ N, 36/425+d ≤ qv n-16*(qs n+w n)) :
    ∃ b : ℝ, 0<b ∧ ∀ n ≥ N, b ≤ pv n-ps n := by
  refine ⟨425/576*d, by linarith, ?_⟩
  intro n hn
  linarith [paired _ _ _ _ _ _ _ (hv n hn) (hs n hn) (h1 n hn) (h2 n hn), h n hn]

theorem weightedPenalty (e z r : ℝ) (he : 0 ≤ e) (hz : 0 < z) :
    e*r^2/(e^2+z^2) ≤ e*r^2/z^2 := by
  exact div_le_div_of_nonneg_left (mul_nonneg he (sq_nonneg r)) (sq_pos_of_pos hz)
    (by linarith [sq_nonneg e])

theorem constantTrial (a b z : ℝ) (ha : 0 < a) (hb : 0 ≤ b) (hz : 0 < z) :
    let t := a/(b+z^2*a)
    2*t-(a+z^2)*t^2+(1-2*(a+z^2)*t+(b+2*z^2*a+z^4)*t^2)/z^2 =
      (1-a^2/(b+z^2*a))/z^2 := by
  dsimp only
  have hp : 0 < b+z^2*a := add_pos_of_nonneg_of_pos hb (mul_pos (sq_pos_of_pos hz) ha)
  field_simp
  ring
end TFT.SLR613
#print axioms TFT.SLR613.square
#print axioms TFT.SLR613.penalty
#print axioms TFT.SLR613.finiteBracket
#print axioms TFT.SLR613.paired
#print axioms TFT.SLR613.persistence
#print axioms TFT.SLR613.weightedPenalty
#print axioms TFT.SLR613.constantTrial
