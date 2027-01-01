import Mathlib.Tactic.Abel
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

namespace TFT.SLR612
open Finset

theorem trialEnergy :
    ((-4-(1:ℝ)/16-1)/(1+1/16)-((2+1/16)/(1+1/16))^2)/2-4 =
      -4-1233/289 := by norm_num

theorem firstMoment (x e m : ℝ) (hx : -12 ≤ x) (he : x ≤ e)
    (ht : e ≤ -4-1233/289) (hs : m = -4/3*(x+4)) :
    1644/289 ≤ m ∧ m ≤ 32/3 := by constructor <;> linarith

theorem thirdMoment (x u r : ℝ) (hx : x ≤ 4*217) (hu : u ≤ 16^2+2*64)
    (hr : 0 ≤ r) : x+r*u ≤ 868+384*r := by nlinarith

theorem localJacobi {R : Type} [Ring R] (a b p : R) (h : a*p=p*a) :
    a*(p*b-b*p)-(p*b-b*p)*a = p*(a*b-b*a)-(a*b-b*a)*p := by
  simp only [mul_sub, sub_mul, mul_assoc]
  rw [← mul_assoc a p, h, mul_assoc]
  abel

theorem groundCommutator {R : Type} [Ring R] (p h v : R)
    (a : p*h=0) (b : h*p=0) :
    p*(v*(h*v-v*h)-(h*v-v*h)*v)*p = p*v*h*v*p+p*v*h*v*p := by
  simp only [sub_mul, mul_sub, mul_assoc, b, mul_zero, ← mul_assoc p h, a, zero_mul]
  abel

theorem tail {ι : Type} (s : Finset ι) (w E : ι → ℝ) (R : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (he : ∀ i ∈ s, 0 ≤ E i) (hr : 0 < R) :
    R^2*((∑ i ∈ s, w i*E i)-(∑ i ∈ s, if E i ≤ R then w i*E i else 0))
      ≤ ∑ i ∈ s, w i*E i^3 := by
  rw [← sum_sub_distrib, mul_sum]
  apply sum_le_sum
  intro i hi
  have h := hw i hi
  have he' := he i hi
  split
  · rw [sub_self, mul_zero]
    exact mul_nonneg h (pow_nonneg he' 3)
  · rename_i hg
    rw [sub_zero]
    have hp : R^2 ≤ E i^2 := by nlinarith
    nlinarith [mul_le_mul_of_nonneg_left hp (mul_nonneg h he')]

theorem halfMass (m t b R : ℝ) (hm : 1644/289 ≤ m)
    (hr : 0 < R) (ht : R^2*(m-t) ≤ b)
    (hb : 2*b ≤ R^2*(1644/289)) : 1/2 ≤ t/m := by
  apply (le_div_iff₀ (show 0 < m by linarith)).2
  apply le_of_mul_le_mul_left _ (sq_pos_of_pos hr)
  nlinarith [mul_le_mul_of_nonneg_left hm (sq_nonneg R)]

theorem radii :
    (2*(868+384*9:ℝ) ≤ 39^2*(1644/289)) ∧
    (2*(868+384*64:ℝ) ≤ 95^2*(1644/289)) := by norm_num

theorem uniform (m t : ℕ → ℝ) (R b : ℝ) (hr : 0 < R)
    (hm : ∀ n ≥ 3, 1644/289 ≤ m n)
    (ht : ∀ n ≥ 3, R^2*(m n-t n) ≤ b)
    (hb : 2*b ≤ R^2*(1644/289)) :
    ∀ n ≥ 3, 1/2 ≤ t n/m n := by
  intro n hn
  exact halfMass _ _ _ _ (hm n hn) hr (ht n hn) hb

theorem distinctSpin {R : Type} [Ring R] (c v s : R) (hv : v*c=2*v)
    (hs : c*s=0) : 2*(v*s)=0 := by
  rw [← mul_assoc, ← hv, mul_assoc, hs, mul_zero]

theorem fixedCutoffCounterexample :
    (1644/289:ℝ) ≤ 6 ∧ (6:ℝ) ≤ 32/3 ∧ (6:ℝ)*4^2 ≤ 868 ∧ (10:ℝ)/3 < 4 := by
  norm_num
end TFT.SLR612
#print axioms TFT.SLR612.trialEnergy
#print axioms TFT.SLR612.firstMoment
#print axioms TFT.SLR612.thirdMoment
#print axioms TFT.SLR612.localJacobi
#print axioms TFT.SLR612.groundCommutator
#print axioms TFT.SLR612.tail
#print axioms TFT.SLR612.halfMass
#print axioms TFT.SLR612.radii
#print axioms TFT.SLR612.uniform
#print axioms TFT.SLR612.distinctSpin
#print axioms TFT.SLR612.fixedCutoffCounterexample
