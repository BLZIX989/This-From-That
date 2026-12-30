import Mathlib

set_option linter.unusedSectionVars false
set_option exponentiation.threshold 10000
open scoped BigOperators
open Finset
namespace TFT.C36

abbrev R := ZMod 4
variable {V E : Type*} [Fintype V] [Fintype E] [DecidableEq V] [DecidableEq E]

def delta (v : V) : V → R := fun w => if w = v then 1 else 0

def incidence (src dst : E → V) (e : E) (v : V) : R :=
  delta (dst e) v - delta (src e) v

def divMap (src dst : E → V) : (E → R) →ₗ[R] (V → R) where
  toFun f v := ∑ e : E, f e * incidence src dst e v
  map_add' f g := by
    ext v
    simp [Pi.add_apply, add_mul, sum_add_distrib]
  map_smul' c f := by
    ext v
    simp [Pi.smul_apply, smul_eq_mul, mul_assoc, mul_sum]

theorem total_divergence_zero (src dst : E → V) (f : E → R) :
    ∑ v : V, divMap src dst f v = 0 := by
  change ∑ v : V, ∑ e : E, f e * incidence src dst e v = 0
  rw [sum_comm]
  apply sum_eq_zero
  intro e _
  rw [← mul_sum]
  simp [incidence, delta, sum_sub_distrib]

theorem div_single (src dst : E → V) (e : E) :
    divMap src dst (Pi.single e (1 : R)) = delta (dst e) - delta (src e) := by
  ext v
  change ∑ i : E, (Pi.single e (1 : R) : E → R) i * incidence src dst i v = _
  simp [Pi.single_apply, incidence, Pi.sub_apply]

inductive Reach (src dst : E → V) (r : V) : V → Prop
  | root : Reach src dst r r
  | forward {e : E} : Reach src dst r (src e) → Reach src dst r (dst e)
  | backward {e : E} : Reach src dst r (dst e) → Reach src dst r (src e)

theorem reach_flow (src dst : E → V) (r v : V) (h : Reach src dst r v) :
    ∃ f : E → R, divMap src dst f = delta v - delta r := by
  induction h with
  | root => exact ⟨0, by simp⟩
  | @forward e _ ih =>
    obtain ⟨f, hf⟩ := ih
    refine ⟨f + Pi.single e 1, ?_⟩
    rw [map_add, hf, div_single]
    ext w
    simp only [Pi.add_apply, Pi.sub_apply]
    ring
  | @backward e _ ih =>
    obtain ⟨f, hf⟩ := ih
    refine ⟨f - Pi.single e 1, ?_⟩
    rw [map_sub, hf, div_single]
    ext w
    simp only [Pi.add_apply, Pi.sub_apply]
    ring

def redMap (src dst : E → V) (r : V) :
    (E → R) →ₗ[R] ({v : V // v ≠ r} → R) where
  toFun f v := divMap src dst f v.1
  map_add' f g := by ext v; simp
  map_smul' c f := by ext v; simp

theorem red_zero_iff (src dst : E → V) (r : V) (f : E → R) :
    redMap src dst r f = 0 ↔ divMap src dst f = 0 := by
  constructor
  · intro h
    have hn : ∀ v : V, v ≠ r → divMap src dst f v = 0 := by
      intro v hv
      exact congrFun h ⟨v, hv⟩
    have hr : divMap src dst f r = 0 := by
      have hh := total_divergence_zero src dst f
      rw [sum_eq_single r] at hh
      · exact hh
      · intro b _ hb; exact hn b hb
      · simp
    ext v
    by_cases hv : v = r
    · subst v; exact hr
    · exact hn v hv
  · intro h
    ext v
    exact congrFun h v.1

theorem red_surjective (src dst : E → V) (r : V)
    (hc : ∀ v, Reach src dst r v) :
    Function.Surjective (redMap src dst r) := by
  classical
  let path : {v : V // v ≠ r} → E → R :=
    fun v => Classical.choose (reach_flow src dst r v.1 (hc v.1))
  have hpath : ∀ v : {v : V // v ≠ r},
      redMap src dst r (path v) = Pi.single v 1 := by
    intro v
    ext w
    change divMap src dst (path v) w.1 = _
    rw [Classical.choose_spec (reach_flow src dst r v.1 (hc v.1))]
    simp only [Pi.sub_apply, delta, Pi.single_apply, w.property, if_false, sub_zero]
    congr 1
    exact propext Subtype.ext_iff.symm
  intro y
  refine ⟨∑ v : {v : V // v ≠ r}, y v • path v, ?_⟩
  rw [map_sum]
  simp_rw [map_smul, hpath]
  ext w
  simp [Finset.sum_apply, Pi.smul_apply, smul_eq_mul, Pi.single_apply]

noncomputable def kernelProdEquiv (L : (E → R) →ₗ[R] ({v : V // v ≠ r} → R))
    (hs : Function.Surjective L) :
    (E → R) ≃ ({f : E → R // L f = 0} × ({v : V // v ≠ r} → R)) := by
  classical
  let q := fun y => Classical.choose (hs y)
  have hq : ∀ y, L (q y) = y := fun y => Classical.choose_spec (hs y)
  exact
    { toFun := fun f => (⟨f-q (L f), by rw [map_sub, hq, sub_self]⟩, L f)
      invFun := fun p => p.1.1 + q p.2
      left_inv := by intro f; simp
      right_inv := by
        intro p
        rcases p with ⟨⟨f,hf⟩,y⟩
        have hy : L (f + q y) = y := by rw [map_add, hf, hq, zero_add]
        apply Prod.ext
        · apply Subtype.ext
          change f + q y - q (L (f + q y)) = f
          rw [hy, add_sub_cancel_right]
        · exact hy }

noncomputable def neutralEquivRed (src dst : E → V) (r : V) :
    {f : E → R // divMap src dst f = 0} ≃
      {f : E → R // redMap src dst r f = 0} where
  toFun f := ⟨f.1, (red_zero_iff src dst r f.1).mpr f.2⟩
  invFun f := ⟨f.1, (red_zero_iff src dst r f.1).mp f.2⟩
  left_inv := by intro f; rfl
  right_inv := by intro f; rfl

theorem neutral_count (src dst : E → V) (r : V) (hc : ∀ v, Reach src dst r v)
    (hsize : Fintype.card V - 1 ≤ Fintype.card E) :
    Fintype.card {f : E → R // divMap src dst f = 0} =
      4 ^ (Fintype.card E - (Fintype.card V - 1)) := by
  classical
  have h := Fintype.card_congr (kernelProdEquiv (redMap src dst r) (red_surjective src dst r hc))
  rw [Fintype.card_prod, Fintype.card_fun, Fintype.card_fun, ZMod.card] at h
  have hv : Fintype.card {v : V // v ≠ r} = Fintype.card V - 1 := by
    simp
  rw [hv] at h
  have he := Fintype.card_congr (neutralEquivRed src dst r)
  rw [he]
  have hpower : (4 : ℕ) ^ Fintype.card E =
      4 ^ (Fintype.card E - (Fintype.card V - 1)) * 4 ^ (Fintype.card V - 1) := by
    rw [← pow_add, Nat.sub_add_cancel hsize]
  exact Nat.eq_of_mul_eq_mul_right (by positivity) (h.symm.trans hpower)

theorem benchmark_exponent : (19140 : ℕ) - (9570 - 1) = 9571 := by norm_num

/-- Explicit size-matched periodic benchmark: two edge directions, steps 1 and 87. -/
abbrev BV := Fin 9570
abbrev BE := BV × Bool

def bsrc (e : BE) : BV := e.1

def bdst (e : BE) : BV := if e.2 then e.1 + 87 else e.1 + 1

theorem benchmark_connected (v : BV) : Reach bsrc bdst 0 v := by
  have hh : ∀ n : ℕ, ∀ hn : n < 9570, Reach bsrc bdst 0 ⟨n,hn⟩ := by
    intro n
    induction n with
    | zero => intro hn; exact Reach.root
    | succ n ih =>
      intro hn
      have hlt : n < 9570 := by omega
      let e : BE := (⟨n,hlt⟩,false)
      have hr : Reach bsrc bdst 0 (bsrc e) := ih hlt
      have he := Reach.forward hr
      have heq : bdst e = (⟨n+1,hn⟩ : BV) := by
        apply Fin.ext
        simp [bdst,e,Fin.val_add,Nat.mod_eq_of_lt hn]
      rw [heq] at he
      exact he
  exact hh v.val v.isLt

theorem exact_benchmark_count :
    Fintype.card {f : BE → R // divMap bsrc bdst f = 0} = 4 ^ 9571 := by
  have h := neutral_count bsrc bdst 0 benchmark_connected (by
    simp only [Fintype.card_prod,Fintype.card_fin,Fintype.card_bool]; omega)
  simp only [Fintype.card_prod,Fintype.card_fin,Fintype.card_bool] at h
  exact h

def squareFlux (v : BV) : BE → R :=
  Pi.single (v,false) 1 + Pi.single (v+1,true) 1 -
    Pi.single (v+87,false) 1 - Pi.single (v,true) 1

theorem square_flux_neutral (v : BV) : divMap bsrc bdst (squareFlux v) = 0 := by
  unfold squareFlux
  rw [map_sub, map_sub, map_add]
  simp only [div_single, bsrc, bdst, Bool.false_eq_true, if_false, if_true]
  have he : v + 1 + 87 = v + 87 + 1 := by
    rw [add_assoc, add_comm (1 : BV) 87, ← add_assoc]
  rw [he]
  ext w
  simp only [Pi.add_apply,Pi.sub_apply,Pi.zero_apply]
  ring

theorem neutral_shift (src dst : E → V) (f c : E → R)
    (hf : divMap src dst f = 0) (hc : divMap src dst c = 0) :
    divMap src dst (f+c) = 0 := by rw [map_add,hf,hc,zero_add]

theorem neutral_shift_inverse (src dst : E → V) (f c : E → R)
    (hf : divMap src dst f = 0) (hc : divMap src dst c = 0) :
    divMap src dst (f-c) = 0 := by rw [map_sub,hf,hc,sub_zero]

end TFT.C36

#print axioms TFT.C36.total_divergence_zero
#print axioms TFT.C36.div_single
#print axioms TFT.C36.reach_flow
#print axioms TFT.C36.red_zero_iff
#print axioms TFT.C36.red_surjective
#print axioms TFT.C36.kernelProdEquiv
#print axioms TFT.C36.neutralEquivRed
#print axioms TFT.C36.neutral_count
#print axioms TFT.C36.benchmark_exponent

#print axioms TFT.C36.benchmark_connected
#print axioms TFT.C36.exact_benchmark_count
#print axioms TFT.C36.square_flux_neutral
#print axioms TFT.C36.neutral_shift
#print axioms TFT.C36.neutral_shift_inverse
