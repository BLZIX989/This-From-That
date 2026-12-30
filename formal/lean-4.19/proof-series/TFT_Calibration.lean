/- TFT-CAL-001. Lean 4.19.0, core only. No Mathlib, no external axioms,
   no native_decide. Calibration is stated as exact integer odds. -/
import Lean

set_option maxRecDepth 100000
set_option maxHeartbeats 0

namespace TFT.Calibration

/-- A nonempty viable/inviable split does not determine its odds:
    strictly positive constant weights in each class can realize
    any prescribed positive rational odds u/v. -/
theorem arbitrary_positive_odds (m n u v : Nat)
    (hm : 0 < m) (hn : 0 < n) (hu : 0 < u) (hv : 0 < v) :
    ∃ a c : Nat, 0 < a ∧ 0 < c ∧ v * (m * a) = u * (n * c) := by
  refine ⟨u*n, v*m, Nat.mul_pos hu hn, Nat.mul_pos hv hm, ?_⟩
  ac_rfl

/-- An exact lower bound for summed weights from a pointwise bound. -/
theorem sum_lower (a : Nat) (xs : List Nat)
    (h : ∀ x ∈ xs, a ≤ x) : xs.length * a ≤ xs.sum := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    have hx : a ≤ x := h x (List.mem_cons_self)
    have ht := ih (fun y hy => h y (List.mem_cons_of_mem x hy))
    rw [List.length_cons, Nat.add_mul, Nat.one_mul, List.sum_cons]
    omega

/-- An exact upper bound for summed weights from a pointwise bound. -/
theorem sum_upper (c : Nat) (xs : List Nat)
    (h : ∀ x ∈ xs, x ≤ c) : xs.sum ≤ xs.length * c := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    have hx : x ≤ c := h x (List.mem_cons_self)
    have ht := ih (fun y hy => h y (List.mem_cons_of_mem x hy))
    rw [List.length_cons, Nat.add_mul, Nat.one_mul, List.sum_cons]
    omega

/-- Sharp worst-case calibration bound, with target odds u/v.
    In a finite ensemble, common denominators of rational weights
    may be cleared. -/
theorem uniform_bounds_select (good bad : List Nat) (a c u v : Nat)
    (hg : ∀ x ∈ good, a ≤ x) (hb : ∀ x ∈ bad, x ≤ c)
    (threshold : u * (bad.length * c) ≤ v * (good.length * a)) :
    u * bad.sum ≤ v * good.sum := by
  exact Nat.le_trans (Nat.mul_le_mul_left u (sum_upper c bad hb))
    (Nat.le_trans threshold (Nat.mul_le_mul_left v (sum_lower a good hg)))

/-- Equality witnesses show that the uniform bound cannot be improved
    given only class sizes and individual weight bounds. -/
theorem sum_constant (m a : Nat) : (List.replicate m a).sum = m*a := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [List.replicate_succ, List.sum_cons, ih, Nat.succ_mul]
    omega

theorem bound_sharp (m n a c : Nat) :
    ∃ good bad : List Nat,
    good.length = m ∧ bad.length = n ∧
    (∀ x ∈ good, a ≤ x) ∧ (∀ x ∈ bad, x ≤ c) ∧
    good.sum = m*a ∧ bad.sum = n*c := by
  refine ⟨List.replicate m a, List.replicate n c, by simp, by simp,
    ?_, ?_, sum_constant m a, sum_constant n c⟩
  · intro x hx
    have he := (List.mem_replicate.mp hx).2
    omega
  · intro x hx
    have he := (List.mem_replicate.mp hx).2
    omega

/-- Conversion between odds and a rational probability threshold:
    p/q, 0 <= p <= q. The posterior denominator must be positive
    for the probability interpretation. -/
theorem odds_probability_equiv (g b p q : Nat) (hpq : p ≤ q) :
    p * b ≤ (q-p)*g ↔ p*(g+b) ≤ q*g := by
  have h := Nat.sub_add_cancel hpq
  have he : (q-p)*g+p*g = q*g := by
    rw [← Nat.add_mul, h]
  rw [Nat.mul_add]
  omega

/-- Independent blocks multiply the exact rational odds ratio.
    This lemma lifts cross-multiplied order to powers. -/
theorem ratio_pow_le (a b c d k : Nat) (h : a*d ≤ c*b) :
    a^k*d^k ≤ c^k*b^k := by
  simpa only [Nat.mul_pow] using Nat.pow_le_pow_left h k

/-- Transfer a lower rational bracket to a threshold for k blocks. -/
theorem lower_bracket_threshold (num den lo scale t k : Nat)
    (hs : 0 < scale)
    (hlo : lo*den ≤ num*scale)
    (hcut : t*scale^k ≤ lo^k) :
    t*den^k ≤ num^k := by
  have h1 := ratio_pow_le lo scale num den k hlo
  have h2 := Nat.mul_le_mul_right (den^k) hcut
  have he : (t*scale^k)*den^k = (t*den^k)*scale^k := by ac_rfl
  rw [he] at h2
  exact Nat.le_of_mul_le_mul_right (Nat.le_trans h2 h1) (Nat.pow_pos hs)

/-- Transfer an upper bracket to a strict failure of the threshold. -/
theorem upper_bracket_failure (num den hi scale t k : Nat)
    (hd : 0 < den)
    (hhi : num*scale ≤ hi*den)
    (hcut : hi^k < t*scale^k) :
    num^k < t*den^k := by
  have h1 := ratio_pow_le num den hi scale k hhi
  have h2 := Nat.mul_lt_mul_of_pos_right hcut (Nat.pow_pos (n:=k) hd)
  have he : (t*scale^k)*den^k = (t*den^k)*scale^k := by ac_rfl
  rw [he] at h2
  exact Nat.lt_of_mul_lt_mul_right (Nat.lt_of_le_of_lt h1 h2)

/-- Once a threshold is met, additional independent blocks cannot
    destroy it when the per-block ratio is at least one. -/
theorem threshold_monotone (num den t i j : Nat) (hdn : den ≤ num)
    (h : t*den^i ≤ num^i) (hij : i ≤ j) :
    t*den^j ≤ num^j := by
  induction hij with
  | refl => exact h
  | @step j hj ih =>
    rw [Nat.pow_succ, Nat.pow_succ, ← Nat.mul_assoc]
    exact Nat.mul_le_mul ih hdn

-- Literal kernel eigenvalues for the previous chapter's N=4 benchmark.
-- A+B = 5521/40000; delta_max = 41067/16000000.
-- p^2 = 2j; multiplicity binomial(8,j). Exponent = 3*m_j
-- in the SQUARED Gaussian weight ratio.

def factors : List (Nat × Nat) :=
  [(68416800,24),(264833600,84),(589250400,168),
   (1041667200,210),(1622084000,168),(2330500800,84),
   (3166917600,24),(4131334400,3)]

-- Independent enumeration of the four-dimensional grid, with one
-- squared momentum coordinate in [0,2,4,2].
def momenta : List Nat :=
  let q : List Nat := [0,2,4,2]
  q.flatMap fun a => q.flatMap fun b =>
    q.flatMap fun c => q.map fun d => a+b+c+d

def fromGrid : List (Nat × Nat) :=
  (List.range 8).map fun i =>
    let j := i+1
    (400*(2*j)*(80000*j+5521), 3*(momenta.count (2*j)))

theorem momenta_count : momenta.length = 256 ∧ momenta.count 0 = 1 := by decide
theorem factors_match_grid : factors = fromGrid := by decide
-- Verify coupling arithmetic: common denominators, no floating point.
theorem coupling_sum : 169*2500*40000 + 81*1600*40000 =
    5521*1600*2500 := by decide
theorem delta_max_exact :
    41067*(20^2)*(25^2)*16*4 = 16000000*(13^2)*(9^2)*3 := by decide

def product (shift : Nat) : List (Nat × Nat) → Nat
  | [] => 1
  | (e, m) :: xs => (e+shift)^m * product shift xs

def num : Nat := product 41067 factors
def den : Nat := product 0 factors
def scale : Nat := 1000000000
def lo : Nat := 1054944140
def hi : Nat := 1054944141
def target : Nat := 98901^2

-- These are literal kernel-checked integer comparisons.
set_option exponentiation.threshold 1000
set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
theorem exact_lower_bracket : lo*den ≤ num*scale := by decide

set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
theorem exact_upper_bracket : num*scale ≤ hi*den := by decide

set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
theorem cutoff_431_lower : target*scale^431 ≤ lo^431 := by decide

set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
theorem cutoff_430_upper : hi^430 < target*scale^430 := by decide

set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
theorem den_positive : 0 < den := by decide

set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
theorem block_ratio_ge_one : den ≤ num := by decide

/-- Exact squared odds threshold for one aligned and 999 misaligned
    equiprobable candidates. 99% probability requires odds >= 99:1.
    The squared Gaussian ratio at k blocks must be >= (99*999)^2. -/
def calibrated (k : Nat) : Prop := target*den^k ≤ num^k

theorem calibration_at_431 : calibrated 431 :=
  lower_bracket_threshold num den lo scale target 431
    (by decide) exact_lower_bracket cutoff_431_lower

theorem calibration_fails_at_430 : ¬ calibrated 430 :=
  Nat.not_le_of_lt
    (upper_bracket_failure num den hi scale target 430
      den_positive exact_upper_bracket cutoff_430_upper)

/-- Main benchmark theorem: 431 is the exact minimum, not an
    approximate logarithm or a floating-point root. -/
theorem calibration_iff (k : Nat) : calibrated k ↔ 431 ≤ k := by
  constructor
  · intro hk
    by_cases hn : 431 ≤ k
    · exact hn
    · have h430 : k ≤ 430 := by omega
      exact False.elim (calibration_fails_at_430
        (threshold_monotone num den target k 430 block_ratio_ge_one hk h430))
  · intro hk
    exact threshold_monotone num den target 431 k block_ratio_ge_one calibration_at_431 hk

theorem grid_calibration_iff (k : Nat) :
    factors = fromGrid ∧ (calibrated k ↔ 431 ≤ k) :=
  ⟨factors_match_grid, calibration_iff k⟩

#print axioms arbitrary_positive_odds
#print axioms uniform_bounds_select
#print axioms bound_sharp
#print axioms odds_probability_equiv
#print axioms factors_match_grid
#print axioms calibration_iff
#print axioms grid_calibration_iff

end TFT.Calibration
