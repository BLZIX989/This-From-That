/- TFT-CAL-002. Core Lean 4.19.0; exact finite arithmetic.
The real-analysis and QFT arguments appear in the manuscript. -/
import Lean
set_option maxRecDepth 100000
set_option maxHeartbeats 0

namespace TFT.Renorm

/-- Population of a diagonal entry of the energy-basis double commutator. -/
def dephase (e f r : Int) : Int := -(e-f)*(e-f)*r

theorem dephasing_diagonal_zero (e r : Int) : dephase e e r = 0 := by
  simp [dephase]

/-- The same coefficient vanishes for any entry within a degenerate
energy eigenspace. -/
theorem degenerate_block_fixed (e f r : Int) (h : e = f) :
    dephase e f r = 0 := by
  subst f
  exact dephasing_diagonal_zero e r

/-- Detailed balance for two classes. a is the rate out of the good
class, b the reverse rate, g and h the class populations. All rational
quantities are represented after clearing common denominators. -/
theorem stationary_odds (a b g h : Nat) (balance : a*g = b*h) :
    (a+b)*g = b*(g+h) := by
  rw [Nat.add_mul, Nat.mul_add, balance, Nat.add_comm (b*h)]

/-- The stationary good weight is unique for a fixed total mass if
the transition rate sum is positive. -/
theorem stationary_unique (a b g h g' h' : Nat)
    (hr : 0 < a+b) (bal : a*g = b*h) (bal' : a*g' = b*h')
    (ht : g+h = g'+h') : g = g' := by
  apply Nat.mul_left_cancel hr
  calc
    (a+b)*g = b*(g+h) := stationary_odds a b g h bal
    _ = b*(g'+h') := congrArg (fun t => b*t) ht
    _ = (a+b)*g' := (stationary_odds a b g' h' bal').symm

/-- Unlike dephasing, positive rates discriminate between stationary
populations: no equilibrium can have all mass in the good class. -/
theorem outgoing_rate_forces_other_population (a b g h : Nat)
    (ha : 0 < a) (hg : 0 < g) (balance : a*g = b*h) : 0 < h := by
  by_cases hh : h = 0
  · subst h
    have hpos := Nat.mul_pos ha hg
    simp at balance
    omega
  · omega

/-- Midpoint determinant inequality for positive scalar kernels.
The factorization is the arithmetic core of log concavity. -/
theorem midpoint_kernel (x y : Nat) : 4*x*y ≤ (x+y)^2 := by
  by_cases h : x ≤ y
  · let z := y-x
    have hz : y = x+z := by dsimp [z]; omega
    rw [hz]
    simp only [Nat.pow_two, Nat.mul_add, Nat.add_mul, Nat.mul_assoc, Nat.mul_comm z x]
    omega
  · have hx : y ≤ x := by omega
    let z := x-y
    have hz : x = y+z := by dsimp [z]; omega
    rw [hz]
    simp only [Nat.pow_two, Nat.mul_add, Nat.add_mul, Nat.mul_assoc, Nat.mul_comm z y]
    omega

-- Nonnegative fractions represented without requiring Mathlib.
-- We evaluate only positive denominators; all comparisons cross multiply.
abbrev Frac := Nat × Nat
def addR (x y : Frac) : Frac := (x.1*y.2+y.1*x.2,x.2*y.2)
def subR (x y : Frac) : Frac := (x.1*y.2-y.1*x.2,x.2*y.2)
def mulR (x y : Frac) : Frac := (x.1*y.1,x.2*y.2)
def powR (x : Frac) (k : Nat) : Frac := (x.1^k,x.2^k)
def ltR (x y : Frac) : Prop := x.1*y.2 < y.1*x.2
def leR (x y : Frac) : Prop := x.1*y.2 ≤ y.1*x.2
instance (x y : Frac) : Decidable (ltR x y) := inferInstanceAs (Decidable (_ < _))
instance (x y : Frac) : Decidable (leR x y) := inferInstanceAs (Decidable (_ ≤ _))

-- Chapter 05's exact grid i=1,...,8. Counts from periodic 4^4 lattice.
def grid : List (Nat × Nat) :=
  [(68416800,8),(264833600,28),(589250400,56),
   (1041667200,70),(1622084000,56),(2330500800,28),
   (3166917600,8),(4131334400,1)]

def lowerTerm (e m : Nat) : Frac :=
  let x : Frac := (41067,e)
  mulR (3*m,2) (subR (mulR (powR x 2) (1,2)) (mulR (powR x 3) (1,3)))

def upperTerm (e m : Nat) : Frac :=
  let x : Frac := (41067,e)
  addR (lowerTerm e m) (mulR (3*m,8) (powR x 4))

def lowerRem : Frac := grid.foldl (fun acc p => addR acc (lowerTerm p.1 p.2)) (0,1)
def upperRem : Frac := grid.foldl (fun acc p => addR acc (upperTerm p.1 p.2)) (0,1)
def blockDelta : Frac := (256*41067,16000000)

-- The analytic alternating bounds on x-log(1+x) are used in the text.
-- These checks certify their exact rational sum and sign, not logs.
theorem grid_x_small : ∀ p ∈ grid, 0 < p.1 ∧ 41067 < p.1 := by decide
theorem remainder_positive : ltR (0,1) lowerRem := by decide
theorem remainder_order : leR lowerRem upperRem := by decide
theorem finite_threshold_lower : ltR (4544312,1000000000000) (mulR lowerRem (blockDelta.2,blockDelta.1)) := by decide
theorem finite_threshold_upper : ltR (mulR upperRem (blockDelta.2,blockDelta.1)) (4544314,1000000000000) := by decide
theorem below_match_fails : ltR (mulR (4,1000000) blockDelta) lowerRem := by decide
theorem above_match_passes : ltR upperRem (mulR (5,1000000) blockDelta) := by decide

#print axioms dephasing_diagonal_zero
#print axioms stationary_unique
#print axioms midpoint_kernel
#print axioms finite_threshold_lower
#print axioms finite_threshold_upper
#print axioms below_match_fails
#print axioms above_match_passes
end TFT.Renorm
