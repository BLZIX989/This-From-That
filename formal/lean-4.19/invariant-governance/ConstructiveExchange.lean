import Mathlib

/-!
Algebraic companion for EX.03–04 and EX.10, corrected from the archived draft.
Target: Lean 4.19.0 / Mathlib v4.19.0.
Verified against Lean 4.19.0 / pinned Mathlib; this version adds explicit axiom reports.
The Fock-space, graph and Perron–Frobenius arguments are not formalized here.
-/
namespace TFT.ConstructiveExchange

noncomputable def J (a U κ : ℝ) : ℝ :=
  a^2 / 4 * (1 / U + 3 / (U + κ))

theorem J_pos (a U κ : ℝ) (ha : a ≠ 0) (hU : 0 < U)
    (hκ : 0 < κ) : 0 < J a U κ := by
  unfold J
  have hs : 0 < a^2 := sq_pos_of_ne_zero ha
  have hsum : 0 < U + κ := add_pos hU hκ
  positivity

theorem J_closed (a U κ : ℝ) (hU : 0 < U) (hκ : 0 < κ) :
    J a U κ = a^2 * (4 * U + κ) / (4 * U * (U + κ)) := by
  unfold J
  have h1 : U ≠ 0 := ne_of_gt hU
  have h2 : U + κ ≠ 0 := ne_of_gt (add_pos hU hκ)
  field_simp [h1, h2] <;> ring

theorem J_example : J (3 / 10) 1 1 = 9 / 160 := by
  norm_num [J]

theorem energy_interval_nonempty (N Jval : ℝ) (hN : 0 ≤ N)
    (hJ : 0 ≤ Jval) : -102 * N * Jval ≤ -96 * N * Jval := by
  have hp := mul_nonneg hN hJ
  nlinarith

theorem largest_counts :
    6 * (9570 : ℕ) = 57420 ∧
    12 * (9570 : ℕ) = 114840 ∧
    24 * (9570 : ℕ) = 229680 := by decide

#print axioms J_pos
#print axioms J_closed
#print axioms J_example
#print axioms energy_interval_nonempty
#print axioms largest_counts
end TFT.ConstructiveExchange
