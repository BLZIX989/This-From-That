import Mathlib

namespace TFT.REC.Transport

-- Comparison rule only; not a microscopic dynamical assignment.
theorem path_inverse {G : Type*} [Group G] (A B C : G) :
    (B⁻¹ * (B * A), (B⁻¹)⁻¹, (C * B) * B⁻¹) = (A, B, C) := by
  simp [mul_assoc]

theorem path_covariance {G : Type*} [Group G] (A B ga gb gc : G) :
    (gc * B * gb⁻¹) * (gb * A * ga⁻¹) = gc * (B * A) * ga⁻¹ := by
  group

theorem path_product_preserved {G : Type*} [Group G] (A B C : G) :
    (C * B) * B⁻¹ * (B * A) = C * B * A := by
  group

-- Finite canonical local boundary certificate, masks on 8 labels.
def bits (m : ℕ) : List ℕ := (List.range 8).filter (fun i => (m / 2^i) % 2 == 1)
def faces (m : ℕ) : List ℕ := (bits m).map (fun i => m - 2^i)
def subset (x y : ℕ) : Bool := (x &&& y) == x
def exposed (a d f : ℕ) : Bool := !(subset f a == subset f d)
def candidates (a d threshold : ℕ) : List ℕ :=
  (List.range 256).filter (fun m =>
    (bits m).length == 4 && (decide (threshold ≤ ((faces m).filter (exposed a d)).length)))

set_option maxRecDepth 10000 in
set_option maxHeartbeats 1000000 in
theorem intersection_zero : candidates 15 240 4 = [15,240] := by decide
set_option maxRecDepth 10000 in
set_option maxHeartbeats 1000000 in
theorem intersection_one : candidates 15 113 4 = [15,113] := by decide
set_option maxRecDepth 10000 in
set_option maxHeartbeats 1000000 in
theorem intersection_two : candidates 15 51 4 = [15,51] := by decide
set_option maxRecDepth 10000 in
set_option maxHeartbeats 1000000 in
theorem intersection_three : candidates 15 23 3 = [15,23] := by decide

-- The concrete 16-cell witness gives i versus -1+k, up to nonzero scale.
theorem chord_not_proportional (r : ℝ) :
    ¬ ((0 : ℝ) = r * (-1) ∧ (1 : ℝ) = r * 0) := by
  intro h
  linarith [h.2]

#print axioms path_inverse
#print axioms path_covariance
#print axioms path_product_preserved
#print axioms intersection_zero
#print axioms intersection_one
#print axioms intersection_two
#print axioms intersection_three
#print axioms chord_not_proportional

end TFT.REC.Transport
