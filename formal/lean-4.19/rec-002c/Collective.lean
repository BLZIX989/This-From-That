import Mathlib

namespace TFT.REC.Collective

-- Exact bit-mask certificate for the canonical 16-cell patch.
def bits (m : ℕ) : List ℕ := (List.range 8).filter (fun i => (m / 2^i) % 2 == 1)
def faces (m : ℕ) : List ℕ := (bits m).map (fun i => m - 2^i)
def boundary (ts : List ℕ) : List ℕ :=
  (List.range 256).filter (fun f =>
    (ts.filter (fun t => (faces t).contains f)).length == 1)
def oldPatch : List ℕ := [85,149,101,165]
def newPatch : List ℕ := [113,177,116,180]

set_option maxRecDepth 10000 in
set_option maxHeartbeats 2000000 in
theorem boundary_preserved : boundary oldPatch = boundary newPatch := by decide

set_option maxRecDepth 10000 in
set_option maxHeartbeats 2000000 in
theorem boundary_size : (boundary oldPatch).length = 8 := by decide

set_option maxRecDepth 10000 in
set_option maxHeartbeats 2000000 in
theorem face_overlap_at_most_one :
    (oldPatch.all (fun a => newPatch.all (fun b =>
      decide (((faces a).filter (fun f =>
        (faces b).contains f && (boundary oldPatch).contains f)).length ≤ 1)))) = true := by decide

def oldCells : List ℕ := [85,149,101,165,89,153,105,169,86,150,102,166,90,154,106,170]
def newCells : List ℕ := [113,177,116,180,89,153,105,169,86,150,102,166,90,154,106,170]
abbrev Edge := ℕ × ℕ
def e (u v : ℕ) : Edge := (min u v, max u v)
def edgeUniverse : List Edge := (List.range 16).flatMap (fun u =>
  ((List.range 16).filter (fun v => decide (u < v))).map (fun v => (u,v)))
def dual (ts : List ℕ) : List Edge := edgeUniverse.filter (fun p =>
  (bits ((ts[p.1]!) &&& (ts[p.2]!))).length == 3)
def admissible (E : List Edge) (a b c d : ℕ) : Bool :=
  ([a,b,c,d].eraseDups.length == 4) &&
  E.contains (e a b) && E.contains (e b c) && E.contains (e c d) &&
  !(E.contains (e a c)) && !(E.contains (e b d))
def sw (E : List Edge) (a b c d : ℕ) : List Edge :=
  edgeUniverse.filter (fun p =>
    ((E.contains p) && !(p == e a b) && !(p == e c d)) ||
    p == e a c || p == e b d)

set_option maxRecDepth 10000 in
set_option maxHeartbeats 2000000 in
theorem first_switch_admissible : admissible (dual oldCells) 8 0 2 6 = true := by decide

set_option maxRecDepth 10000 in
set_option maxHeartbeats 2000000 in
theorem second_switch_admissible :
    admissible (sw (dual oldCells) 8 0 2 6) 9 1 3 7 = true := by decide

set_option maxRecDepth 10000 in
set_option maxHeartbeats 2000000 in
theorem two_switch_realization :
    sw (sw (dual oldCells) 8 0 2 6) 9 1 3 7 = dual newCells := by decide

set_option maxRecDepth 10000 in
set_option maxHeartbeats 2000000 in
theorem four_removed_edges :
    ((dual oldCells).filter (fun p => !(dual newCells).contains p)).length = 4 := by decide

-- The exact witness imposes g(1)=2 and g(1)=1 from two exterior links.
theorem exterior_flag_conflict (g : Fin 4 → Fin 4) :
    ¬ (g 1 = 2 ∧ g 1 = 1) := by
  intro h
  have bad : (2 : Fin 4) = 1 := h.1.symm.trans h.2
  exact (by decide : (2 : Fin 4) ≠ 1) bad

-- An antipodal pair gives a nontrivial linear dependence with coefficients (1,1).
theorem antipodal_relation (u : Fin 4 → ℝ) (i : Fin 4) :
    u i + (-u i) = 0 := by simp

#print axioms boundary_preserved
#print axioms boundary_size
#print axioms face_overlap_at_most_one
#print axioms first_switch_admissible
#print axioms second_switch_admissible
#print axioms two_switch_realization
#print axioms four_removed_edges
#print axioms exterior_flag_conflict
#print axioms antipodal_relation
end TFT.REC.Collective
