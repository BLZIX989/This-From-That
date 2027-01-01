import Mathlib

namespace TFT.REC.Switch

-- A walk relation using finite concatenation, independent of graph representation.
inductive Walk {V : Type*} (R : V → V → Prop) : V → V → Prop where
  | refl (x : V) : Walk R x x
  | step {x y : V} : R x y → Walk R x y
  | trans {x y z : V} : Walk R x y → Walk R y z → Walk R x z

def Edge {V : Type*} (a b x y : V) : Prop :=
  (x = a ∧ y = b) ∨ (x = b ∧ y = a)

def Old {V : Type*} (R : V → V → Prop) (a b c d x y : V) : Prop :=
  R x y ∨ Edge a b x y ∨ Edge b c x y ∨ Edge c d x y

def New {V : Type*} (R : V → V → Prop) (a b c d x y : V) : Prop :=
  R x y ∨ Edge a c x y ∨ Edge b c x y ∨ Edge b d x y

theorem walk_transfer {V : Type*} {R S : V → V → Prop}
    (h : ∀ x y, R x y → Walk S x y) {x y : V} (p : Walk R x y) :
    Walk S x y := by
  induction p with
  | refl x => exact Walk.refl x
  | step e => exact h _ _ e
  | trans _ _ ih₁ ih₂ => exact Walk.trans ih₁ ih₂

theorem edge_walk {V : Type*} {R : V → V → Prop} {a b x y : V}
    (f : Walk R a b) (g : Walk R b a) (h : Edge a b x y) : Walk R x y := by
  change (x = a ∧ y = b) ∨ (x = b ∧ y = a) at h
  rcases h with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
  · exact f
  · exact g

theorem switch_reachability {V : Type*} (R : V → V → Prop)
    (a b c d x y : V) : Walk (Old R a b c d) x y ↔ Walk (New R a b c d) x y := by
  have nac : Walk (New R a b c d) a c := Walk.step (Or.inr (Or.inl (Or.inl ⟨rfl, rfl⟩)))
  have nca : Walk (New R a b c d) c a := Walk.step (Or.inr (Or.inl (Or.inr ⟨rfl, rfl⟩)))
  have nbc : Walk (New R a b c d) b c := Walk.step (Or.inr (Or.inr (Or.inl (Or.inl ⟨rfl, rfl⟩))))
  have ncb : Walk (New R a b c d) c b := Walk.step (Or.inr (Or.inr (Or.inl (Or.inr ⟨rfl, rfl⟩))))
  have nbd : Walk (New R a b c d) b d := Walk.step (Or.inr (Or.inr (Or.inr (Or.inl ⟨rfl, rfl⟩))))
  have ndb : Walk (New R a b c d) d b := Walk.step (Or.inr (Or.inr (Or.inr (Or.inr ⟨rfl, rfl⟩))))
  have oab : Walk (Old R a b c d) a b := Walk.step (Or.inr (Or.inl (Or.inl ⟨rfl, rfl⟩)))
  have oba : Walk (Old R a b c d) b a := Walk.step (Or.inr (Or.inl (Or.inr ⟨rfl, rfl⟩)))
  have obc : Walk (Old R a b c d) b c := Walk.step (Or.inr (Or.inr (Or.inl (Or.inl ⟨rfl, rfl⟩))))
  have ocb : Walk (Old R a b c d) c b := Walk.step (Or.inr (Or.inr (Or.inl (Or.inr ⟨rfl, rfl⟩))))
  have ocd : Walk (Old R a b c d) c d := Walk.step (Or.inr (Or.inr (Or.inr (Or.inl ⟨rfl, rfl⟩))))
  have odc : Walk (Old R a b c d) d c := Walk.step (Or.inr (Or.inr (Or.inr (Or.inr ⟨rfl, rfl⟩))))
  constructor
  · intro h
    apply walk_transfer (R := Old R a b c d) (S := New R a b c d) _ h
    intro u v e
    change R u v ∨ Edge a b u v ∨ Edge b c u v ∨ Edge c d u v at e
    rcases e with e | e | e | e
    · exact Walk.step (Or.inl e)
    · exact edge_walk (Walk.trans nac ncb) (Walk.trans nbc nca) e
    · exact edge_walk nbc ncb e
    · exact edge_walk (Walk.trans ncb nbd) (Walk.trans ndb nbc) e
  · intro h
    apply walk_transfer (R := New R a b c d) (S := Old R a b c d) _ h
    intro u v e
    change R u v ∨ Edge a c u v ∨ Edge b c u v ∨ Edge b d u v at e
    rcases e with e | e | e | e
    · exact Walk.step (Or.inl e)
    · exact edge_walk (Walk.trans oab obc) (Walk.trans ocb oba) e
    · exact edge_walk obc ocb e
    · exact edge_walk (Walk.trans obc ocd) (Walk.trans odc ocb) e

theorem incidence_delta (A B C D : ℤ) :
    (A+C)+(B+D)-(A+B)-(C+D)=0 := by ring

theorem exterior_triangle_delta (A B C D : ℤ) :
    A*C+B*D-(A*B+C*D)=(A-D)*(C-B) := by ring

def pair (a b x y : ℕ) : Bool :=
  ((x == a) && (y == b)) || ((x == b) && (y == a))

-- Complement of C7 on the actual seven labels 0,...,6.
def oldEdge (x y : ℕ) : Bool :=
  !(x == y) && !(((x+1)%7 == y) || ((y+1)%7 == x))

def newEdge (x y : ℕ) : Bool :=
  (oldEdge x y && !(pair 0 2 x y) && !(pair 6 3 x y)) ||
    pair 0 6 x y || pair 2 3 x y

def backEdge (x y : ℕ) : Bool :=
  (newEdge x y && !(pair 0 6 x y) && !(pair 2 3 x y)) ||
    pair 0 2 x y || pair 6 3 x y

theorem witness_admissible :
    oldEdge 0 2 = true ∧ oldEdge 2 6 = true ∧ oldEdge 6 3 = true ∧
    oldEdge 0 6 = false ∧ oldEdge 2 3 = false := by decide

def degree (E : ℕ → ℕ → Bool) (x : ℕ) : ℕ :=
  ((List.range 7).map (fun y => if E x y then 1 else 0)).sum

theorem witness_degrees :
    (List.range 7).map (degree oldEdge) = [4,4,4,4,4,4,4] ∧
    (List.range 7).map (degree newEdge) = [4,4,4,4,4,4,4] := by decide

theorem witness_inverse :
    (List.range 7).map (fun x => (List.range 7).map (backEdge x)) =
    (List.range 7).map (fun x => (List.range 7).map (oldEdge x)) := by decide

def lapEntry (E : ℕ → ℕ → Bool) (i j : ℕ) : ℤ :=
  if i == j then 4 else if E i j then -1 else 0

def cubeTrace (E : ℕ → ℕ → Bool) : ℤ :=
  ((List.range 7).map (fun i =>
    ((List.range 7).map (fun j =>
      ((List.range 7).map (fun k =>
        lapEntry E i j * lapEntry E j k * lapEntry E k i)).sum)).sum)).sum

set_option maxRecDepth 10000 in
theorem old_trace : cubeTrace oldEdge = 742 := by decide
set_option maxRecDepth 10000 in
theorem new_trace : cubeTrace newEdge = 748 := by decide

theorem witness_trace_obstruction : cubeTrace oldEdge ≠ cubeTrace newEdge := by
  rw [old_trace, new_trace]
  decide

#print axioms walk_transfer
#print axioms edge_walk
#print axioms switch_reachability
#print axioms incidence_delta
#print axioms exterior_triangle_delta
#print axioms witness_admissible
#print axioms witness_degrees
#print axioms witness_inverse
#print axioms old_trace
#print axioms new_trace
#print axioms witness_trace_obstruction

end TFT.REC.Switch
