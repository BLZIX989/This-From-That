import Mathlib

/-! TFT-UG-001: classification relative to a *nonempty* class.
Equivalence refers to a specified prediction map, not metaphysical identity. -/
namespace TFT.UG

def Necessary {T : Type*} (A R : T → Prop) : Prop := ∀ t, A t → R t
def Prohibited {T : Type*} (A R : T → Prop) : Prop := Necessary A (fun t => ¬ R t)
def Undetermined {T : Type*} (A R : T → Prop) : Prop :=
  (∃ t, A t ∧ R t) ∧ (∃ t, A t ∧ ¬ R t)

theorem necessary_not_prohibited {T : Type*} (A R : T → Prop)
    (hA : ∃ t, A t) (hN : Necessary A R) : ¬ Prohibited A R := by
  rintro hP
  obtain ⟨t, ht⟩ := hA
  exact hP t ht (hN t ht)

theorem undetermined_iff {T : Type*} (A R : T → Prop) :
    Undetermined A R ↔ ¬ Necessary A R ∧ ¬ Prohibited A R := by
  classical
  constructor
  · rintro ⟨⟨t,ht,hrt⟩,⟨u,hu,hru⟩⟩
    exact ⟨fun h => hru (h u hu), fun h => h t ht hrt⟩
  · rintro ⟨hn,hp⟩
    constructor
    · by_contra h
      apply hp
      intro t ht hr
      exact h ⟨t,ht,hr⟩
    · by_contra h
      apply hn
      intro t ht
      by_contra hr
      exact h ⟨t,ht,hr⟩

theorem classification {T : Type*} (A R : T → Prop) :
    Necessary A R ∨ Prohibited A R ∨ Undetermined A R := by
  classical
  by_cases hN : Necessary A R
  · exact Or.inl hN
  by_cases hP : Prohibited A R
  · exact Or.inr (Or.inl hP)
  · exact Or.inr (Or.inr ((undetermined_iff A R).2 ⟨hN,hP⟩))

theorem necessity_monotone {T : Type*} (A B R : T → Prop)
    (hBA : ∀ t, B t → A t) (h : Necessary A R) : Necessary B R :=
  fun t ht => h t (hBA t ht)

theorem prohibition_monotone {T : Type*} (A B R : T → Prop)
    (hBA : ∀ t, B t → A t) (h : Prohibited A R) : Prohibited B R :=
  fun t ht => h t (hBA t ht)

def PredictionEquivalent {T O : Type*} (p : T → O) (t u : T) := p t = p u

theorem prediction_equivalence {T O : Type*} (p : T → O) :
    Equivalence (PredictionEquivalent p) := ⟨fun _ => rfl, fun h => h.symm,
    fun h₁ h₂ => h₁.trans h₂⟩

theorem observable_invariant {T O V : Type*} (p : T → O) (f : O → V)
    (t u : T) (h : PredictionEquivalent p t u) : f (p t) = f (p u) :=
  congrArg f h

theorem no_unique_representative {T O : Type*} (p : T → O) (A : T → Prop)
    (t u : T) (ht : A t) (hu : A u) (hne : t ≠ u)
    (h : PredictionEquivalent p t u) :
    ¬ ∃! v, A v ∧ p v = p t := by
  rintro ⟨v, _, hv⟩
  apply hne
  exact (hv t ⟨ht,rfl⟩).trans (hv u ⟨hu,h.symm⟩).symm

theorem pointwise_not_uniform :
    (∀ x : ℝ, 0 < x → 0 < x) ∧
      ¬ (∃ d : ℝ, 0 < d ∧ ∀ x : ℝ, 0 < x → d ≤ x) := by
  refine ⟨fun _ h => h, ?_⟩
  rintro ⟨d, hd, h⟩
  have hc := h (d/2) (by positivity)
  linarith

#print axioms necessary_not_prohibited
#print axioms undetermined_iff
#print axioms classification
#print axioms necessity_monotone
#print axioms prohibition_monotone
#print axioms prediction_equivalence
#print axioms observable_invariant
#print axioms no_unique_representative
#print axioms pointwise_not_uniform

end TFT.UG
