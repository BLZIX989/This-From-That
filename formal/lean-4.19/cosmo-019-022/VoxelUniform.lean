import Mathlib.Tactic
import Mathlib.Data.Real.Basic

/-! COSMO-022: scalar and conditional spectral consequences. The external
stability theorem and the Gauss-invariant spin-network argument are analytic
inputs, not assertions formalized here. -/
namespace TFT.COSMO.Uniform

noncomputable def lo : ℝ := 23/8
noncomputable def hi : ℝ := 25/8
def envelope (δ x : ℝ) (k : ℕ) : Prop :=
  (1-δ)*((k:ℝ)/4) ≤ x ∧ x ≤ (1+δ)*((k:ℝ)/4)

theorem lower_separation (δ x : ℝ) (k : ℕ)
    (hδ : 0 ≤ δ) (hs : δ ≤ 1/32) (he : envelope δ x k) :
    (k ≤ 11 ∧ x < lo) ∨ (12 ≤ k ∧ lo < x) := by
  rcases he with ⟨hl,hu⟩
  unfold lo
  by_cases hk : k ≤ 11
  · left
    refine ⟨hk, ?_⟩
    have hkr : (k:ℝ)/4 ≤ 11/4 := by
      have : (k:ℝ) ≤ 11 := by exact_mod_cast hk
      linarith
    have hm := mul_le_mul_of_nonneg_left hkr (show 0 ≤ 1+δ by linarith)
    linarith
  · right
    have hk' : 12 ≤ k := by omega
    refine ⟨hk', ?_⟩
    have hkr : 3 ≤ (k:ℝ)/4 := by
      have : (12:ℝ) ≤ k := by exact_mod_cast hk'
      linarith
    have hm := mul_le_mul_of_nonneg_left hkr (show 0 ≤ 1-δ by linarith)
    linarith

theorem upper_separation (δ x : ℝ) (k : ℕ)
    (hδ : 0 ≤ δ) (hs : δ ≤ 1/32) (he : envelope δ x k) :
    (k ≤ 12 ∧ x < hi) ∨ (13 ≤ k ∧ hi < x) := by
  rcases he with ⟨hl,hu⟩
  unfold hi
  by_cases hk : k ≤ 12
  · left
    refine ⟨hk, ?_⟩
    have hkr : (k:ℝ)/4 ≤ 3 := by
      have : (k:ℝ) ≤ 12 := by exact_mod_cast hk
      linarith
    have hm := mul_le_mul_of_nonneg_left hkr (show 0 ≤ 1+δ by linarith)
    linarith
  · right
    have hk' : 13 ≤ k := by omega
    refine ⟨hk', ?_⟩
    have hkr : (13:ℝ)/4 ≤ (k:ℝ)/4 := by
      have : (13:ℝ) ≤ k := by exact_mod_cast hk'
      linarith
    have hm := mul_le_mul_of_nonneg_left hkr (show 0 ≤ 1-δ by linarith)
    linarith

theorem forbidden_cutoffs (δ : ℝ) (k : ℕ)
    (hδ : 0 ≤ δ) (hs : δ ≤ 1/32) :
    ¬ envelope δ lo k ∧ ¬ envelope δ hi k := by
  constructor
  · intro he
    rcases lower_separation δ lo k hδ hs he with h|h <;> linarith [h.2]
  · intro he
    rcases upper_separation δ hi k hδ hs he with h|h <;> linarith [h.2]

theorem isolated_band (δ x : ℝ) (k : ℕ)
    (hδ : 0 ≤ δ) (hs : δ ≤ 1/32) (he : envelope δ x k)
    (hl : lo < x) (hu : x < hi) :
    k = 12 ∧ 3*(1-δ) ≤ x ∧ x ≤ 3*(1+δ) := by
  rcases lower_separation δ x k hδ hs he with h|h
  · linarith [h.2]
  rcases upper_separation δ x k hδ hs he with h'|h'
  · have hk : k = 12 := by omega
    subst k
    refine ⟨rfl, ?_⟩
    unfold envelope at he
    norm_num at he
    constructor <;> linarith [he.1,he.2]
  · linarith [h'.2]

theorem positive_energy_floor (δ x : ℝ) (k : ℕ)
    (hδ : 0 ≤ δ) (hs : δ ≤ 1/32) (he : envelope δ x k)
    (hl : lo < x) : 3*(1-δ) ≤ x := by
  rcases lower_separation δ x k hδ hs he with h|h
  · linarith [h.2]
  have hkr : 3 ≤ (k:ℝ)/4 := by
    have : (12:ℝ) ≤ k := by exact_mod_cast h.1
    linarith
  have hm := mul_le_mul_of_nonneg_left hkr (show 0 ≤ 1-δ by linarith)
  exact le_trans (by linarith) he.1

theorem complement_floor (δ x : ℝ) (k : ℕ)
    (hδ : 0 ≤ δ) (hs : δ ≤ 1/32) (he : envelope δ x k)
    (hl : hi < x) : (13/4)*(1-δ) ≤ x := by
  rcases upper_separation δ x k hδ hs he with h|h
  · linarith [h.2]
  have hkr : (13:ℝ)/4 ≤ (k:ℝ)/4 := by
    have : (13:ℝ) ≤ k := by exact_mod_cast h.1
    linarith
  have hm := mul_le_mul_of_nonneg_left hkr (show 0 ≤ 1-δ by linarith)
  exact le_trans (by linarith) he.1

theorem uniform_gap_floor (δ : ℝ) (hs : δ ≤ 1/32) :
    (93:ℝ)/32 ≤ 3*(1-δ) := by linarith

theorem coupling_window (c1 c2 γ : ℝ)
    (hc1 : 0 < c1) (hc2 : 0 < c2)
    (hγ : |γ| ≤ min (c1/16) (1/(256*c2))) :
    8*|γ| < c1 ∧ 0 ≤ 8*c2*|γ| ∧ 8*c2*|γ| ≤ 1/32 := by
  have ha := le_trans hγ (min_le_left _ _)
  have hb := le_trans hγ (min_le_right _ _)
  have hp : 0 < 256*c2 := by positivity
  have hm := (le_div_iff₀ hp).mp hb
  refine ⟨by linarith, by positivity, ?_⟩
  nlinarith

theorem edge_casimir_floor (k : ℕ) (hk : 1 ≤ k) : 3 ≤ k*(k+2) := by
  have hk' : 3 ≤ k+2 := by omega
  have := Nat.mul_le_mul hk hk'
  simpa using this

theorem support_casimir_floor {α : Type*} (s : Finset α) (n : α → ℕ)
    (hs : 4 ≤ s.card) (hn : ∀ e ∈ s, 1 ≤ n e) :
    12 ≤ ∑ e ∈ s, n e * (n e+2) := by
  calc
    12 ≤ 3*s.card := by omega
    _ = ∑ _e ∈ s, (3:ℕ) := by simp [Nat.mul_comm]
    _ ≤ _ := Finset.sum_le_sum fun e he => edge_casimir_floor (n e) (hn e he)

theorem conditional_gap (δ gap : ℝ) (hδ : 0 ≤ δ) (hs : δ ≤ 1/32)
    (hgap : lo < gap) (hg : ∃ k : ℕ, envelope δ gap k)
    (hw : ∃ x : ℝ, lo < x ∧ x < hi ∧ gap ≤ x ∧ ∃ k : ℕ, envelope δ x k) :
    (93:ℝ)/32 ≤ gap ∧ gap ≤ 3*(1+δ) := by
  obtain ⟨k,hk⟩ := hg
  obtain ⟨x,hl,hu,hgx,k',hk'⟩ := hw
  exact ⟨le_trans (uniform_gap_floor δ hs) (positive_energy_floor δ gap k hδ hs hk hgap),
    le_trans hgx (isolated_band δ x k' hδ hs hk' hl hu).2.2⟩

theorem susceptibility_bound (v χ : ℝ) (hv4 : v ≤ 4)
    (hχ : χ ≤ 2*v/(93/32)) : χ ≤ 256/93 := by linarith

#print axioms lower_separation
#print axioms upper_separation
#print axioms forbidden_cutoffs
#print axioms isolated_band
#print axioms positive_energy_floor
#print axioms complement_floor
#print axioms uniform_gap_floor
#print axioms coupling_window
#print axioms edge_casimir_floor
#print axioms support_casimir_floor
#print axioms conditional_gap
#print axioms susceptibility_bound
end TFT.COSMO.Uniform
