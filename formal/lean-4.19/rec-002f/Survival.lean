import Mathlib
namespace TFT.REC.Survival

-- Walsh characters of F2², represented by four two-bit labels.
def chi (a b : Fin 4) : ℤ :=
  if ((a.val % 2) * (b.val % 2) + (a.val / 2) * (b.val / 2)) % 2 = 0 then 1 else -1

theorem character_orthogonality :
    ∀ a b : Fin 4, (∑ g : Fin 4, chi a g * chi b g) =
      (if a = b then 4 else 0) := by decide

theorem trivial_character : ∀ g : Fin 4, chi 0 g = 1 := by decide

def refl (i g : Fin 4) : Fin 4 :=
  if g = 0 ∨ g = i then g else
    if g ≠ 1 ∧ i ≠ 1 then 1 else if g ≠ 2 ∧ i ≠ 2 then 2 else 3

-- A nonzero-label reflection has one neutral loop character
-- and two possible nonfixed loop characters.
theorem fixed_labels :
    ∀ i : Fin 4, i ≠ 0 → ∀ g : Fin 4, refl i g = g ↔ g = 0 ∨ g = i := by decide

def addLabel (a b : Fin 4) : Fin 4 :=
  ⟨(a.val % 2 + b.val % 2) % 2 + 2 * ((a.val / 2 + b.val / 2) % 2),
    by omega⟩

theorem character_add :
    ∀ a b c : Fin 4, chi a (addLabel b c) = chi a b * chi a c := by decide

theorem reflection_source :
    ∀ i g : Fin 4, i ≠ 0 → g ≠ 0 → g ≠ i →
      addLabel g (refl i g) = i := by decide

-- The exact scalar second-order Dirichlet form and norm bound
-- use this per-edge comparison.
theorem edge_bound (x y : ℝ) : (x-y)^2 ≤ 2*x^2+2*y^2 := by
  nlinarith [sq_nonneg (x+y)]

-- The charged-sector Rayleigh estimate does not grow with mesh
-- when the original electric and hopping energies are fixed.
theorem shifted_charge_interval (κ t q : ℝ)
    (hq₀ : 3*κ-4*t ≤ q) (hq₁ : q ≤ 3*κ) :
    3*κ ≤ q+4*t ∧ q+4*t ≤ 3*κ+4*t := by constructor <;> linarith

-- Exact algebraic block identity for a zero off-diagonal coupling.
theorem zero_coupling {ι κ : Type*} [Fintype κ]
    (A : Matrix ι ι ℂ) (R : Matrix κ κ ℂ) :
    A - (0 : Matrix ι κ ℂ) * R * (0 : Matrix κ ι ℂ) = A := by simp

-- Finite positive spectral weights: energy above a positive threshold
-- is bounded by the first moment divided by that threshold.
theorem spectral_tail {ι : Type*} (s : Finset ι) (e w : ι → ℝ)
    (δ : ℝ) (hδ : 0 < δ)
    (he : ∀ i ∈ s, δ ≤ e i) (hw : ∀ i ∈ s, 0 ≤ w i) :
    ∑ i ∈ s, w i ≤ (∑ i ∈ s, e i * w i) / δ := by
  apply (le_div_iff₀ hδ).2
  rw [Finset.sum_mul]
  exact Finset.sum_le_sum fun i hi => by
    rw [mul_comm (w i) δ]
    exact mul_le_mul_of_nonneg_right (he i hi) (hw i hi)

-- A fixed positive spectral scale on a smooth scalar probe forces
-- inverse-square growth of the hopping scale if its moment is O(t h²).
theorem necessary_scale (c C t h M : ℝ)
    (hC : 0 < C) (hh : 0 < h)
    (hc : c ≤ M) (hM : M ≤ C*t*h^2) :
    c/(C*h^2) ≤ t := by
  apply (div_le_iff₀ (show 0 < C*h^2 by positivity)).2
  calc
    c ≤ M := hc
    _ ≤ C*t*h^2 := hM
    _ = t*(C*h^2) := by ring

-- Exact positive quadratic form of the independently certified cell tensor.
theorem tensor_quadratic (x y z : ℝ) :
    (x^2+y^2+z^2+x*y+x*z+y*z)/36 =
    (x^2+y^2+z^2+(x+y+z)^2)/72 := by ring

theorem tensor_lower (x y z : ℝ) :
    (x^2+y^2+z^2)/72 ≤
    (x^2+y^2+z^2+(x+y+z)^2)/72 := by
  nlinarith [sq_nonneg (x+y+z)]

#print axioms character_orthogonality
#print axioms trivial_character
#print axioms fixed_labels
#print axioms character_add
#print axioms reflection_source
#print axioms edge_bound
#print axioms shifted_charge_interval
#print axioms zero_coupling
#print axioms spectral_tail
#print axioms necessary_scale
#print axioms tensor_quadratic
#print axioms tensor_lower
end TFT.REC.Survival
