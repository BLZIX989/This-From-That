import Mathlib.Tactic
import Mathlib.Data.Real.Basic

/-! COSMO-023 / BRIDGE-014: positive finite spectral sums, a local-reset
scalar estimate, and the uniform residue certificate. The operator-level
Gauss projection, rotor gradient identity, variational reset, trace-distance
bound and Yarotsky enclosure are analytic inputs, not axioms or claimed
formalizations of infinite-dimensional operators. -/
open scoped BigOperators
namespace TFT.COSMO.Residue

/-- A lower bound for a moment with band and complementary support. -/
theorem finite_moment_split {ι : Type*} (s : Finset ι) (band : ι → Prop)
    [DecidablePred band] (E w : ι → ℝ) (a b : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i)
    (ha : ∀ i ∈ s, band i → a ≤ E i)
    (hb : ∀ i ∈ s, ¬ band i → b ≤ E i) :
    a * (∑ i ∈ s, if band i then w i else 0) +
        b * ((∑ i ∈ s, w i) - (∑ i ∈ s, if band i then w i else 0))
      ≤ ∑ i ∈ s, E i * w i := by
  calc
    _ = ∑ i ∈ s, (a * (if band i then w i else 0) +
        b * (w i - (if band i then w i else 0))) := by
      rw [← Finset.sum_sub_distrib, Finset.mul_sum, Finset.mul_sum,
        ← Finset.sum_add_distrib]
    _ ≤ _ := by
      apply Finset.sum_le_sum
      intro i hi
      by_cases h : band i
      · simpa [h] using mul_le_mul_of_nonneg_right (ha i hi h) (hw i hi)
      · simpa [h] using mul_le_mul_of_nonneg_right (hb i hi h) (hw i hi)

/-- If the first moment is small relative to the complementary floor,
there must be spectral weight in the isolated band. -/
theorem residue_from_moment (a b m0 m1 Z : ℝ) (hab : a < b)
    (h : a*Z + b*(m0-Z) ≤ m1) :
    (b*m0-m1)/(b-a) ≤ Z := by
  apply (div_le_iff₀ (sub_pos.mpr hab)).2
  nlinarith [h]

/-- BRIDGE-014 / S4: if a normalized smeared source family has a covariance
floor and a first-moment margin below the complementary floor, the same
hypotheses give a band-projected frame lower bound. This is a scalar
implication, to be established uniformly for all smearing coefficients. -/
theorem frame_from_moment (a b m0 m1 Z η g normSq : ℝ)
    (hab : a < b) (hη : 0 ≤ η) (hg : g*normSq ≤ m0)
    (hl : a*Z+b*(m0-Z) ≤ m1) (hu : m1 ≤ (b-η)*m0) :
    (η*(g*normSq))/(b-a) ≤ Z := by
  apply (div_le_iff₀ (sub_pos.mpr hab)).2
  have h₁ := mul_le_mul_of_nonneg_left hg hη
  have h₂ : η*m0 ≤ (b-a)*Z := by nlinarith [hl,hu]
  nlinarith [h₁,h₂]

/-- Local-reset energy budget; the analytic variational step is hvar. -/
theorem reset_energy_bound (γ E ε : ℝ) (N : ℕ)
    (hγ : 0 ≤ γ) (hN : N ≤ 13)
    (hvar : E ≤ 4*γ*(N:ℝ)) (hcas : (3:ℝ)/4*ε ≤ E) :
    ε ≤ (208:ℝ)/3*γ := by
  have hn : (N:ℝ) ≤ 13 := by exact_mod_cast hN
  have hm := mul_le_mul_of_nonneg_left hn (show 0 ≤ 4*γ by positivity)
  linarith [hm]

/-- Explicit additional small-coupling window, independent of volume. -/
theorem small_deviation (γ ε u : ℝ) (hγ : γ ≤ 3/54525952)
    (he : ε ≤ (208:ℝ)/3*γ) (hu2 : u^2 ≤ ε) :
    u ≤ 1/512 := by
  have he' : u^2 ≤ (1/512:ℝ)^2 := by
    norm_num
    linarith
  by_contra! hn
  have hp := mul_pos (sub_pos.mpr hn) (show 0 < u+1/512 by linarith)
  nlinarith [hp, he']

/-- Trace-distance input bounds the two ground-state moments. -/
theorem moment_deviations (u μ q : ℝ) (hu : u ≤ 1/512)
    (hμ : |μ| ≤ 4*u) (hq : |q-1| ≤ 8*u) :
    μ^2 ≤ 1/16384 ∧ 63/64 ≤ q := by
  have hm : |μ| ≤ (1:ℝ)/128 := by linarith
  rcases abs_le.mp hm with ⟨hl,hr⟩
  have hp := mul_nonneg (show 0 ≤ μ+1/128 by linarith)
    (show 0 ≤ 1/128-μ by linarith)
  have hq' := (abs_le.mp hq).1
  constructor <;> nlinarith [hp, hq']

/-- Strict separation of the first band from the next quarter-grid interval. -/
theorem band_floors (δ : ℝ) (hδ : 0 ≤ δ) (hδ' : δ ≤ 1/32) :
    0 < (13:ℝ)/4*(1-δ)-3*(1-δ) ∧
    (13:ℝ)/4*(1-δ)-3*(1-δ) ≤ 1/4 ∧
    403/128 ≤ (13:ℝ)/4*(1-δ) ∧ (13:ℝ)/4*(1-δ) ≤ 13/4 := by
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

/-- The exact conservative numerator after bounding both local moments. -/
theorem residue_numerator (b μ q : ℝ) (hb : 403/128 ≤ b)
    (hm : μ^2 ≤ 1/16384) (hq : 63/64 ≤ q) :
    (5363:ℝ)/65536 ≤ (b+1)*q-b*μ^2-4 := by
  have h1 := mul_le_mul_of_nonneg_left hq (show 0 ≤ b+1 by linarith)
  have h2 := mul_le_mul_of_nonneg_left hm (show 0 ≤ b by linarith)
  nlinarith [h1, h2]

/-- Combine the moment constraint, the exact rotor first moment, and the
band separation. Hypotheses expose all operator-theoretic inputs. -/
theorem uniform_residue (δ μ q Z : ℝ) (hδ : 0 ≤ δ) (hδ' : δ ≤ 1/32)
    (hZ : 0 ≤ Z) (hm : μ^2 ≤ 1/16384) (hq : 63/64 ≤ q)
    (hMoment : 3*(1-δ)*Z + (13/4)*(1-δ)*(q-μ^2-Z) ≤ 4-q) :
    (5363:ℝ)/16384 ≤ Z := by
  let a : ℝ := 3*(1-δ)
  let b : ℝ := (13/4)*(1-δ)
  have h : a*Z+b*(q-μ^2-Z) ≤ 4-q := by simpa [a,b] using hMoment
  obtain ⟨_, hgap, hb, _⟩ := band_floors δ hδ hδ'
  have hgap' : b-a ≤ 1/4 := by simpa [a,b] using hgap
  have hn := residue_numerator b μ q (by simpa [b] using hb) hm hq
  have hprod := mul_le_mul_of_nonneg_right hgap' hZ
  have ht : (b+1)*q-b*μ^2-4 ≤ (b-a)*Z := by nlinarith [h]
  linarith [hn, ht, hprod]

/-- End-to-end scalar certificate starting from local reset and trace bounds. -/
theorem local_to_uniform_residue (γ E ε u δ μ q Z : ℝ) (N : ℕ)
    (hγ : 0 ≤ γ) (hγ' : γ ≤ 3/54525952) (hN : N ≤ 13)
    (hvar : E ≤ 4*γ*(N:ℝ)) (hcas : (3:ℝ)/4*ε ≤ E)
    (hu2 : u^2 ≤ ε)
    (hm : |μ| ≤ 4*u) (hq : |q-1| ≤ 8*u)
    (hδ : 0 ≤ δ) (hδ' : δ ≤ 1/32) (hZ : 0 ≤ Z)
    (hMoment : 3*(1-δ)*Z + (13/4)*(1-δ)*(q-μ^2-Z) ≤ 4-q) :
    (5363:ℝ)/16384 ≤ Z := by
  have he := reset_energy_bound γ E ε N hγ hN hvar hcas
  have hu' := small_deviation γ ε u hγ' he hu2
  obtain ⟨hm', hq'⟩ := moment_deviations u μ q hu' hm hq
  exact uniform_residue δ μ q Z hδ hδ' hZ hm' hq' hMoment

/-- Uniform residue certificate transfers to each nonnegative Euclidean
spectral factor; the integral/spectral representation is supplied by hC. -/
theorem correlator_lower (Z f C : ℝ) (hZ : (5363:ℝ)/16384 ≤ Z)
    (hf : 0 ≤ f) (hC : Z*f ≤ C) : (5363:ℝ)/16384*f ≤ C :=
  le_trans (mul_le_mul_of_nonneg_right hZ hf) hC

theorem exact_susceptibility_floor :
    (2:ℝ)*(5363/16384)/(99/32) = 5363/25344 := by norm_num

theorem residue_positive : (0:ℝ) < 5363/16384 := by norm_num

#print axioms finite_moment_split
#print axioms residue_from_moment
#print axioms frame_from_moment
#print axioms reset_energy_bound
#print axioms small_deviation
#print axioms moment_deviations
#print axioms band_floors
#print axioms residue_numerator
#print axioms uniform_residue
#print axioms local_to_uniform_residue
#print axioms correlator_lower
#print axioms exact_susceptibility_floor
#print axioms residue_positive
end TFT.COSMO.Residue
