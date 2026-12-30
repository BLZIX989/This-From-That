import Mathlib

open Finset
open scoped BigOperators
namespace TFT.Bridge009013

/-! BRIDGE-009–013: finite positive spectral sums, exact geometric
    trigonometry, algebraic torque signs and conditional source decoupling.
    The operator norm estimate on a quantum spin model is an explicit
    hypothesis in the bond aggregation theorem. Neither numerical Ritz
    values nor the infinite-volume gap are asserted as Lean theorems. -/

noncomputable section

def commutator {R : Type*} [Ring R] (a b : R) : R := a * b - b * a

theorem commutator_product {R : Type*} [Ring R] (a b c : R) :
    commutator (a * b) c =
      a * commutator b c + commutator a c * b := by
  unfold commutator
  noncomm_ring

structure V3 where
  x : ℝ
  y : ℝ
  z : ℝ

def dotV (a b : V3) : ℝ := a.x*b.x + a.y*b.y + a.z*b.z
def crossV (a b : V3) : V3 :=
  ⟨a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x⟩
def subV (a b : V3) : V3 := ⟨a.x-b.x, a.y-b.y, a.z-b.z⟩
def addV (a b : V3) : V3 := ⟨a.x+b.x, a.y+b.y, a.z+b.z⟩

/-- Scalar polynomial sign check for the covariant double commutator. -/
theorem torque_polynomial (u v a b : V3) :
    dotV (subV u v) (addV (crossV (crossV u a) b) (crossV a (crossV v b))) =
      -(dotV (subV u v) (subV u v)) * dotV a b
      + dotV (subV u v) a * dotV (subV u v) b
      + dotV (crossV u v) (crossV a b) := by
  simp only [dotV, crossV, subV, addV]
  ring

/-- Exact vanishing of the scalar torque coefficient for collinear sources. -/
theorem collinear_torque (u v a b : V3)
    (hc : crossV u v = ⟨0, 0, 0⟩) :
    dotV (crossV u v) (crossV a b) = 0 := by
  rw [hc]
  simp [dotV]

/-- Sum of bond-local estimates; the spin-operator bound is the premise. -/
theorem bond_first_moment_bound {ι : Type*} (F : Finset ι)
    (J s : ℝ) (d2 b : ι → ℝ) (hJ : 0 ≤ J)
    (hLocal : ∀ i ∈ F, b i ≤ 2 * s^2 * d2 i) :
    (J/2) * (∑ i ∈ F, b i) ≤ J*s^2*(∑ i ∈ F, d2 i) := by
  have hsum : (∑ i ∈ F, b i) ≤ ∑ i ∈ F, (2*s^2)*d2 i :=
    Finset.sum_le_sum hLocal
  rw [← Finset.mul_sum] at hsum
  calc
    (J/2) * (∑ i ∈ F, b i)
        ≤ (J/2) * ((2*s^2)*(∑ i ∈ F, d2 i)) :=
          mul_le_mul_of_nonneg_left hsum (by positivity)
    _ = J*s^2*(∑ i ∈ F, d2 i) := by ring

/-- Local cosine mode equation for the signed-cycle dispersion. -/
theorem cosine_mode (t q : ℝ) :
    2 * Real.cos t - Real.cos (t-q) - Real.cos (t+q) =
      (2-2*Real.cos q)*Real.cos t := by
  rw [Real.cos_sub, Real.cos_add]
  ring

theorem dispersion_half_angle (q : ℝ) :
    2-2*Real.cos q = 4*(Real.sin (q/2))^2 := by
  have h := Real.cos_two_mul (q/2)
  have hq : 2*(q/2) = q := by ring
  rw [hq] at h
  nlinarith [Real.sin_sq_add_cos_sq (q/2)]

/-- A positive finite source measure gives the threshold-times-weight bound. -/
theorem spectral_threshold {ι : Type*} (F : Finset ι)
    (w E : ι → ℝ) (δ : ℝ)
    (hw : ∀ i ∈ F, 0 ≤ w i) (hE : ∀ i ∈ F, δ ≤ E i) :
    δ * (∑ i ∈ F, w i) ≤ ∑ i ∈ F, E i * w i := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum (fun i hi => mul_le_mul_of_nonneg_right (hE i hi) (hw i hi))

theorem susceptibility_kernel (E δ ξ : ℝ) (hδ : 0 < δ) (hE : δ ≤ E) :
    2*E/(E^2+ξ^2) ≤ 2/δ := by
  have hp : 0 < E := lt_of_lt_of_le hδ hE
  have hd : 0 < E^2+ξ^2 := by positivity
  apply (div_le_div_iff₀ hd hδ).2
  have ht : 0 ≤ E*(E-δ) := mul_nonneg hp.le (sub_nonneg.mpr hE)
  nlinarith [sq_nonneg ξ]

theorem susceptibility_sum {ι : Type*} (F : Finset ι)
    (w E : ι → ℝ) (δ ξ : ℝ) (hδ : 0 < δ)
    (hw : ∀ i ∈ F, 0 ≤ w i) (hE : ∀ i ∈ F, δ ≤ E i) :
    (∑ i ∈ F, (2*E i/(E i^2+ξ^2))*w i) ≤ (2/δ)*(∑ i ∈ F, w i) := by
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum (fun i hi =>
    mul_le_mul_of_nonneg_right (susceptibility_kernel (E i) δ ξ hδ (hE i hi)) (hw i hi))

/-- Finite positive moments on inverse energies satisfy log-convexity. -/
theorem finite_moment_log_convex {ι : Type*} (F : Finset ι)
    (w r : ι → ℝ) (n : ℕ) (hw : ∀ i ∈ F, 0 ≤ w i)
    (hr : ∀ i ∈ F, 0 ≤ r i) :
    (∑ i ∈ F, w i * r i^(n+1))^2 ≤
      (∑ i ∈ F, w i * r i^n) * (∑ i ∈ F, w i * r i^(n+2)) := by
  apply Finset.sum_sq_le_sum_mul_sum_of_sq_eq_mul F
  · exact fun i hi => mul_nonneg (hw i hi) (pow_nonneg (hr i hi) _)
  · exact fun i hi => mul_nonneg (hw i hi) (pow_nonneg (hr i hi) _)
  · intro i hi
    have hn : n+2 = (n+1)+1 := by omega
    rw [hn]
    simp only [pow_succ]
    ring

theorem moment_ratio_monotone (m0 m1 m2 : ℝ) (h1 : 0 < m1) (h2 : 0 < m2)
    (h : m1^2 ≤ m0*m2) : m1/m2 ≤ m0/m1 := by
  apply (div_le_div_iff₀ h2 h1).2
  simpa [pow_two] using h

theorem variance_bound (δ g m k lam : ℝ) (hδ : 0 < δ)
    (hlo : δ*g ≤ m) (hhi : m ≤ k*lam) : g ≤ k*lam/δ := by
  apply (le_div_iff₀ hδ).2
  simpa [mul_comm] using le_trans hlo hhi

theorem response_bound (δ g m k lam χ : ℝ) (hδ : 0 < δ)
    (hlo : δ*g ≤ m) (hhi : m ≤ k*lam) (hχ : χ ≤ (2/δ)*g) :
    χ ≤ 2*k*lam/δ^2 := by
  calc
    χ ≤ (2/δ)*g := hχ
    _ ≤ (2/δ)*(k*lam/δ) :=
      mul_le_mul_of_nonneg_left (variance_bound δ g m k lam hδ hlo hhi) (by positivity)
    _ = 2*k*lam/δ^2 := by field_simp [hδ.ne'] <;> ring

/-- Both bounds for an explicitly specified finite source measure. -/
theorem finite_decoupling {ι : Type*} (F : Finset ι) (w E : ι → ℝ)
    (δ k lam ξ : ℝ) (hδ : 0 < δ)
    (hw : ∀ i ∈ F, 0 ≤ w i) (hE : ∀ i ∈ F, δ ≤ E i)
    (hM : (∑ i ∈ F, E i*w i) ≤ k*lam) :
    (∑ i ∈ F, w i) ≤ k*lam/δ ∧
    (∑ i ∈ F, (2*E i/(E i^2+ξ^2))*w i) ≤ 2*k*lam/δ^2 := by
  have hlo := spectral_threshold F w E δ hw hE
  have hc := susceptibility_sum F w E δ ξ hδ hw hE
  exact ⟨variance_bound _ _ _ _ _ hδ hlo hM,
    response_bound _ _ _ _ _ _ hδ hlo hM hc⟩

/-- Explicit epsilon formulation of suppression; no limit identification assumed. -/
theorem bounded_response_vanishes (a b : ℕ → ℝ) (C : ℝ) (hC : 0 < C)
    (hb : ∀ n, a n ≤ C*b n)
    (hsoft : ∀ ε : ℝ, 0 < ε → ∃ N : ℕ, ∀ n ≥ N, b n < ε) :
    ∀ ε : ℝ, 0 < ε → ∃ N : ℕ, ∀ n ≥ N, a n < ε := by
  intro ε hε
  obtain ⟨N, hN⟩ := hsoft (ε/C) (by positivity)
  refine ⟨N, ?_⟩
  intro n hn
  have h := (lt_div_iff₀ hC).1 (hN n hn)
  exact lt_of_le_of_lt (hb n) (by simpa [mul_comm] using h)

/-- Persistent positive source weight and a vanishing upper moment force
    collapse of the source threshold (epsilon criterion). -/
theorem soft_threshold_collapse (δ g lam : ℕ → ℝ) (k gstar : ℝ)
    (hk : 0 < k) (hgstar : 0 < gstar) (hδ : ∀ n, 0 ≤ δ n)
    (hweight : ∀ n, gstar ≤ g n) (hupper : ∀ n, δ n*g n ≤ k*lam n)
    (hsoft : ∀ ε : ℝ, 0 < ε → ∃ N : ℕ, ∀ n ≥ N, lam n < ε) :
    ∀ ε : ℝ, 0 < ε → ∃ N : ℕ, ∀ n ≥ N, δ n < ε := by
  intro ε hε
  obtain ⟨N, hN⟩ := hsoft (ε*gstar/k) (by positivity)
  refine ⟨N, ?_⟩
  intro n hn
  have h1 : δ n*gstar ≤ δ n*g n :=
    mul_le_mul_of_nonneg_left (hweight n) (hδ n)
  have h2 : k*lam n < ε*gstar := by
    have hh := (lt_div_iff₀ hk).1 (hN n hn)
    simpa [mul_comm] using hh
  have h3 := lt_of_le_of_lt (le_trans h1 (hupper n)) h2
  by_contra h
  have h4 := mul_le_mul_of_nonneg_right (le_of_not_gt h) hgstar.le
  linarith

theorem rescaled_response_bound (Z χ K lam : ℝ) (h : χ ≤ K*lam) :
    Z^2*χ ≤ K*(Z^2*lam) := by
  calc
    Z^2*χ ≤ Z^2*(K*lam) := mul_le_mul_of_nonneg_left h (sq_nonneg Z)
    _ = K*(Z^2*lam) := by ring

/-- A persistent rescaled response forces a lower bound on Z² times softness. -/
theorem normalization_necessary (Z χ K lam ε : ℝ) (hK : 0 < K)
    (hχ : χ ≤ K*lam) (hε : ε ≤ Z^2*χ) :
    ε/K ≤ Z^2*lam := by
  apply (div_le_iff₀ hK).2
  simpa [mul_comm] using le_trans hε (rescaled_response_bound Z χ K lam hχ)

end

#print axioms commutator_product
#print axioms torque_polynomial
#print axioms collinear_torque
#print axioms bond_first_moment_bound
#print axioms cosine_mode
#print axioms dispersion_half_angle
#print axioms spectral_threshold
#print axioms susceptibility_kernel
#print axioms susceptibility_sum
#print axioms finite_moment_log_convex
#print axioms moment_ratio_monotone
#print axioms variance_bound
#print axioms response_bound
#print axioms finite_decoupling
#print axioms bounded_response_vanishes
#print axioms soft_threshold_collapse
#print axioms rescaled_response_bound
#print axioms normalization_necessary
end TFT.Bridge009013
