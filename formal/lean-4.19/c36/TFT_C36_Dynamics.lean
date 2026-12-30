import Mathlib
open scoped BigOperators
open Finset
namespace TFT.C36

variable {S P : Type*} [Fintype S] [Fintype P]

/-- Discrete Dirichlet form of a permutation shift, on an arbitrary finite state space. -/
theorem permutation_dirichlet (sigma : S ≃ S) (psi : S → ℝ) :
    (∑ x : S, (psi x)^2) - (∑ x : S, psi x * psi (sigma x)) =
      (∑ x : S, (psi x-psi (sigma x))^2)/2 := by
  have he : (∑ x : S, (psi (sigma x))^2) = ∑ x : S, (psi x)^2 :=
    Equiv.sum_comp sigma (fun x => (psi x)^2)
  have hterm : ∀ x : S, (psi x-psi (sigma x))^2 =
      (psi x)^2 - 2*(psi x*psi (sigma x)) + (psi (sigma x))^2 := by
    intro x
    ring
  simp_rw [hterm]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, he]
  ring

theorem permutation_energy_nonnegative (sigma : S ≃ S) (psi : S → ℝ) :
    0 ≤ (∑ x : S, (psi x)^2) - (∑ x : S, psi x * psi (sigma x)) := by
  rw [permutation_dirichlet]
  exact div_nonneg (sum_nonneg fun _ _ => sq_nonneg _) (by norm_num)

/-- Real quadratic form of the actual finite electric-plus-shift Hamiltonian. -/
theorem microscopic_form_nonnegative
    (electric : S → ℝ) (J : P → ℝ) (sigma : P → S ≃ S) (psi : S → ℝ)
    (he : ∀ x, 0 ≤ electric x) (hj : ∀ p, 0 ≤ J p) :
    0 ≤ (∑ x : S, electric x*(psi x)^2) +
      ∑ p : P, J p*((∑ x : S, (psi x)^2) - ∑ x : S, psi x*psi (sigma p x)) := by
  apply add_nonneg
  · exact sum_nonneg fun x _ => mul_nonneg (he x) (sq_nonneg _)
  · exact sum_nonneg fun p _ => mul_nonneg (hj p) (permutation_energy_nonnegative (sigma p) psi)

theorem eigenvalue_nonnegative (a n : ℝ) (hn : 0 < n) (h : 0 ≤ a*n) : 0 ≤ a := by
  exact nonneg_of_mul_nonneg_left h hn

/-- Scalar spectral gap certificate: when a Rayleigh bound and a vacuum upper
bound are known, the strict inequality is a sufficient, not universal, criterion. -/
theorem gap_from_bounds (e0 e1 vacuumUpper electricLower : ℝ)
    (h0 : e0 ≤ vacuumUpper) (h1 : electricLower ≤ e1) :
    electricLower-vacuumUpper ≤ e1-e0 := by linarith

theorem strict_gap_from_bounds (e0 e1 vacuumUpper electricLower : ℝ)
    (h0 : e0 ≤ vacuumUpper) (h1 : electricLower ≤ e1) (hp : vacuumUpper < electricLower) :
    0 < e1-e0 := by linarith

theorem large_benchmark_magnetic_budget :
    (9570 : ℚ) * (1/19140) = 1/2 := by norm_num

theorem large_benchmark_half_gap (e0 e1 : ℝ)
    (h0 : e0 ≤ 1/2) (h1 : 1 ≤ e1) : 1/2 ≤ e1-e0 := by linarith

end TFT.C36
#print axioms TFT.C36.permutation_dirichlet
#print axioms TFT.C36.permutation_energy_nonnegative
#print axioms TFT.C36.microscopic_form_nonnegative
#print axioms TFT.C36.eigenvalue_nonnegative
#print axioms TFT.C36.gap_from_bounds
#print axioms TFT.C36.strict_gap_from_bounds

#print axioms TFT.C36.large_benchmark_magnetic_budget
#print axioms TFT.C36.large_benchmark_half_gap
