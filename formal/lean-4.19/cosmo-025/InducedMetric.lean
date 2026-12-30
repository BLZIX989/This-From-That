import Mathlib.Tactic

/-! COSMO-025: exact channel/contraction arithmetic and response-kernel
identities. Haar representation theory, analytic perturbation theory and the
operator spectral expansion remain analytic inputs. -/
namespace TFT.COSMO.Induced
noncomputable section

theorem pair_partition : (9/64 : ℚ) + 3/64 = 3/16 := by norm_num

theorem shared_zero_weight : (4 : ℚ)*(1/4)^2*(9/64) = 9/256 := by norm_num
theorem shared_one_weight : (4 : ℚ)*(1/4)^2*(3/64) = 3/256 := by norm_num
theorem vertex_pair_weight : (8 : ℚ)*(1/8)^2*(3/16) = 3/128 := by norm_num

def shearSusceptibility : ℚ :=
  2*((9/256)/(9/2)+(3/256)/(13/2)+(3/128)/6)
def shearInertia : ℚ :=
  2*((9/256)/(9/2)^3+(3/256)/(13/2)^3+(3/128)/6^3)

theorem shear_susceptibility_exact : shearSusceptibility = 45/1664 := by
  norm_num [shearSusceptibility]
theorem shear_inertia_exact : shearInertia = 97853/91113984 := by
  norm_num [shearInertia]
theorem diagonal_susceptibility : (2 : ℚ)*(9/4)/3 = 3/2 := by norm_num
theorem diagonal_inertia : (2 : ℚ)*(9/4)/3^3 = 1/6 := by norm_num

theorem shear_static_coefficient : (2/3 : ℚ) + shearSusceptibility = 3463/4992 := by
  norm_num [shearSusceptibility]
theorem diagonal_static_coefficient : (1/3 : ℚ)+(3/2)=11/6 := by norm_num

theorem shear_normalized_ratio : shearInertia / (2*(1/6)) = 97853/30371328 := by
  norm_num [shearInertia]
theorem anisotropy_strict : 0 < shearInertia / (2*(1/6)) ∧
    shearInertia / (2*(1/6)) < 1/300 := by norm_num [shearInertia]

theorem force_trace_cancellation (hi hj hk : ℝ) :
    -(hk-(hi+hj+hk)/2) +
      ((hi-(hi+hj+hk)/2)+(hj-(hi+hj+hk)/2))/2 =
        -(3/2)*(hk-(hi+hj+hk)/3) := by ring

theorem conformal_force_zero (h : ℝ) :
    -(3/2 : ℝ)*(h-(h+h+h)/3)=0 := by ring

theorem contact_trace (a b c : ℝ) :
    (a-(a+b+c)/2)^2+(b-(a+b+c)/2)^2+(c-(a+b+c)/2)^2 =
      a^2+b^2+c^2-(a+b+c)^2/4 := by ring

theorem static_diagonal_positive (γ : ℝ) (hp : 0 < γ) (hγ : γ ≤ 1/2) :
    0 < 2*γ-(11/6)*γ^2 := by
  have h : 0 ≤ γ*(1/2-γ) := mul_nonneg hp.le (by linarith)
  nlinarith

theorem static_shear_positive (γ : ℝ) (hp : 0 < γ) (hγ : γ ≤ 1/2) :
    0 < 4*γ-(3463/4992)*γ^2 := by
  have h : 0 ≤ γ*(1/2-γ) := mul_nonneg hp.le (by linarith)
  nlinarith

theorem kernel_increment (E w ν : ℝ) (hE : 0 < E) :
    2*w/E - 2*w*E/(E^2+ν^2) =
      2*w*ν^2/(E*(E^2+ν^2)) := by
  have hD : 0 < E^2+ν^2 := by positivity
  field_simp [ne_of_gt hE,ne_of_gt hD]
  ring

theorem kernel_increment_positive (E w ν : ℝ) (hE : 0 < E) (hw : 0 ≤ w) :
    0 ≤ 2*w/E - 2*w*E/(E^2+ν^2) := by
  rw [kernel_increment E w ν hE]
  positivity

theorem inertia_remainder (E w ν : ℝ) (hE : 0 < E) :
    2*w/E - 2*w*E/(E^2+ν^2) =
      ν^2*(2*w/E^3)-2*w*ν^4/(E^3*(E^2+ν^2)) := by
  have hD : 0 < E^2+ν^2 := by positivity
  field_simp [ne_of_gt hE,ne_of_gt hD]
  ring

theorem inertia_nonnegative {ι : Type*} (s : Finset ι) (E w : ι → ℝ)
    (hE : ∀ i ∈ s, 0 < E i) (hw : ∀ i ∈ s, 0 ≤ w i) :
    0 ≤ ∑ i ∈ s, 2*w i/(E i)^3 := by
  apply Finset.sum_nonneg
  intro i hi
  have := hE i hi
  have := hw i hi
  positivity

theorem face_average_symbol {R : Type*} [CommRing R] (z w : R) :
    1+z+w+z*w=(1+z)*(1+w) := by ring

theorem shear_difference_symbol {R : Type*} [CommRing R] (z w : R) :
    1-z-w+z*w=(1-z)*(1-w) := by ring

theorem vertex_inertia_floor : (2 : ℚ)*(3/128)/6^3 = 1/4608 := by norm_num

#print axioms pair_partition
#print axioms shared_zero_weight
#print axioms shared_one_weight
#print axioms vertex_pair_weight
#print axioms shear_susceptibility_exact
#print axioms shear_inertia_exact
#print axioms diagonal_susceptibility
#print axioms diagonal_inertia
#print axioms shear_static_coefficient
#print axioms diagonal_static_coefficient
#print axioms shear_normalized_ratio
#print axioms anisotropy_strict
#print axioms force_trace_cancellation
#print axioms conformal_force_zero
#print axioms contact_trace
#print axioms static_diagonal_positive
#print axioms static_shear_positive
#print axioms kernel_increment
#print axioms kernel_increment_positive
#print axioms inertia_remainder
#print axioms inertia_nonnegative
#print axioms face_average_symbol
#print axioms shear_difference_symbol
#print axioms vertex_inertia_floor
end
end TFT.COSMO.Induced
