import Mathlib.Tactic
import Mathlib.LinearAlgebra.BilinearForm.Basic

/-! COSMO-024 / BRIDGE-014 many-body foundations.
These are algebraic identities on scalar components and an abstract real
bilinear form. Spin-network and gauge-operator constructions are analytic
inputs, not formalized SU(2) representation theory. -/
namespace TFT.COSMO.MetricSource
noncomputable section

def centered (a b : ℝ) : ℝ := (a-b)/2
def remainder (a b : ℝ) : ℝ := (a+b)/2

theorem flux_partition (a b : ℝ) :
    centered a b ^ 2 + remainder a b ^ 2 = (a^2+b^2)/2 := by
  unfold centered remainder
  ring

theorem centered_swap (a b : ℝ) :
    centered b a = -centered a b := by unfold centered; ring

theorem remainder_swap (a b : ℝ) :
    remainder b a = remainder a b := by unfold remainder; ring

theorem wilson_partition (s normSq : ℝ) (hu : s^2+normSq=1) :
    normSq+(1-s)^2 = 2-2*s := by nlinarith

theorem gauss_cross (a b cross : ℝ) (ha : a=3/4) (hb : b=3/4)
    (hg : a+b+2*cross=0) : cross= -3/4 := by linarith

/-- Variation of M = g / sqrt(det g) at I, restricted to a plaquette corner. -/
def cornerResponse (hii hjj hkk hij si sj : ℝ) : ℝ :=
    (3/8)*(hii-(hii+hjj+hkk)/2) +
    (3/8)*(hjj-(hii+hjj+hkk)/2) +
    2*hij*(si*sj/4)*(-3/4)

theorem corner_reduction (hii hjj hkk hij si sj : ℝ) :
    cornerResponse hii hjj hkk hij si sj = -(3/8)*(hkk+si*sj*hij) := by
  unfold cornerResponse
  ring

def plusProbe (d s : ℝ) : ℝ := -(3/8)*(d+s)
def minusProbe (d s : ℝ) : ℝ := -(3/8)*(d-s)

theorem recover_diagonal (d s : ℝ) :
    -(4/3)*(plusProbe d s + minusProbe d s)=d := by
  unfold plusProbe minusProbe
  ring

theorem recover_shear (d s : ℝ) :
    -(4/3)*(plusProbe d s - minusProbe d s)=s := by
  unfold plusProbe minusProbe
  ring

def response (h : Fin 3 → Bool → ℝ) (i : Fin 3) (b : Bool) : ℝ :=
    if b then plusProbe (h i false) (h i true)
    else minusProbe (h i false) (h i true)

theorem response_injective : Function.Injective response := by
  intro h k hk
  funext i b
  have hp : plusProbe (h i false) (h i true) =
      plusProbe (k i false) (k i true) := by
    simpa [response] using congrFun (congrFun hk i) true
  have hm : minusProbe (h i false) (h i true) =
      minusProbe (k i false) (k i true) := by
    simpa [response] using congrFun (congrFun hk i) false
  cases b
  · have h1 := recover_diagonal (h i false) (h i true)
    have h2 := recover_diagonal (k i false) (k i true)
    linarith
  · have h1 := recover_shear (h i false) (h i true)
    have h2 := recover_shear (k i false) (k i true)
    linarith

theorem uniform_shear_cancel (s : ℝ) :
    2*plusProbe 0 s + 2*minusProbe 0 s = 0 := by
  unfold plusProbe minusProbe
  ring

theorem block_det : (-3/8 : ℚ)* (3/8) - (-3/8)*(-3/8) = -9/32 := by norm_num

theorem paired_det : (-9/32 : ℚ)^3 = -729/32768 := by norm_num

theorem paired_norm (d s : ℝ) :
    plusProbe d s ^ 2 + minusProbe d s ^ 2 = (9/32)*(d^2+s^2) := by
  unfold plusProbe minusProbe
  ring

theorem many_body_probe_norm {ι : Type*} (S : Finset ι) (d s : ι → ℝ) :
    (∑ i ∈ S, ((plusProbe (d i) (s i))^2 + (minusProbe (d i) (s i))^2)) =
      (9/32) * ∑ i ∈ S, ((d i)^2+(s i)^2) := by
  simp_rw [paired_norm, Finset.mul_sum]

-- Exact electric plaquette branches for a single metric insertion.
def electricPlus (a b c : ℝ) : ℝ := 9/4+(3/8)*(a+b-c)
def electricMinus (a b c : ℝ) : ℝ := 9/4+(3/8)*(a+b+c)

theorem electric_pair_sum (a b c : ℝ) :
    (4/3)*(electricPlus a b c+electricMinus a b c-9/2)=a+b := by
  unfold electricPlus electricMinus
  ring

theorem electric_pair_difference (a b c : ℝ) :
    (4/3)*(electricMinus a b c-electricPlus a b c)=c := by
  unfold electricPlus electricMinus
  ring

theorem recover_metric_diagonal (a b c : ℝ) :
    ((a+b)+(a+c)-(b+c))/2=a := by ring

theorem electric_flat : electricPlus 1 1 0 = 3 ∧ electricMinus 1 1 0 = 3 := by
  norm_num [electricPlus,electricMinus]

-- Scalar determinant identity underlying inversion g = M / det M.
theorem determinant_scale_inverse (r : ℝ) (hr : 0 < r) :
    (r^2 / r^3) = 1/r := by
  field_simp [ne_of_gt hr]
  ring

theorem clover_variance_nonnegative (a b c d : ℝ) :
    0 ≤ (a^2+b^2+c^2+d^2)/4-((a+b+c+d)/4)^2 := by
  nlinarith [sq_nonneg (a-b), sq_nonneg (a-c), sq_nonneg (a-d),
    sq_nonneg (b-c), sq_nonneg (b-d), sq_nonneg (c-d)]

theorem shear_fourier_factor {R : Type*} [CommRing R] (z w : R) :
    1-z-w+z*w = (1-z)*(1-w) := by ring

section Backreaction
variable {V : Type*} [AddCommGroup V] [Module ℝ V]
variable (C : LinearMap.BilinForm ℝ V) (t : V →ₗ[ℝ] ℝ)

noncomputable def energy (h : V) : ℝ := C h h / 2 + t h

/-- A stationary solution of a symmetric stiffness problem is the minimizer if
the form is positive. Nothing here derives that stiffness from a lattice. -/
theorem stationary_difference (hs : ∀ x y, C x y = C y x)
    (h v : V) (stat : ∀ w, C h w + t w = 0) :
    energy C t (h+v) - energy C t h = C v v / 2 := by
  unfold energy
  rw [C.add_left,C.add_right,C.add_right,map_add]
  rw [hs v h]
  linarith [stat v]

theorem stationary_minimum (hs : ∀ x y, C x y = C y x)
    (pos : ∀ v, 0 ≤ C v v) (h v : V)
    (stat : ∀ w, C h w + t w = 0) :
    energy C t h ≤ energy C t (h+v) := by
  linarith [stationary_difference C t hs h v stat,pos v]

theorem stationary_strict (hs : ∀ x y, C x y = C y x)
    (pos : ∀ v, v ≠ 0 → 0 < C v v) (h v : V)
    (hv : v ≠ 0) (stat : ∀ w, C h w + t w = 0) :
    energy C t h < energy C t (h+v) := by
  linarith [stationary_difference C t hs h v stat,pos v hv]
end Backreaction

#print axioms flux_partition
#print axioms centered_swap
#print axioms remainder_swap
#print axioms wilson_partition
#print axioms gauss_cross
#print axioms corner_reduction
#print axioms recover_diagonal
#print axioms recover_shear
#print axioms response_injective
#print axioms uniform_shear_cancel
#print axioms block_det
#print axioms paired_det
#print axioms paired_norm
#print axioms many_body_probe_norm
#print axioms electric_pair_sum
#print axioms electric_pair_difference
#print axioms recover_metric_diagonal
#print axioms electric_flat
#print axioms determinant_scale_inverse
#print axioms clover_variance_nonnegative
#print axioms shear_fourier_factor
#print axioms stationary_difference
#print axioms stationary_minimum
#print axioms stationary_strict

end
end TFT.COSMO.MetricSource
