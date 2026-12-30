import Mathlib

/-!
# This From That — finite spectral distinction layer

This file formalizes the finite compressed-spectrum part of the
Irreducible Spectral Distinction argument.

The analytic input from the Schur-complement reduction is represented by a
finite positive spectral measure of the compressed operator.  The formal
results below then prove, in Lean, (i) the exact three-frequency midpoint
identity, (ii) the Jensen lower bound using an explicit tangent-line
certificate, and (iii) the lower bound against every affine (single-pole)
inverse-response fit.

The separate construction of this compressed measure from a general
unbounded multiplication operator / spectral measure is not claimed here.
-/

namespace ThisFromThat

/-- The scalar kernel appearing in the compressed resolvent measure. -/
def kernel (t x : ℝ) : ℝ :=
  1 / ((1 + t * x) * (1 + 2 * t * x))

/-- Slope of the tangent line to `x ↦ kernel t x` at `b`. -/
def tangentSlope (t b : ℝ) : ℝ :=
  -(t * (3 + 4 * t * b)) / (((1 + t * b) * (1 + 2 * t * b)) ^ 2)

/-- Exact tangent-remainder identity.  Its right-hand side is manifestly
nonnegative when `t`, `x`, and `b` are nonnegative. -/
theorem kernel_tangent_identity {t x b : ℝ}
    (ht : 0 ≤ t) (hx : 0 ≤ x) (hb : 0 ≤ b) :
    kernel t x - kernel t b - tangentSlope t b * (x - b) =
      ((t * (x - b)) ^ 2 *
        (4 * (t * b) ^ 2 + 8 * (t * b) * (t * x) +
          12 * (t * b) + 6 * (t * x) + 7)) /
        ((((1 + t * b) * (1 + 2 * t * b)) ^ 2) *
          ((1 + t * x) * (1 + 2 * t * x))) := by
  have hdx : (1 + t * x) * (1 + 2 * t * x) ≠ 0 := by positivity
  have hdb : (1 + t * b) * (1 + 2 * t * b) ≠ 0 := by positivity
  unfold kernel tangentSlope
  field_simp [hdx, hdb]
  <;> ring

/-- The kernel lies above its tangent line on the nonnegative half-line. -/
theorem kernel_tangent_lower {t x b : ℝ}
    (ht : 0 ≤ t) (hx : 0 ≤ x) (hb : 0 ≤ b) :
    kernel t b + tangentSlope t b * (x - b) ≤ kernel t x := by
  have hid := kernel_tangent_identity ht hx hb
  have hpoly :
      0 ≤ 4 * (t * b) ^ 2 + 8 * (t * b) * (t * x) +
        12 * (t * b) + 6 * (t * x) + 7 := by
    positivity
  have hden :
      0 < (((1 + t * b) * (1 + 2 * t * b)) ^ 2) *
        ((1 + t * x) * (1 + 2 * t * x)) := by
    positivity
  have hrem :
      0 ≤ ((t * (x - b)) ^ 2 *
        (4 * (t * b) ^ 2 + 8 * (t * b) * (t * x) +
          12 * (t * b) + 6 * (t * x) + 7)) /
        ((((1 + t * b) * (1 + 2 * t * b)) ^ 2) *
          ((1 + t * x) * (1 + 2 * t * x))) := by
    exact div_nonneg
      (mul_nonneg (sq_nonneg _) hpoly)
      (le_of_lt hden)
  linarith

/-- Finite positive spectral data for the Schur-compressed operator.

`weight` records the finite positive spectral measure associated with the
fluctuation vector. `mass` is its total mass `v`, and `mean` is its normalized
first moment `β`.  The centered-moment equation is equivalent to
`∑ weight i * point i = mass * mean`.
-/
structure FiniteCompressedSpectrum (ι : Type*) [Fintype ι] where
  weight : ι → ℝ
  point : ι → ℝ
  mass : ℝ
  mean : ℝ
  weight_nonneg : ∀ i, 0 ≤ weight i
  point_nonneg : ∀ i, 0 ≤ point i
  mass_pos : 0 < mass
  mean_nonneg : 0 ≤ mean
  total_mass : (∑ i, weight i) = mass
  centered_first_moment : (∑ i, weight i * (point i - mean)) = 0

namespace FiniteCompressedSpectrum

variable {ι : Type*} [Fintype ι]

/-- The Stieltjes resolvent remainder of the compressed spectral measure. -/
def resolventRemainder (S : FiniteCompressedSpectrum ι) (t : ℝ) : ℝ :=
  ∑ i, S.weight i / (1 + t * S.point i)

/-- Inverse response in the finite Schur-complement representation. -/
def inverseResponse (S : FiniteCompressedSpectrum ι) (t : ℝ) : ℝ :=
  1 + t - t ^ 2 * S.resolventRemainder t

/-- Three-frequency midpoint difference of the inverse response. -/
def midpointDefect (S : FiniteCompressedSpectrum ι) (t : ℝ) : ℝ :=
  S.inverseResponse t - (S.inverseResponse 0 + S.inverseResponse (2 * t)) / 2

/-- The surviving compressed spectral distinction. -/
def distinction (S : FiniteCompressedSpectrum ι) (t : ℝ) : ℝ :=
  t ^ 2 * (∑ i, S.weight i * kernel t (S.point i))

/-- The midpoint difference exactly removes the affine single-energy part
of the Schur-complement inverse response. -/
theorem midpointDefect_eq_distinction
    (S : FiniteCompressedSpectrum ι) {t : ℝ} (ht : 0 ≤ t) :
    S.midpointDefect t = S.distinction t := by
  have hterm : ∀ i,
      2 * (S.weight i / (1 + 2 * t * S.point i)) -
        S.weight i / (1 + t * S.point i) =
          S.weight i / ((1 + t * S.point i) * (1 + 2 * t * S.point i)) := by
    intro i
    have h1 : 1 + t * S.point i ≠ 0 := by positivity
    have h2 : 1 + 2 * t * S.point i ≠ 0 := by positivity
    field_simp [h1, h2]
    <;> ring
  have hsum :
      2 * S.resolventRemainder (2 * t) - S.resolventRemainder t =
        ∑ i, S.weight i /
          ((1 + t * S.point i) * (1 + 2 * t * S.point i)) := by
    unfold resolventRemainder
    rw [Finset.mul_sum, Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro i hi
    exact hterm i
  calc
    S.midpointDefect t =
        t ^ 2 * (2 * S.resolventRemainder (2 * t) -
          S.resolventRemainder t) := by
      simp [midpointDefect, inverseResponse]
      ring
    _ = t ^ 2 *
        (∑ i, S.weight i /
          ((1 + t * S.point i) * (1 + 2 * t * S.point i))) := by
      rw [hsum]
    _ = S.distinction t := by
      simp [distinction, kernel]

/-- Finite-measure Jensen bound, proved by summing the explicit tangent-line
certificate rather than appealing to an unelaborated convexity assertion. -/
theorem distinction_lower_bound
    (S : FiniteCompressedSpectrum ι) {t : ℝ} (ht : 0 ≤ t) :
    t ^ 2 * S.mass / ((1 + t * S.mean) * (1 + 2 * t * S.mean)) ≤
      S.distinction t := by
  let s : ℝ := tangentSlope t S.mean
  have hpoint : ∀ i,
      S.weight i * (kernel t S.mean + s * (S.point i - S.mean)) ≤
        S.weight i * kernel t (S.point i) := by
    intro i
    apply mul_le_mul_of_nonneg_left
    · exact kernel_tangent_lower ht (S.point_nonneg i) S.mean_nonneg
    · exact S.weight_nonneg i
  have hsum :
      (∑ i, S.weight i *
        (kernel t S.mean + s * (S.point i - S.mean))) ≤
      ∑ i, S.weight i * kernel t (S.point i) := by
    apply Finset.sum_le_sum
    intro i hi
    exact hpoint i
  have hfirst :
      (∑ i, S.weight i * kernel t S.mean) = S.mass * kernel t S.mean := by
    rw [← Finset.sum_mul, S.total_mass]
  have hsecond :
      (∑ i, S.weight i * (s * (S.point i - S.mean))) = 0 := by
    calc
      (∑ i, S.weight i * (s * (S.point i - S.mean))) =
          ∑ i, s * (S.weight i * (S.point i - S.mean)) := by
            apply Finset.sum_congr rfl
            intro i hi
            ring
      _ = s * (∑ i, S.weight i * (S.point i - S.mean)) := by
            rw [Finset.mul_sum]
      _ = 0 := by rw [S.centered_first_moment]; ring
  have hcollapse :
      (∑ i, S.weight i *
        (kernel t S.mean + s * (S.point i - S.mean))) =
          S.mass * kernel t S.mean := by
    calc
      (∑ i, S.weight i *
        (kernel t S.mean + s * (S.point i - S.mean))) =
          (∑ i, S.weight i * kernel t S.mean) +
            (∑ i, S.weight i * (s * (S.point i - S.mean))) := by
              simp_rw [mul_add]
              rw [Finset.sum_add_distrib]
      _ = S.mass * kernel t S.mean := by rw [hfirst, hsecond]; ring
  have hcore :
      S.mass * kernel t S.mean ≤
        ∑ i, S.weight i * kernel t (S.point i) := by
    calc
      S.mass * kernel t S.mean =
          ∑ i, S.weight i *
            (kernel t S.mean + s * (S.point i - S.mean)) := by
              rw [← hcollapse]
      _ ≤ ∑ i, S.weight i * kernel t (S.point i) := hsum
  have hden : 0 < (1 + t * S.mean) * (1 + 2 * t * S.mean) := by
    positivity
  have hconvert :
      t ^ 2 * S.mass / ((1 + t * S.mean) * (1 + 2 * t * S.mean)) =
        t ^ 2 * (S.mass * kernel t S.mean) := by
    unfold kernel
    field_simp [ne_of_gt hden]
    <;> ring
  unfold distinction
  rw [hconvert]
  exact mul_le_mul_of_nonneg_left hcore (sq_nonneg t)

/-- Strict positivity of the lower bound whenever the compressed spectral
measure has positive mass and positive frequency. -/
theorem distinction_pos
    (S : FiniteCompressedSpectrum ι) {t : ℝ} (ht : 0 < t) :
    0 < S.distinction t := by
  have hlow := S.distinction_lower_bound (le_of_lt ht)
  have hden : 0 < (1 + t * S.mean) * (1 + 2 * t * S.mean) := by
    positivity
  have hbound :
      0 < t ^ 2 * S.mass /
        ((1 + t * S.mean) * (1 + 2 * t * S.mean)) := by
    apply div_pos
    · exact mul_pos (pow_pos ht 2) S.mass_pos
    · exact hden
  exact lt_of_lt_of_le hbound hlow

end FiniteCompressedSpectrum

/-- A universal three-point lower bound against an arbitrary affine fit.
The theorem is stronger than needed for single-pole models: no positivity
assumptions on the fitted intercept or slope are required. -/
theorem affine_fit_midpoint_error
    {q0 q1 q2 A B t eps : ℝ}
    (h0 : |q0 - A| ≤ eps)
    (h1 : |q1 - (A + B * t)| ≤ eps)
    (h2 : |q2 - (A + 2 * B * t)| ≤ eps)
    (heps : 0 ≤ eps) :
    q1 - (q0 + q2) / 2 ≤ 2 * eps := by
  have h0neg : A - q0 ≤ eps := by
    calc
      A - q0 = -(q0 - A) := by ring
      _ ≤ |q0 - A| := neg_le_abs _
      _ ≤ eps := h0
  have h1pos : q1 - (A + B * t) ≤ eps :=
    le_trans (le_abs_self _) h1
  have h2neg : A + 2 * B * t - q2 ≤ eps := by
    calc
      A + 2 * B * t - q2 = -(q2 - (A + 2 * B * t)) := by ring
      _ ≤ |q2 - (A + 2 * B * t)| := neg_le_abs _
      _ ≤ eps := h2
  have hidentity :
      q1 - (q0 + q2) / 2 =
        (q1 - (A + B * t)) +
          ((A - q0) + (A + 2 * B * t - q2)) / 2 := by
    ring
  rw [hidentity]
  linarith [h0neg, h1pos, h2neg]

/-- Therefore any affine single-pole inverse-response fit has minimax
three-frequency error at least half the midpoint defect. -/
theorem affine_fit_error_ge_half_midpoint_defect
    {q0 q1 q2 A B t eps : ℝ}
    (h0 : |q0 - A| ≤ eps)
    (h1 : |q1 - (A + B * t)| ≤ eps)
    (h2 : |q2 - (A + 2 * B * t)| ≤ eps)
    (heps : 0 ≤ eps) :
    (q1 - (q0 + q2) / 2) / 2 ≤ eps := by
  have h := affine_fit_midpoint_error h0 h1 h2 heps
  linarith

end ThisFromThat
