import Mathlib

/-! Exact algebra of a symmetric two-dimensional face metric. The density is
the positive square root of the absolute determinant; no continuum or
microscopic selection assertion is made. -/
namespace TFT.Polyakov
noncomputable section

def det (a b c : ℝ) : ℝ := a*c-b*b

def num (a b c p q r : ℝ) : ℝ := c*p-2*b*q+a*r

def trace (a b c p q r : ℝ) : ℝ := num a b c p q r / det a b c

def face (s a b c p q r : ℝ) : ℝ := s * trace a b c p q r

theorem det_scale (a b c l : ℝ) :
    det (l*a) (l*b) (l*c) = l^2 * det a b c := by
  unfold det
  ring

theorem density_scale (a b c l : ℝ) (hl : 0 < l) :
    Real.sqrt |det (l*a) (l*b) (l*c)| =
      l * Real.sqrt |det a b c| := by
  rw [det_scale, abs_mul, abs_of_nonneg (sq_nonneg l),
      Real.sqrt_mul (sq_nonneg l), Real.sqrt_sq (le_of_lt hl)]

theorem trace_scale (a b c p q r l : ℝ)
    (hd : det a b c ≠ 0) (hl : l ≠ 0) :
    trace (l*a) (l*b) (l*c) p q r = trace a b c p q r / l := by
  unfold trace
  rw [det_scale]
  have hn : num (l*a) (l*b) (l*c) p q r = l * num a b c p q r := by
    unfold num
    ring
  rw [hn]
  field_simp; ring

theorem weyl (a b c p q r l : ℝ) (hd : det a b c ≠ 0) (hl : 0 < l) :
    face (Real.sqrt |det (l*a) (l*b) (l*c)|) (l*a) (l*b) (l*c) p q r =
      face (Real.sqrt |det a b c|) a b c p q r := by
  unfold face
  rw [density_scale a b c l hl, trace_scale a b c p q r l hd (ne_of_gt hl)]
  field_simp; ring

theorem stress_trace (a b c p q r : ℝ) (hd : det a b c ≠ 0) :
    trace a b c (p-a*trace a b c p q r/2)
      (q-b*trace a b c p q r/2) (r-c*trace a b c p q r/2) = 0 := by
  unfold trace num det at *
  field_simp [hd]; ring

theorem stress_stationary (a b c : ℝ) (hd : det a b c ≠ 0) :
    trace a b c a b c = 2 := by
  unfold trace num det at *
  field_simp [hd]; ring

theorem stress_weyl (a b c p q r l : ℝ) (hd : det a b c ≠ 0) (hl : l ≠ 0) :
    p-(l*a)*trace (l*a) (l*b) (l*c) p q r/2 = p-a*trace a b c p q r/2 ∧
    q-(l*b)*trace (l*a) (l*b) (l*c) p q r/2 = q-b*trace a b c p q r/2 ∧
    r-(l*c)*trace (l*a) (l*b) (l*c) p q r/2 = r-c*trace a b c p q r/2 := by
  rw [trace_scale a b c p q r l hd hl]
  constructor
  · field_simp; ring
  · constructor <;> (field_simp; ring)

-- Algebraic first-variation identity for the inverse-metric direction.
-- Its geometric interpretation uses the usual derivative of the determinant.
theorem inverse_variation (a b c p q r u v w : ℝ) :
    u*(p-a*trace a b c p q r/2) +
      2*v*(q-b*trace a b c p q r/2) +
      w*(r-c*trace a b c p q r/2) =
    u*p+2*v*q+w*r-(a*u+2*b*v+c*w)*trace a b c p q r/2 := by
  ring

-- The stress equation is exactly proportionality with the half-trace.
theorem stress_zero_iff (a b c p q r : ℝ) :
    (p-a*trace a b c p q r/2 = 0 ∧ q-b*trace a b c p q r/2 = 0 ∧
      r-c*trace a b c p q r/2 = 0) ↔
    (p=a*(trace a b c p q r/2) ∧ q=b*(trace a b c p q r/2) ∧
      r=c*(trace a b c p q r/2)) := by
  constructor <;> intro h
  · obtain ⟨hp,hq,hr⟩ := h
    exact ⟨by linarith, by linarith, by linarith⟩
  · obtain ⟨hp,hq,hr⟩ := h
    exact ⟨by linarith, by linarith, by linarith⟩

-- On the positive conformal branch h = l gamma, the normalized
-- Polyakov density reduces to twice the induced area density.
theorem stationary_area (a b c l : ℝ) (hd : det a b c ≠ 0) (hl : 0 < l) :
    face (Real.sqrt |det (l*a) (l*b) (l*c)|) (l*a) (l*b) (l*c) a b c =
      2 * Real.sqrt |det a b c| := by
  rw [weyl a b c a b c l hd hl]
  unfold face
  rw [stress_stationary a b c hd]
  ring

-- Historical WP.172 for one embedding component; sum over target
-- components gives the Euclidean target version.
theorem switch_energy (a b c d : ℝ) :
    ((a-c)^2+(b-d)^2-(a-b)^2-(c-d)^2)/2 =
      (a-d)*(b-c) := by
  ring

#print axioms det_scale
#print axioms density_scale
#print axioms trace_scale
#print axioms weyl
#print axioms stress_trace
#print axioms stress_stationary
#print axioms stress_weyl
#print axioms inverse_variation
#print axioms stress_zero_iff
#print axioms stationary_area
#print axioms switch_energy

end
end TFT.Polyakov
