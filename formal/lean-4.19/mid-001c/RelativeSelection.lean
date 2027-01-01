import Mathlib

namespace TFT.MID.RelativeSelection

theorem reflection_sign (x y z : ℝ) :
    x - 2*y*z = -(2*y*z - x) := by ring

theorem seam_energy (a b t : ℝ) :
    a*a+b*b-2*t*a*b = (a-b)^2+2*(1-t)*a*b := by ring

theorem sine_defect (t : ℝ) (h0 : 0 ≤ t) (h1 : t ≤ 1) :
    (1-t*t)/2 ≤ 1-t := by nlinarith [sq_nonneg (1-t)]

theorem witness_mu (s t : ℝ) (hs : 3/100 ≤ s)
    (ht : s/2 ≤ 1-t) : 3/200 ≤ 1-t := by linarith

theorem separation_endpoint (b c : ℝ)
    (hb : (3413:ℝ)/1000 ≤ b) (hc : c ≤ (3405:ℝ)/1000) :
    (1:ℝ)/125 ≤ b-c := by linarith

theorem scaled_separation (A b c : ℝ) (ha : 0 ≤ A)
    (h : (1:ℝ)/125 ≤ b-c) : A/125 ≤ A*(b-c) := by
  have hh := mul_le_mul_of_nonneg_left h ha
  linarith only [hh]

theorem ground_shift (A b c : ℝ) :
    A*((4-c)-(4-b))=A*(b-c) := by ring

theorem density_partition (T : ℝ) :
    T/6 + T/6 + 4*T/6 = T := by ring

theorem normalized_weight (d : ℝ) :
    (d/6)*1=d/6 := by ring

theorem modulation_coefficient (h A : ℝ) :
    A * (4 * h^2 / 2) = 2*A*h^2 := by ring

theorem residual_margin (eps res margin : ℝ) (h : res + eps < margin) :
    0 < margin - res - eps := by linarith

theorem moment_window (b l h w : ℝ) (ht : b ≤ l+h+w)
    (hl : l ≤ b/4) (hh : h ≤ b/4) : b/2 ≤ w := by linarith

#print axioms reflection_sign
#print axioms seam_energy
#print axioms sine_defect
#print axioms witness_mu
#print axioms separation_endpoint
#print axioms scaled_separation
#print axioms ground_shift
#print axioms density_partition
#print axioms normalized_weight
#print axioms modulation_coefficient
#print axioms residual_margin
#print axioms moment_window

end TFT.MID.RelativeSelection
