import Mathlib

namespace TFT.MID.RefinementSurvival

theorem gap_three (a b : ℝ) (ha : a ≤ 3416/1000) (hb : 3426/1000 ≤ b) :
    1/100 ≤ b-a := by linarith

theorem gap_four (a b : ℝ) (ha : a ≤ 3421/1000) (hb : 3430/1000 ≤ b) :
    9/1000 ≤ b-a := by linarith

theorem gap_five (a b : ℝ) (ha : a ≤ 3424/1000) (hb : 3432/1000 ≤ b) :
    1/125 ≤ b-a := by linarith

theorem scaled_half_gap (A d gap : ℝ) (hA : 0 ≤ A) (hg : d/2 ≤ gap) :
    A*d/2 ≤ A*gap := by
  have h := mul_le_mul_of_nonneg_left hg hA
  linarith only [h]

theorem localization_loss (C R e : ℝ) :
    4*(2*C/R)*e = (8*C/R)*e := by ring

theorem residual_margin (e q margin : ℝ) (h : q+e < margin) :
    0 < margin-e-q := by linarith

theorem two_off_blocks (a : ℝ) :
    (a+a)/2 = a := by ring

theorem offdiag_fraction (b D O r : ℝ) (hr : r = D+O)
    (h : b^2*D ≤ 4*O) : b^2*r ≤ (4+b^2)*O := by
  rw [hr]
  calc
    b^2*(D+O) = b^2*D+b^2*O := by ring
    _ ≤ 4*O+b^2*O := add_le_add_right h _
    _ = (4+b^2)*O := by ring

theorem coordinate_total (a b c d : ℝ) :
    (a^2+b^2+c^2+d^2)/2 = a^2/2+b^2/2+c^2/2+d^2/2 := by ring

theorem pair_mass (w d p : ℝ) (hw : w ≤ d/2+2*p) :
    (w-d/2)/2 ≤ p := by linarith

theorem pair_lower (w d p : ℝ) (h : d*p ≤ 2*w) :
    d*p/2 ≤ w := by linarith

theorem window_survival (b l h w : ℝ) (ht : b ≤ l+h+w)
    (hl : l ≤ b/4) (hh : h ≤ b/4) : b/2 ≤ w := by linarith

theorem parity_multiplicity (n k : ℕ) (h : n = 2*k) :
    n+n = 4*k := by omega

theorem two_copies (n k : ℕ) (h : n = 4*k) (hk : 1 ≤ k) :
    8 ≤ 2*n := by omega

theorem source_weight_upper (w g : ℝ) (hg : 0 ≤ g) (h : w = 1-g) :
    w ≤ 1 := by linarith

#print axioms gap_three
#print axioms gap_four
#print axioms gap_five
#print axioms scaled_half_gap
#print axioms localization_loss
#print axioms residual_margin
#print axioms two_off_blocks
#print axioms offdiag_fraction
#print axioms coordinate_total
#print axioms pair_mass
#print axioms pair_lower
#print axioms window_survival
#print axioms parity_multiplicity
#print axioms two_copies
#print axioms source_weight_upper

end TFT.MID.RefinementSurvival
