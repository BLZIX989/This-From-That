import Mathlib

namespace TFT.MID.LimitingSelection

theorem hessian_coefficient : (4:ℝ)/3 ≤ (6/5)^2 := by norm_num

theorem hessian_square (a b : ℝ) :
    4*a^2*b^2+b^4 ≤ (4/3)*(a^2+b^2)^2 := by
  have h : 0 ≤ (2*a^2-b^2)^2 := sq_nonneg _
  calc
    4*a^2*b^2+b^4 = (4/3)*(a^2+b^2)^2-(2*a^2-b^2)^2/3 := by ring
    _ ≤ (4/3)*(a^2+b^2)^2 := by linarith only [h]

theorem interpolation_variance (a b c d : ℝ) :
    1-(a^2+b^2+c^2+d^2)+2*a*b ≤ 1 := by
  nlinarith only [sq_nonneg (a-b), sq_nonneg c, sq_nonneg d]

theorem edge_variance (t : ℝ) : 2*t*(1-t) ≤ 1/2 := by
  nlinarith only [sq_nonneg (2*t-1)]

theorem upper_grid_arithmetic :
    (3439:ℝ)/1000+48/(5*64^2) = 110123/32000 := by norm_num

theorem limiting_gap (b c : ℝ)
    (hb : (34421:ℝ)/10000 ≤ b) (hc : c ≤ (110123:ℝ)/32000) :
    (121:ℝ)/160000 ≤ b-c := by linarith

theorem limiting_gap_positive : (0:ℝ) < 121/160000 := by norm_num

theorem scaled_gap (A d : ℝ) (hA : 0 ≤ A) (hd : (121:ℝ)/320000 ≤ d) :
    A*(121/320000) ≤ A*d := mul_le_mul_of_nonneg_left hd hA

theorem nonalternating_edge_arithmetic :
    (34397:ℝ)/10000+24/(5*64^2) = 1101079/320000 := by norm_num

theorem nonalternating_margin :
    (1101079:ℝ)/320000 < 3441/1000 ∧ (3441:ℝ)/1000 < 34421/10000 := by norm_num

theorem local_cutoff (b q M e : ℝ) (h1 : b*M-q ≤ e)
    (h2 : q ≤ (3441/1000)*M) : (b-3441/1000)*M ≤ e := by
  calc
    (b-3441/1000)*M = b*M-(3441/1000)*M := by ring
    _ ≤ e := by linarith only [h1,h2]

theorem coherence_bound (w d p : ℝ) (h : d*p ≤ 2*w) :
    d*p/2 ≤ w := by linarith

theorem pair_tail (r a p : ℝ) (h : p ≤ r*a) :
    1-r*a ≤ 1-p := by linarith

theorem atom_orbit_rank (l k : ℕ) : 8 ∣ 2*l*(4*k) := by
  refine ⟨l*k, ?_⟩
  ring

theorem minimum_rank_not_divisible : ¬ 8 ∣ (4:ℕ) := by decide

theorem rank_eight_orbit (n : ℕ) (hn : 1 ≤ n) (h : 8*n ≤ 8) : n = 1 := by omega

theorem sign_orbit_overlap (r b q d s : ℝ)
    (h1 : r*b^2 ≤ d+s) (h2 : d ≤ r^2*b^2/(2*q)) :
    r*b^2-r^2*b^2/(2*q) ≤ s := by linarith only [h1,h2]

theorem rank_four_coefficient (eta b : ℝ) :
    2*eta^2*b^2*(1-(4:ℝ)/(2*4)) = eta^2*b^2 := by ring

#print axioms hessian_coefficient
#print axioms hessian_square
#print axioms interpolation_variance
#print axioms edge_variance
#print axioms upper_grid_arithmetic
#print axioms limiting_gap
#print axioms limiting_gap_positive
#print axioms scaled_gap
#print axioms nonalternating_edge_arithmetic
#print axioms nonalternating_margin
#print axioms local_cutoff
#print axioms coherence_bound
#print axioms pair_tail
#print axioms atom_orbit_rank
#print axioms minimum_rank_not_divisible
#print axioms rank_eight_orbit
#print axioms sign_orbit_overlap
#print axioms rank_four_coefficient

end TFT.MID.LimitingSelection
