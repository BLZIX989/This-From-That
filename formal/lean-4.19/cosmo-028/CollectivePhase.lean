import Std
/-! COSMO-028: cleared arithmetic and two-line spectral support checks.
Not a formalization of projective Hilbert geometry or the eigensolver. -/
namespace TFT.COSMO.Collective
theorem canonical_bracket_nonzero (m : Int) (hm : 0 < m) : 2*m ≠ 0 := by omega
theorem twice_energy_positive (m : Int) (hm : 0 < m) : 0 < 2*m := by omega
theorem oscillator_cleared (d g : Int) :
    (d*(2*g*g))*d = (2*g*g)*(d*d) := by ac_rfl
theorem symplectic_determinant (m : Int) (hm : m ≠ 0) : (2*m)*(2*m) ≠ 0 := by
  have h : 2*m ≠ 0 := by omega
  exact Int.mul_ne_zero h h
theorem one_line_moment (w e : Int) :
    w*(w*e*e) = (w*e)*(w*e) := by ac_rfl
theorem one_line_frequency (w e : Int) :
    (w*e)*(e*e)=w*e*e*e := by ac_rfl
theorem two_line_cross (a b e f : Int) :
    (a+b)*(a*e*e+b*f*f) - (a*e+b*f)*(a*e+b*f) =
    a*b*(e-f)*(e-f) := by
  simp only [Int.add_mul,Int.mul_add,Int.sub_mul,Int.mul_sub]
  simp only [Int.mul_assoc,Int.mul_comm,Int.mul_left_comm]
  omega
theorem distinct_positive_line_defect (a b e f : Int)
    (ha : 0 < a) (hb : 0 < b) (hne : e ≠ f) :
    a*b*(e-f)*(e-f) ≠ 0 := by
  have hae : a ≠ 0 := by omega
  have hbe : b ≠ 0 := by omega
  have h : e-f ≠ 0 := by omega
  exact Int.mul_ne_zero (Int.mul_ne_zero (Int.mul_ne_zero hae hbe) h) h
theorem two_line_closure (e f k : Int) (he : e*e=k) (hf : f*f=k) : e*e=f*f := by omega
theorem closure_distinct_squares (e f k : Int) (h : e*e ≠ f*f) :
    ¬ (e*e=k ∧ f*f=k) := by omega

#print axioms canonical_bracket_nonzero
#print axioms twice_energy_positive
#print axioms oscillator_cleared
#print axioms symplectic_determinant
#print axioms one_line_moment
#print axioms one_line_frequency
#print axioms two_line_cross
#print axioms distinct_positive_line_defect
#print axioms two_line_closure
#print axioms closure_distinct_squares
end TFT.COSMO.Collective
