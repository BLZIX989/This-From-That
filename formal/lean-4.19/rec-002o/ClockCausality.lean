import Mathlib
namespace TFT.REC.ClockCausality

theorem kinetic_identity (a d c : ℝ)
    (h : (4*c+d)^2=d^2+192*a^2) :
    c^2+d*c/2=12*a^2 := by nlinarith

theorem hubbard_moment_bound (u m0 m1 m2 : ℝ)
    (hu : 0 < u) (h1 : 0 < m1) (h2 : 0 ≤ m2)
    (hm : m1^2 ≤ m0*m2) (hd : u*m0 ≤ 48*m1) :
    u*m1 ≤ 48*m2 := by
  have h := mul_le_mul_of_nonneg_left hm hu.le
  have h' := mul_le_mul_of_nonneg_right hd h2
  have hh : m1*(u*m1) ≤ m1*(48*m2) := by nlinarith only [h,h']
  exact (mul_le_mul_left h1).mp hh

theorem current_second_lower (a b u c m2 : ℝ)
    (ha : 0 < a) (hb : 0 ≤ b) (hba : b ≤ a)
    (hc : 0 ≤ c)
    (hkin : c^2+(u+3*b/4)*c/2=12*a^2)
    (hvar : c^2 ≤ 576*m2) (hU : u*c ≤ 48*m2) :
    a^2/64 ≤ m2 := by
  by_contra! hm
  have hc3 : c < 3*a := by
    by_contra! hn
    nlinarith [mul_nonneg (show 0 ≤ c-3*a by linarith) (show 0 ≤ c+3*a by linarith)]
  have hbc : b*c ≤ 3*a^2 := by
    calc
      b*c ≤ a*c := mul_le_mul_of_nonneg_right hba hc
      _ ≤ 3*a^2 := by nlinarith [mul_nonneg (show 0 ≤ 3*a-c by linarith) ha.le]
  nlinarith only [hkin,hvar,hU,hbc,hm, sq_nonneg a]

theorem tail_lower (a total lo : ℝ)
    (h : a^2/64 ≤ total) (hl : lo ≤ 576*(a/384)^2) :
    3*a^2/256 ≤ total-lo := by nlinarith

theorem amplitude_window (z a h j r w : ℝ)
    (ha : 0 < a) (hh : 0 < h)
    (h1 : z^2*a^2 ≤ 64*h^2*j)
    (h2 : w*h^2 ≤ 576*z^2*r^2) :
    w*a^2 ≤ 36864*j*r^2 := by
  have hA := mul_le_mul_of_nonneg_right h1 (sq_nonneg r)
  have hB := mul_le_mul_of_nonneg_right h2 (sq_nonneg a)
  have hC : h^2*(w*a^2) ≤ h^2*(36864*j*r^2) := by nlinarith only [hA,hB]
  exact (mul_le_mul_left (sq_pos_of_pos hh)).mp hC

theorem defect_square_bound (a u m d : ℝ)
    (hu : 0 < u) (hm : 0 < m)
    (h : m^2 ≤ (96*a)^2*(8*d)) (hd : u*d ≤ 2*m) :
    u*m ≤ 147456*a^2 := by
  have h1 := mul_le_mul_of_nonneg_left h hu.le
  have h2 := mul_le_mul_of_nonneg_left hd (show 0 ≤ (96*a)^2*8 by positivity)
  have h3 : m*(u*m) ≤ m*(147456*a^2) := by nlinarith only [h1,h2]
  exact (mul_le_mul_left hm).mp h3

theorem strong_hubbard_weight (u m w a : ℝ)
    (hu : 0 < u) (h1 : u*w ≤ 48*m)
    (h2 : u*m ≤ 147456*a^2) :
    u^2*w ≤ 7077888*a^2 := by
  nlinarith only [mul_le_mul_of_nonneg_left h1 hu.le,h2]

theorem scaled_ratio (a b eps q : ℝ)
    (ha : a ≠ 0) (he : eps ≠ 0) (h : q=a*eps^2) :
    b/(a*eps^2)=b/q := by rw [h]

theorem quadratic_doubling (x y z : ℝ) :
    ((2*x)^2+(2*y)^2+(2*z)^2+(2*x+2*y+2*z)^2)/72 =
    4*((x^2+y^2+z^2+(x+y+z)^2)/72) := by ring

theorem infrared_threshold (a c h : ℝ) (ha : a ≠ 0) (hh : h ≠ 0) :
    (a*c/(8*h))^2/(432*a^4/h^2) = (c/a)^2/27648 := by
  field_simp <;> ring

theorem homogeneous_product (s q xi : ℝ) (hs : s ≠ 0) :
    (s^5*q)*(xi/s)=s^4*(q*xi) := by field_simp <;> ring

theorem smooth_hubbard_bound (a u l s M : ℝ)
    (ha : 0 ≤ a) (hu : 0 < u)
    (hs : u*s ≤ 147456*a) (hM : M ≤ a*l^2*s/2) :
    u*M ≤ 73728*a^2*l^2 := by
  have h1 := mul_le_mul_of_nonneg_left hM hu.le
  have h2 := mul_le_mul_of_nonneg_right hs (show 0 ≤ a*l^2 by positivity)
  nlinarith only [h1,h2]

#print axioms kinetic_identity
#print axioms hubbard_moment_bound
#print axioms current_second_lower
#print axioms tail_lower
#print axioms amplitude_window
#print axioms defect_square_bound
#print axioms strong_hubbard_weight
#print axioms scaled_ratio
#print axioms quadratic_doubling
#print axioms infrared_threshold
#print axioms homogeneous_product
#print axioms smooth_hubbard_bound
end TFT.REC.ClockCausality
