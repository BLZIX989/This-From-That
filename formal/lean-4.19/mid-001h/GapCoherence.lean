import Mathlib

namespace TFT.MID.GapCoherence
noncomputable section

def dot4 (a b c d u v w z : ℝ) : ℝ := a*u+b*v+c*w+d*z

theorem four_square_identity (a b c d u v w z : ℝ) :
    (dot4 a b c d u v w z)^2 +
      (a*v-b*u)^2 + (a*w-c*u)^2 + (a*z-d*u)^2 +
      (b*w-c*v)^2 + (b*z-d*v)^2 + (c*z-d*w)^2 =
      (a^2+b^2+c^2+d^2)*(u^2+v^2+w^2+z^2) := by
  unfold dot4
  ring

theorem dot4_le_one (a b c d u v w z : ℝ)
    (hp : a^2+b^2+c^2+d^2=1) (hq : u^2+v^2+w^2+z^2≤1) :
    dot4 a b c d u v w z ≤ 1 := by
  have h := four_square_identity a b c d u v w z
  rw [hp, one_mul] at h
  have hs : (dot4 a b c d u v w z)^2 ≤ 1 := by
    nlinarith [sq_nonneg (a*v-b*u), sq_nonneg (a*w-c*u), sq_nonneg (a*z-d*u),
      sq_nonneg (b*w-c*v), sq_nonneg (b*z-d*v), sq_nonneg (c*z-d*w)]
  by_contra! hn
  have hpos : 0 < (dot4 a b c d u v w z-1)*(dot4 a b c d u v w z+1) :=
    mul_pos (sub_pos.mpr hn) (by linarith)
  nlinarith only [hs,hpos]

theorem weighted_bound {ι : Type*} (s : Finset ι) (w q : ι → ℝ)
    (hw : ∀ x ∈ s, 0 ≤ w x) (hq : ∀ x ∈ s, q x ≤ 1)
    (hn : ∑ x ∈ s, w x = 1) : ∑ x ∈ s, w x*q x ≤ 1 := by
  calc
    ∑ x ∈ s, w x*q x ≤ ∑ x ∈ s, w x := by
      apply Finset.sum_le_sum
      intro x hx
      simpa only [mul_one] using mul_le_mul_of_nonneg_left (hq x hx) (hw x hx)
    _ = 1 := hn

theorem trace_amplitude {ι : Type*} (s : Finset ι) (w : ι → ℝ)
    (a b c d u v y z : ι → ℝ) (t : ℝ)
    (hw : ∀ x ∈ s, 0 ≤ w x)
    (hp : ∀ x ∈ s, (a x)^2+(b x)^2+(c x)^2+(d x)^2=1)
    (hq : ∀ x ∈ s, (u x)^2+(v x)^2+(y x)^2+(z x)^2≤1)
    (hn : ∑ x ∈ s, w x = 1)
    (htrace : (∑ x ∈ s, w x*dot4 (a x) (b x) (c x) (d x) (u x) (v x) (y x) (z x))=4*t) :
    t ≤ 1/4 := by
  have hh := weighted_bound s w
    (fun x => dot4 (a x) (b x) (c x) (d x) (u x) (v x) (y x) (z x)) hw
    (fun x hx => dot4_le_one (a x) (b x) (c x) (d x) (u x) (v x) (y x) (z x) (hp x hx) (hq x hx)) hn
  rw [htrace] at hh
  linarith

theorem coordinate_floor (t mass : ℝ) (ht : 0 ≤ t) (ht' : t ≤ 1/4)
    (hm : mass=1/4-t^2) : 3/16 ≤ mass := by
  have h := mul_nonneg (sub_nonneg.mpr ht') (show 0 ≤ 1/4+t by linarith)
  nlinarith only [h,hm]

theorem aggregate_floor (w : ℝ) (h : 3/16 ≤ w) : 3/4 ≤ 4*w := by linarith

theorem exact_geometry_bound : (8:ℝ)/4+4^2/64=9/4 := by norm_num

theorem moment_coefficients (a : ℝ) :
    (9/4:ℝ)*a/2/4=9*a/32 := by ring

theorem scaled_gap_upper (gap mass moment a : ℝ)
    (hg : 0 ≤ gap) (hm : 3/16 ≤ mass)
    (h : gap*mass ≤ moment) (hu : moment ≤ 9*a/32) : gap ≤ 3*a/2 := by
  have h' : gap*(3/16) ≤ gap*mass := mul_le_mul_of_nonneg_left hm hg
  linarith only [h',h,hu]

theorem upper_tail (a tail : ℝ) (ha : 0 < a)
    (h : 3*a*tail ≤ 9*a/32) : tail ≤ 3/32 := by
  by_contra! hn
  have hp := mul_pos ha (sub_pos.mpr hn)
  nlinarith only [hp,h]

theorem bounded_window (mass low tail : ℝ)
    (hm : 3/16 ≤ mass) (ht : tail ≤ 3/32) (hs : mass=low+tail) :
    3/32 ≤ low := by linarith

theorem gap_interval (b1 b2 l1 u1 l2 u2 : ℝ)
    (h1 : l1≤b1) (h2 : b1≤u1) (h3 : l2≤b2) (h4 : b2≤u2) :
    l1-u2≤b1-b2 ∧ b1-b2≤u1-l2 := by constructor <;> linarith

theorem normalized_gap_interval (b1 b2 l u a : ℝ) (ha : 0≤a)
    (hl : l≤b1-b2) (hu : b1-b2≤u) :
    a*l≤a*(b1-b2) ∧ a*(b1-b2)≤a*u :=
  ⟨mul_le_mul_of_nonneg_left hl ha,mul_le_mul_of_nonneg_left hu ha⟩

theorem euclidean_gap (t delta E : ℝ) (ht : 0<t)
    (h : Real.exp (-t*E) ≤ Real.exp (-t*delta)) : delta≤E := by
  have h' := Real.exp_le_exp.mp h
  by_contra! hn
  have hp := mul_pos ht (sub_pos.mpr hn)
  nlinarith only [hp,h']

#print axioms four_square_identity
#print axioms dot4_le_one
#print axioms weighted_bound
#print axioms trace_amplitude
#print axioms coordinate_floor
#print axioms aggregate_floor
#print axioms exact_geometry_bound
#print axioms moment_coefficients
#print axioms scaled_gap_upper
#print axioms upper_tail
#print axioms bounded_window
#print axioms gap_interval
#print axioms normalized_gap_interval
#print axioms euclidean_gap

end
end TFT.MID.GapCoherence
