import Mathlib

namespace TFT.MID.SectorSelection

theorem trace_partition (t : ℝ) :
    t / 6 + t / 6 + 4 * t / 6 = t := by ring

theorem average_sector (t c d N : ℝ) (hd : 0 < d) (hN : 0 < N)
    (ht : N * c ≤ t) :
    N * d * (c / 6) ≤ d * t / 6 := by
  have h := mul_le_mul_of_nonneg_left ht (le_of_lt hd)
  linarith only [h]

theorem window_endpoints (c M0 M2 : ℝ) (hc : 0 < c)
    (h0 : 0 < M0) (h2 : 0 < M2) :
    (c / (4 * M0)) * M0 + M2 / (4 * M2 / c) = c / 2 := by
  field_simp [ne_of_gt hc, ne_of_gt h0, ne_of_gt h2]
  <;> ring

theorem rank_lower (N c B k S : ℝ) (h : N * c / 2 ≤ S)
    (h' : S ≤ k * B + N * c / 4) :
    N * c / 4 ≤ k * B := by linarith

theorem rank_constant (N d c a : ℝ) (ha : a ≠ 0) :
    N * d * (c / 6) / (4 * (32 * a)) = N * d * c / (768 * a) := by
  field_simp [ha]
  <;> ring
  <;> simp

theorem standard_multiplicities (x y z : ℝ)
    (h0 : x + y + z = 16) (h1 : x + 3*y + 5*z = 48)
    (h2 : x + 9*y + 25*z = 192) :
    x = 6 ∧ y = 4 ∧ z = 6 := by
  constructor
  · linarith
  constructor <;> linarith

theorem sign_multiplicities (x y : ℝ) (h0 : x+y=4)
    (h1 : 2*x+6*y=12) : x=3 ∧ y=1 := by
  constructor <;> linarith

theorem relative_floor (A E : ℝ) (h : A ≤ E) (hA : 0 < A) :
    0 < E := lt_of_lt_of_le hA h

theorem source_difference (u v chi_u chi_v : ℝ) :
    (v + chi_v) - (u + chi_u) = (v-u) + (chi_v-chi_u) := by ring

theorem longitudinal_contact (contact response : ℝ)
    (h : contact - response = 0) : contact = response := by linarith

#print axioms trace_partition
#print axioms average_sector
#print axioms window_endpoints
#print axioms rank_lower
#print axioms rank_constant
#print axioms standard_multiplicities
#print axioms sign_multiplicities
#print axioms relative_floor
#print axioms source_difference
#print axioms longitudinal_contact

end TFT.MID.SectorSelection
