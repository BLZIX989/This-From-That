import Mathlib

namespace TFT.RTR.EW
-- Algebraic kernels of the analytical proof: no assumptions about a TFT source map.
theorem local_curvature_positive (d g : ℝ) (hd : 0 < d) (hg : 0 < g) :
    0 < d / (2*g^2) := by positivity

theorem inverse_response (d g s : ℝ) (hd : d ≠ 0) (hg : g ≠ 0) (hs : s ≠ 0) :
    (d / (2*g^2*s^3)) * (2*g^2*s^3/d) = 1 := by
  field_simp <;> ring

theorem catalan_low_order (a b : ℝ) :
    a*(2*b^2) = 2*a*b^2 := by ring

-- Dimensionless stationarity: s = sqrt(1-x^2), r = K/k0.
theorem stationary_radius (r s x : ℝ) (hr : r ≠ 0)
    (hs : r*s = 1) (hx : x^2+s^2=1) :
    x^2 = 1 - 1/r^2 := by
  have h : s = 1/r := by
    apply (eq_div_iff hr).2
    simpa [mul_comm] using hs
  rw [h] at hx
  have hs2 : (1 / r)^2 = 1 / r^2 := by simp [div_pow]
  rw [hs2] at hx
  linarith

theorem collective_direction (k r z : ℝ) (hk : 0 < k) (hr : 1 < r) (hz : z ≠ 0) :
    k*(1-r)*z^2 < 0 := by
  have h : 0 < z^2 := sq_pos_of_ne_zero hz
  exact mul_neg_of_neg_of_pos (mul_neg_of_pos_of_neg hk (sub_neg.mpr hr)) h

theorem radial_mass_positive (k r v b : ℝ) (hk : 0 < k) (hr : 0 < r)
    (hv : 0 < v) (hb : 0 < b) :
    0 < k*r^3*v^2/b^2 := by positivity

theorem radial_cubic_cleared (k r v b : ℝ) :
    v*(3*k*v*r^5) = 3*r^2*(k*r^3*v^2) := by ring

theorem radial_quartic_cleared (k r v : ℝ) :
    v^2*(3*k*r^5*(5*r^2-4)) =
      3*r^2*(5*r^2-4)*(k*r^3*v^2) := by ring

theorem cubic_obstruction (r : ℝ) (hr : 1 < r) : 1 < r^2 := by
  nlinarith [sq_nonneg (r-1)]

theorem quartic_obstruction (r : ℝ) (hr : 1 < r) :
    1 < r^2*(5*r^2-4) := by
  have h := cubic_obstruction r hr
  have h' : 0 < (r^2-1)*(5*r^2+1) := mul_pos (sub_pos.mpr h) (by positivity)
  nlinarith

-- Exact inverse linear dynamical susceptibility after clearing its numerator.
theorem dynamical_inverse (d g w : ℝ) (hd : d ≠ 0) (hg : g ≠ 0) :
    (d^2-w^2)/(2*g^2*d) = d/(2*g^2)-w^2/(2*g^2*d) := by
  field_simp <;> ring

-- Normal Legendre transform of a scalar mode in a fixed lapse and shift.
theorem normal_legendre (p n s z u grad pot : ℝ) (hs : s ≠ 0) (hz : z ≠ 0) :
    p*(n*p/(s*z)+u) -
      (s*z/2*n*(p/(s*z))^2 - n*s*(grad+pot)) =
    n*(p^2/(2*s*z)+s*(grad+pot))+p*u := by
  field_simp <;> ring

#print axioms local_curvature_positive
#print axioms inverse_response
#print axioms catalan_low_order
#print axioms stationary_radius
#print axioms collective_direction
#print axioms radial_mass_positive
#print axioms radial_cubic_cleared
#print axioms radial_quartic_cleared
#print axioms cubic_obstruction
#print axioms quartic_obstruction
#print axioms dynamical_inverse
#print axioms normal_legendre
end TFT.RTR.EW
