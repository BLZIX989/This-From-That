import Mathlib
namespace TFT.REC.Normalization

theorem current_window (d w W h : ℝ) (hh : 0 < h)
    (hw : d^2*w ≤ h^2*W) : d^2*w/h^2 ≤ W := by
  apply (div_le_iff₀ (sq_pos_of_pos hh)).2
  nlinarith only [hw]

theorem positive_fraction (d w M p : ℝ) (hM : 0 < M)
    (hp : d^2*w ≤ p*M+d^2*w/2) : d^2*w/(2*M) ≤ p := by
  apply (div_le_iff₀ (show 0 < 2*M by positivity)).2
  nlinarith only [hp]

theorem graph_ball_budget : (2*3^4-1 : ℕ)=161 ∧ (2*3^8-1 : ℕ)=13121 := by norm_num

theorem first_moment_budget (N B J c l h hb : ℝ) (hn : N ≠ 0) :
    (80*N)*(16*B*hb*J)*(4*c*l*h)^2/N = 20480*B*hb*J*c^2*l^2*h^2 := by
  field_simp
  <;> ring

theorem derivative_budget (N b4 b8 B J c l h : ℝ) (hn : N ≠ 0) :
    (8*N*16*b8)*(4*b4*B*J^2)*(2*c*l*h)^2/(2*N) =
    1024*b4*b8*B*J^2*c^2*l^2*h^2 := by
  field_simp
  <;> ring

theorem total_current_from_moments (X M N C D h hb : ℝ)
    (hX : 0 ≤ X) (hM : 0 ≤ M) (hN : 0 ≤ N)
    (hC : 0 ≤ C) (hD : 0 ≤ D) (hh : 0 ≤ h) (hhb : 0 < hb)
    (hm : M ≤ C*h^2) (hn : N ≤ D*h^2)
    (hx : (hb*X)^2 ≤ M*N) :
    X ≤ Real.sqrt (C*D)*h^2/hb := by
  have hp : M*N ≤ (C*h^2)*(D*h^2) :=
    mul_le_mul hm hn hN (mul_nonneg hC (sq_nonneg h))
  have hq : (hb*X)^2 ≤ (Real.sqrt (C*D)*h^2)^2 := by
    calc
      (hb*X)^2 ≤ M*N := hx
      _ ≤ (C*h^2)*(D*h^2) := hp
      _ = (Real.sqrt (C*D)*h^2)^2 := by
        rw [mul_pow (Real.sqrt (C*D)) (h^2), Real.sq_sqrt (mul_nonneg hC hD)]
        ring
  have hright : 0 ≤ Real.sqrt (C*D)*h^2 := by positivity
  have hleft : 0 ≤ hb*X := mul_nonneg hhb.le hX
  have hle := Real.sqrt_le_sqrt hq
  rw [Real.sqrt_sq hleft, Real.sqrt_sq hright] at hle
  apply (le_div_iff₀ hhb).2
  nlinarith only [hle]

theorem necessary_variance (C h eta p v : ℝ)
    (heta : 0 < eta) (hp : 0 < p)
    (hbound : eta*p*v ≤ C*h^2) :
    v ≤ C*h^2/(eta*p) := by
  apply (le_div_iff₀ (mul_pos heta hp)).2
  nlinarith only [hbound]

#print axioms current_window
#print axioms positive_fraction
#print axioms graph_ball_budget
#print axioms first_moment_budget
#print axioms derivative_budget
#print axioms total_current_from_moments
#print axioms necessary_variance
end TFT.REC.Normalization
