import Mathlib

open scoped Matrix
namespace TFT.UG.MatrixMatching

variable {n : Type*} [Fintype n] [DecidableEq n]

/-- The identity uses an actual square matrix normalizer N with N I N = 1.
The positive square-root construction supplying N is an independent hypothesis. -/
theorem normalized_defect (N I C : Matrix n n ℝ) (v : ℝ)
    (hN : N * I * N = 1) :
    N * C * N - v • (1 : Matrix n n ℝ) = N * (C-v • I) * N := by
  rw [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_smul, Matrix.smul_mul, hN]

theorem normalizer_injective (N P A B : Matrix n n ℝ)
    (hPN : P*N=1) (hNP : N*P=1)
    (h : N*A*N=N*B*N) : A=B := by
  have he := congrArg (fun K : Matrix n n ℝ => P*K*P) h
  simpa only [← Matrix.mul_assoc, Matrix.mul_assoc P N A, hPN, Matrix.one_mul,
    Matrix.mul_assoc A N P, hNP, Matrix.mul_one,
    Matrix.mul_assoc P N B, Matrix.mul_assoc B N P] using he

theorem exact_matching_iff (N P I C : Matrix n n ℝ) (v : ℝ)
    (hPN : P*N=1) (hNP : N*P=1) (hN : N*I*N=1) :
    N*C*N = v • (1 : Matrix n n ℝ) ↔ C = v • I := by
  constructor
  · intro h
    apply normalizer_injective N P C (v • I) hPN hNP
    rw [Matrix.mul_smul, Matrix.smul_mul, hN, h]
  · intro h
    rw [h, Matrix.mul_smul, Matrix.smul_mul, hN]

/-- Under any congruence, a proportional pair remains proportional. -/
theorem congruence_preserves_matching {m : Type*} [Fintype m]
    (S : Matrix n m ℝ) (I C : Matrix n n ℝ) (v : ℝ) (h : C = v • I) :
    S.transpose*C*S = v • (S.transpose*I*S) := by
  rw [h,Matrix.mul_smul,Matrix.smul_mul]

/-- Exact conditional finite-grid relative bound, allowing regulator-dependent inertia. -/
theorem relative_quadratic_bound (I C v m δ : ℝ) (hm : 0 < m) (hi : m ≤ I)
    (hδ : 0 ≤ δ) (h : |C-v*I| ≤ m*δ) :
    |C/I-v| ≤ δ := by
  have hI : 0 < I := lt_of_lt_of_le hm hi
  rw [show C/I-v=(C-v*I)/I by field_simp [hI.ne'] <;> ring,
    abs_div, abs_of_pos hI]
  exact (div_le_iff₀ hI).2 (le_trans h (by simpa [mul_comm] using mul_le_mul_of_nonneg_right hi hδ))

#print axioms normalized_defect
#print axioms normalizer_injective
#print axioms exact_matching_iff
#print axioms congruence_preserves_matching
#print axioms relative_quadratic_bound
end TFT.UG.MatrixMatching
