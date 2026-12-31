import Mathlib

namespace TFT.UG.Reference
/-! TFT-REV-001 first benchmark: flat mostly-plus reference symbols.
The continuum equations, gauge quotient and TT constraints are physical reference
inputs, not results derived from the microscopic Hamiltonian. -/

def lorentzDot (k a : Fin 4 → ℝ) : ℝ :=
  -(k 0*a 0)+k 1*a 1+k 2*a 2+k 3*a 3

def q (k : Fin 4 → ℝ) := lorentzDot k k

def maxwellSymbol (k a : Fin 4 → ℝ) (i : Fin 4) : ℝ :=
  q k*a i - k i*lorentzDot k a

theorem lorentzDot_scale (k a : Fin 4 → ℝ) (c : ℝ) :
    lorentzDot k (fun i => c*a i) = c*lorentzDot k a := by
  unfold lorentzDot
  ring

theorem maxwell_gauge_null (k : Fin 4 → ℝ) (ell : ℝ) :
    maxwellSymbol k (fun i => ell*k i) = 0 := by
  funext i
  unfold maxwellSymbol
  rw [lorentzDot_scale]
  unfold q
  simp
  ring

theorem maxwell_transverse (k a : Fin 4 → ℝ) (h : lorentzDot k a = 0) :
    maxwellSymbol k a = fun i => q k*a i := by
  funext i
  simp [maxwellSymbol,h]

/-- For non-null covector, the complete Maxwell kernel is pure gauge. -/
theorem maxwell_nonnull_kernel (k a : Fin 4 → ℝ) (hq : q k ≠ 0)
    (h : maxwellSymbol k a = 0) :
    ∃ ell : ℝ, a = fun i => ell*k i := by
  refine ⟨lorentzDot k a/q k,?_⟩
  funext i
  have hi := congrFun h i
  change q k*a i-k i*lorentzDot k a=0 at hi
  rw [div_mul_eq_mul_div]
  apply (eq_div_iff hq).2
  linarith [mul_comm (q k) (a i),mul_comm (k i) (lorentzDot k a)]

theorem wave_support {ι : Type*} (k : Fin 4 → ℝ) (a : ι → ℝ)
    (hn : ∃ i, a i ≠ 0) (h : ∀ i, q k * a i = 0) : q k = 0 := by
  obtain ⟨i,hi⟩ := hn
  exact (mul_eq_zero.mp (h i)).resolve_right hi

/-- A nonzero transverse Maxwell amplitude is supported on the same
characteristic polynomial as a nonzero reference scalar or TT wave amplitude. -/
theorem maxwell_physical_cone (k a : Fin 4 → ℝ) (ht : lorentzDot k a = 0)
    (hn : ∃ i, a i ≠ 0) (h : maxwellSymbol k a = 0) : q k = 0 := by
  rw [maxwell_transverse k a ht] at h
  exact wave_support k a hn (fun i => congrFun h i)

/-- Sum of four preweighted Clifford generators. The six pairwise
anticommutator relations and four squares are exactly the reference assumptions. -/
theorem clifford_square {R : Type*} [Ring R] (A B C D : R)
    (hAB : A*B+B*A=0) (hAC : A*C+C*A=0) (hAD : A*D+D*A=0)
    (hBC : B*C+C*B=0) (hBD : B*D+D*B=0) (hCD : C*D+D*C=0) :
    (A+B+C+D)*(A+B+C+D)=A*A+B*B+C*C+D*D := by
  calc
    _ = A*A+B*B+C*C+D*D+(A*B+B*A)+(A*C+C*A)+(A*D+D*A)+
        (B*C+C*B)+(B*D+D*B)+(C*D+D*C) := by noncomm_ring
    _ = _ := by simp [hAB,hAC,hAD,hBC,hBD,hCD]

theorem minkowski_principal (ω k₁ k₂ k₃ : ℝ) :
    q ![ω,k₁,k₂,k₃] = -ω^2+k₁^2+k₂^2+k₃^2 := by
  simp [q,lorentzDot]
  ring

#print axioms lorentzDot_scale
#print axioms maxwell_gauge_null
#print axioms maxwell_transverse
#print axioms maxwell_nonnull_kernel
#print axioms wave_support
#print axioms maxwell_physical_cone
#print axioms clifford_square
#print axioms minkowski_principal
end TFT.UG.Reference
