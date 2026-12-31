import Mathlib

namespace TFT.UG.Reverse
open scoped Matrix ComplexOrder

/-! Reverse GR+SM benchmark: algebraic consequences of assumed Ward kernels,
representation content and kinetic forms. No nonlinear continuum construction,
S-matrix theorem or physical microscopic source identification is asserted. -/

theorem ward_factorization {R : Type*} [CommRing R]
    {m n k : Type*} [Fintype m] [Fintype n]
    (D : Matrix m n R) (M : Matrix m m R) (B : Matrix n k R)
    (h : D * B = 0) : (D.transpose * M * D) * B = 0 := by
  rw [Matrix.mul_assoc, h, Matrix.mul_zero]

/-- Positive scalar response cannot hide a nonzero gauge direction. -/
theorem scalar_ward_converse (d m b : ℝ) (hm : 0 < m) :
    d*m*d*b = 0 ↔ d*b = 0 := by
  constructor
  · intro h
    have hz : (d*b)*(d*b)*m = 0 := by linear_combination b*h
    rcases mul_eq_zero.mp hz with h₁ | h₂
    · exact (mul_eq_zero.mp h₁).elim id id
    · exact False.elim (hm.ne' h₂)
  · intro h
    linear_combination (d*m)*h

/-- For a prescribed two-leg momentum-exchange relation, the two couplings
must coincide when the nonzero exchanged momentum is independently known. -/
theorem soft_pair_coupling (k₁ k₂ p : ℝ) (hp : p ≠ 0)
    (h : k₁*p+k₂*(-p) = 0) : k₁ = k₂ := by
  have h' : (k₁-k₂)*p = 0 := by linarith
  exact sub_eq_zero.mp ((mul_eq_zero.mp h').resolve_right hp)

theorem universal_coupling_from_pair_tests {S : Type*} (κ : S → ℝ)
    (s₀ : S) (h : ∀ s, ∃ p : ℝ, p ≠ 0 ∧ κ s*p+κ s₀*(-p)=0) :
    ∀ s, κ s = κ s₀ := by
  intro s
  obtain ⟨p,hp,hwards⟩ := h s
  exact soft_pair_coupling (κ s) (κ s₀) p hp hwards

/-- Spin-one charge conservation does not force charges to be identical. -/
theorem distinct_charge_conservation :
    ∃ q₁ q₂ q₃ : ℝ, q₁+q₂+q₃=0 ∧ q₁ ≠ q₂ := by
  exact ⟨1,2,-3,by norm_num,by norm_num⟩

/-- Fixed SM representation multiplicities: anomaly equations imply two
algebraic branches when q is nonzero. Yukawa/label constraints are extra. -/
theorem mixed_anomaly_solution (q u d l e : ℝ)
    (h3 : 2*q+u+d=0) (h2 : 3*q+l=0)
    (hg : 6*q+3*u+3*d+2*l+e=0) :
    d = -2*q-u ∧ l = -3*q ∧ e = 6*q := by
  constructor
  · linarith
  constructor <;> linarith

theorem cubic_anomaly_branches (q u d l e : ℝ) (hq : q ≠ 0)
    (h3 : 2*q+u+d=0) (h2 : 3*q+l=0)
    (hg : 6*q+3*u+3*d+2*l+e=0)
    (hc : 6*q^3+3*u^3+3*d^3+2*l^3+e^3=0) :
    u=2*q ∨ u= -4*q := by
  obtain ⟨hd,hl,he⟩ := mixed_anomaly_solution q u d l e h3 h2 hg
  rw [hd,hl,he] at hc
  have hfactor : (-18*q)*(u-2*q)*(u+4*q)=0 := by
    linear_combination hc
  rcases mul_eq_zero.mp hfactor with h | h
  · rcases mul_eq_zero.mp h with h' | h'
    · exact False.elim ((mul_ne_zero (by norm_num : (-18:ℝ) ≠ 0) hq) h')
    · exact Or.inl (sub_eq_zero.mp h')
  · exact Or.inr (by linarith)

/-- Yukawa constraints select the usual labeling, given Higgs hypercharge h=3q. -/
theorem yukawa_hypercharge (q u d l e h : ℝ)
    (hH : h=3*q) (hu : q+h+u=0) (hd : q-h+d=0)
    (hl : 3*q+l=0) (he : l-h+e=0) :
    u= -4*q ∧ d=2*q ∧ l= -3*q ∧ e=6*q := by
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

theorem neutral_mass_determinant (g gp v : ℝ) :
    (v^2*g^2/4)*(v^2*gp^2/4)-(-v^2*g*gp/4)^2=0 := by ring

theorem neutral_mass_trace_positive (g gp v : ℝ) (hv : v ≠ 0)
    (hg : g ≠ 0) : 0 < v^2*(g^2+gp^2)/4 := by positivity

theorem neutral_massless_direction (g gp : ℝ) :
    g^2*gp-g*gp*g=0 ∧ -g*gp*gp+gp^2*g=0 := by constructor <;> ring

theorem neutral_massive_direction (g gp : ℝ) :
    g^2*g-g*gp*(-gp)=(g^2+gp^2)*g ∧
    -g*gp*g+gp^2*(-gp)=(g^2+gp^2)*(-gp) := by constructor <;> ring

theorem laplacian_hopping_shift {R : Type*} [Ring R] (D A : R) :
    (D-A)-D = -A := by abel

theorem excitation_shift {R : Type*} [Ring R] (H E z : R) :
    (H-z)-(E-z) = H-E := by abel

theorem commutator_bianchi {R : Type*} [Ring R] (a b c : R) :
    (a*(b*c-c*b)-(b*c-c*b)*a)+
    (b*(c*a-a*c)-(c*a-a*c)*b)+
    (c*(a*b-b*a)-(a*b-b*a)*c)=0 := by noncomm_ring

theorem graded_square_offdiagonal {m n : Type*} [Fintype m] [Fintype n]
    (D : Matrix m n ℂ) :
    Matrix.fromBlocks (0 : Matrix n n ℂ) Dᴴ D (0 : Matrix m m ℂ) *
      Matrix.fromBlocks (0 : Matrix n n ℂ) Dᴴ D (0 : Matrix m m ℂ) =
      Matrix.fromBlocks (Dᴴ * D) 0 0 (D * Dᴴ) := by
  rw [Matrix.fromBlocks_multiply]
  simp

theorem covariant_laplacian_positive {m n : Type*} [Fintype m] [Fintype n]
    [DecidableEq n] (D : Matrix m n ℂ) : (Dᴴ * D).PosSemidef :=
  Matrix.posSemidef_conjTranspose_mul_self D

#print axioms ward_factorization
#print axioms scalar_ward_converse
#print axioms soft_pair_coupling
#print axioms universal_coupling_from_pair_tests
#print axioms distinct_charge_conservation
#print axioms mixed_anomaly_solution
#print axioms cubic_anomaly_branches
#print axioms yukawa_hypercharge
#print axioms neutral_mass_determinant
#print axioms neutral_mass_trace_positive
#print axioms neutral_massless_direction
#print axioms neutral_massive_direction
#print axioms laplacian_hopping_shift
#print axioms excitation_shift
#print axioms commutator_bianchi
#print axioms graded_square_offdiagonal
#print axioms covariant_laplacian_positive
end TFT.UG.Reverse
