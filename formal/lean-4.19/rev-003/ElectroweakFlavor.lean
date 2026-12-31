import Mathlib

/-! TFT-REV-003. Finite algebraic consequences of the specified tree-level
Higgs and Yukawa actions. The SVD existence theorem, continuum variational
calculus, field quantization and physical input values are not established here. -/
namespace TFT.Rev003

def potential (m l x : ℝ) := -m*x+l*x^2

theorem potential_square (l r x : ℝ) :
    potential (2*l*r) l x - potential (2*l*r) l r = l*(x-r)^2 := by
  unfold potential
  ring

theorem unique_radial_minimum (l r x : ℝ) (hl : 0 < l) :
    potential (2*l*r) l r ≤ potential (2*l*r) l x ∧
    (potential (2*l*r) l x = potential (2*l*r) l r ↔ x = r) := by
  have hs := potential_square l r x
  constructor
  · have hp := mul_nonneg hl.le (sq_nonneg (x-r))
    linarith
  · constructor
    · intro h
      rw [h, sub_self] at hs
      have hz : (x-r)^2 = 0 := (mul_eq_zero.mp hs.symm).resolve_left hl.ne'
      have hm : (x-r)*(x-r) = 0 := by simpa [pow_two] using hz
      rcases mul_eq_zero.mp hm with h | h <;> linarith
    · intro h
      rw [h]

theorem symmetric_minimum (m l x : ℝ) (hm : m ≤ 0) (hl : 0 < l)
    (hx : 0 ≤ x) : 0 ≤ potential m l x := by
  unfold potential
  have h1 : 0 ≤ -m*x := mul_nonneg (by linarith) hx
  have h2 : 0 ≤ l*x^2 := mul_nonneg hl.le (sq_nonneg x)
  linarith

theorem radial_expansion (l v h : ℝ) :
    potential (l*v^2) l ((v+h)^2/2) =
    -l*v^4/4 + l*v^2*h^2 + l*v*h^3 + l*h^4/4 := by
  unfold potential
  ring

theorem neutral_determinant (g gp v : ℝ) :
    (v^2*g^2/4)*(v^2*gp^2/4) - (-v^2*g*gp/4)^2=0 := by ring

theorem photon_kernel_unique (g gp x y : ℝ) (hg : g ≠ 0)
    (h : g^2*x-g*gp*y=0) : ∃ a : ℝ, x=a*gp ∧ y=a*g := by
  refine ⟨y/g, ?_, ?_⟩
  · have hh : g*(g*x-gp*y)=0 := by linear_combination h
    have hxy := (mul_eq_zero.mp hh).resolve_left hg
    field_simp [hg]
    linarith [mul_comm g x, mul_comm gp y]
  · field_simp [hg]

theorem neutral_massive_vector (g gp : ℝ) :
    g^2*g + (-g*gp)*(-gp) = (g^2+gp^2)*g ∧
    (-g*gp)*g + gp^2*(-gp) = (g^2+gp^2)*(-gp) := by
  constructor <;> ring

theorem neutral_basis_norm (g gp : ℝ) :
    g*gp+(-gp)*g=0 ∧ g^2+(-gp)^2=gp^2+g^2 := by
  constructor <;> ring

theorem photon_vectorlike (g gp T Y : ℝ) :
    g*T*gp+gp*Y*g=g*gp*(T+Y) := by ring

theorem z_current_numerator (g gp T Q : ℝ) :
    g^2*T-gp^2*(Q-T)=(g^2+gp^2)*T-gp^2*Q := by ring

theorem rho_identity (g gp v : ℝ) (hg : g ≠ 0) (hv : v ≠ 0) :
    (g^2*v^2/4) ≠ 0 ∧
      ((g^2+gp^2)*v^2/4)*g^2=(g^2*v^2/4)*(g^2+gp^2) := by
  constructor
  · exact div_ne_zero (mul_ne_zero (pow_ne_zero 2 hg) (pow_ne_zero 2 hv)) (by norm_num)
  · ring

theorem vector_higgs_expansion (g v h : ℝ) :
    g^2*(v+h)^2/4=g^2*v^2/4+g^2*v*h/2+g^2*h^2/4 := by ring

/-- Abstract multiplication proof of biunitary diagonalization, conditional on
the existence of the factorization and inverse identities. -/
theorem biunitary_diagonal {R : Type*} [Monoid R]
    (U Ui V Vi D Y : R) (hu : Ui*U=1) (hv : Vi*V=1)
    (hY : Y=U*D*Vi) : Ui*Y*V=D := by
  rw [hY]
  calc
    Ui*(U*D*Vi)*V = (Ui*U)*D*(Vi*V) := by simp only [mul_assoc]
    _ = D := by rw [hu,hv,one_mul,mul_one]

theorem flavor_unitarity {R : Type*} [Monoid R]
    (U Ui D Di : R) (hU : U*Ui=1) (hD : Di*D=1) :
    (Di*U)*(Ui*D)=1 := by
  calc
    (Di*U)*(Ui*D)=Di*(U*Ui)*D := by simp only [mul_assoc]
    _=1 := by rw [hU,mul_one,hD]

theorem inverse_flavor_unitarity {R : Type*} [Monoid R]
    (U Ui D Di : R) (hU : Ui*U=1) (hD : D*Di=1) :
    (Ui*D)*(Di*U)=1 := by
  calc
    (Ui*D)*(Di*U)=Ui*(D*Di)*U := by simp only [mul_assoc]
    _=1 := by rw [hD,mul_one,hU]

theorem rephasing_quartet {R : Type*} [CommRing R]
    (a ai b bi c ci d di w x y z : R)
    (ha : a*ai=1) (hb : b*bi=1) (hc : c*ci=1) (hd : d*di=1) :
    (a*w*c)*(b*x*d)*(ai*y*di)*(bi*z*ci)=w*x*y*z := by
  calc
    _ = (a*ai)*(b*bi)*(c*ci)*(d*di)*(w*x*y*z) := by ring
    _ = w*x*y*z := by simp [ha,hb,hc,hd]

theorem yukawa_nonselection (a b : ℝ) (ha : 0 < a) (hb : 0 < b) (hne : a ≠ b) :
    a^2 ≠ b^2 := by
  intro h
  have hc : (a-b)*(a+b)=0 := by linear_combination h
  rcases mul_eq_zero.mp hc with hd | hs
  · exact hne (by linarith)
  · linarith

theorem fermi_relation (g v : ℝ) (hg : g ≠ 0) (hv : v ≠ 0) :
    g^2/(8*(g^2*v^2/4))=1/(2*v^2) := by
  field_simp [hg,hv] <;> ring

#print axioms potential_square
#print axioms unique_radial_minimum
#print axioms symmetric_minimum
#print axioms radial_expansion
#print axioms neutral_determinant
#print axioms photon_kernel_unique
#print axioms neutral_massive_vector
#print axioms neutral_basis_norm
#print axioms photon_vectorlike
#print axioms z_current_numerator
#print axioms rho_identity
#print axioms vector_higgs_expansion
#print axioms biunitary_diagonal
#print axioms flavor_unitarity
#print axioms inverse_flavor_unitarity
#print axioms rephasing_quartet
#print axioms yukawa_nonselection
#print axioms fermi_relation

end TFT.Rev003
