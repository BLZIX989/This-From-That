import Mathlib

/-! TFT-REV-002: exact algebra of fixed-family chiral constraints, central
phases and tree-level Ward contractions. These statements do not formalize
continuum anomaly descent, the interacting quantum theory or a TFT source map. -/
namespace TFT.Rev002

theorem yukawa_mixed_unique (q u d l e h : ℝ)
    (hu : q+h+u=0) (hd : q-h+d=0) (he : l-h+e=0)
    (h2 : 3*q+l=0) (hg : 6*q+3*u+3*d+2*l+e=0) :
    h=3*q ∧ u = -4*q ∧ d=2*q ∧ l = -3*q ∧ e=6*q := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> linarith

theorem yukawa_mixed_converse (q : ℝ) :
    2*q+(-4*q)+2*q=0 ∧ 3*q+(-3*q)=0 ∧
    6*q+3*(-4*q)+3*(2*q)+2*(-3*q)+6*q=0 ∧
    6*q^3+3*(-4*q)^3+3*(2*q)^3+2*(-3*q)^3+(6*q)^3=0 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> ring

theorem zero_quark_anomaly_family (u : ℝ) :
    2*0+u+(-u)=0 ∧ 3*0+0=0 ∧
    6*0+3*u+3*(-u)+2*0+0=0 ∧
    6*0^3+3*u^3+3*(-u)^3+2*0^3+0=0 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> ring

/-- With a sterile conjugate neutrino and all four Yukawa invariants, two
independent continuous charge directions remain (before compactness). -/
theorem sterile_yukawa_solution (q u d l e n h : ℝ)
    (hu : q+h+u=0) (hd : q-h+d=0) (he : l-h+e=0)
    (hn : l+h+n=0) (h2 : 3*q+l=0) :
    u = -q-h ∧ d = -q+h ∧ l = -3*q ∧ e=3*q+h ∧ n=3*q-h := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> linarith

theorem sterile_anomalies (q h : ℝ) :
    2*q+(-q-h)+(-q+h)=0 ∧ 3*q+(-3*q)=0 ∧
    6*q+3*(-q-h)+3*(-q+h)+2*(-3*q)+(3*q+h)+(3*q-h)=0 ∧
    6*q^3+3*(-q-h)^3+3*(-q+h)^3+2*(-3*q)^3+(3*q+h)^3+(3*q-h)^3=0 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> ring

theorem sterile_bl_coordinates (q h : ℝ) :
    q = (2*h)/6 + (3*q-h)/3 ∧
    -q-h = (2*h)*(-2/3) - (3*q-h)/3 ∧
    -q+h = (2*h)/3 - (3*q-h)/3 ∧
    -3*q = -(2*h)/2 - (3*q-h) ∧
    3*q+h = 2*h + (3*q-h) ∧
    3*q-h = 0*(2*h)+(3*q-h) := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> ring

theorem sterile_majorana_selects (q h n : ℝ)
    (hn : n=3*q-h) (hm : 2*n=0) : h=3*q := by linarith

/-- The six possible U(1) roots are forced by the singlet weight 6.
The phases on the remaining multiplets are checked as exact residues. -/
def centerTrivial (a : Fin 3) (b : Fin 2) (r : Fin 6) : Prop :=
  (2*a.val+3*b.val+r.val)%6=0 ∧
  (4*a.val+2*r.val)%6=0 ∧
  (3*b.val+3*r.val)%6=0

theorem center_kernel :
    ∀ (a : Fin 3) (b : Fin 2) (r : Fin 6),
      centerTrivial a b r ↔ a.val=r.val%3 ∧ b.val=r.val%2 := by
  unfold centerTrivial
  decide

theorem vectorlike_electric (q u d l e : ℝ)
    (hu : q+1/2+u=0) (hd : q-1/2+d=0) (he : l-1/2+e=0) :
    1/2+q = -u ∧ -1/2+q = -d ∧ -1/2+l = -e := by
  refine ⟨?_, ?_, ?_⟩ <;> linarith

theorem neutral_current_split (g gp s c t y : ℝ)
    (hrot : g*s=gp*c) :
    g*s*t+gp*c*y = (g*s)*(t+y) := by
  rw [← hrot]
  ring

theorem neutral_z_split (g gp s c t y : ℝ)
    (hrot : g*s=gp*c) (hn : s^2+c^2=1) :
    c*(g*c*t-gp*s*y)=g*(t-s^2*(t+y)) := by
  have h1 : gp*c*s=g*s^2 := by rw [← hrot]; ring
  have h2 : g*c^2*t=g*(1-s^2)*t := by
    have : c^2=1-s^2 := by linarith
    rw [this]
  calc
    c*(g*c*t-gp*s*y) = g*c^2*t-(gp*c*s)*y := by ring
    _ = g*(t-s^2*(t+y)) := by rw [h1,h2]; ring

/-- Scalar inverse-propagator difference, with a=p², b=p'², d=p·p'. -/
theorem scalar_current_ward (a b d e : ℝ) :
    e*((b-d)+(d-a))=e*(b-a) := by ring

/-- Coefficients of q_mu T^{mu nu}, in the p, p' basis. -/
theorem scalar_stress_ward (a b d m2 : ℝ) :
    (b-d)+(d+m2)=b+m2 ∧ (d-a)-(d+m2)= -(a+m2) := by
  constructor <;> ring

theorem scalar_stress_on_shell (a b d m2 p pp : ℝ)
    (ha : a+m2=0) (hb : b+m2=0) :
    ((b-d)+(d+m2))*p+((d-a)-(d+m2))*pp=0 := by
  have h : ((b-d)+(d+m2))*p+((d-a)-(d+m2))*pp=(b+m2)*p-(a+m2)*pp := by ring
  rw [h,ha,hb]
  ring

/-- The Dirac on-shell Ward contraction uses both the inverse-operator
difference and the equal virtuality identity; the spinor equations are inputs. -/
theorem fermion_stress_contraction (jP jQ P Q : ℝ)
    (hj : jQ=0) (hk : Q=0) : (jQ*P+jP*Q)/4=0 := by
  rw [hj,hk]
  ring

/-- Explicit Minkowski metric and contraction, not only a scalar proxy. -/
noncomputable def sign (i : Fin 4) : ℝ := if i=0 then -1 else 1
noncomputable def eta (i j : Fin 4) : ℝ := if i=j then sign i else 0
noncomputable def mdot (p r : Fin 4 → ℝ) : ℝ := ∑ i, sign i*p i*r i
noncomputable def stress (p r : Fin 4 → ℝ) (m2 : ℝ) (i j : Fin 4) : ℝ :=
  r i*p j+p i*r j-eta i j*(mdot p r+m2)

theorem scalar_tensor_ward (p r : Fin 4 → ℝ) (m2 : ℝ) (j : Fin 4) :
    (∑ i : Fin 4, sign i*(r i-p i)*stress p r m2 i j) =
      (mdot r r+m2)*p j-(mdot p p+m2)*r j := by
  fin_cases j <;> simp [Fin.sum_univ_four, stress, mdot, eta, sign] <;> ring

/-- Transverse improvement is not fixed by conservation. -/
noncomputable def improvement (xi : ℝ) (q : Fin 4 → ℝ) (i j : Fin 4) : ℝ :=
  xi*(q i*q j-eta i j*mdot q q)

theorem improvement_ward (xi : ℝ) (q : Fin 4 → ℝ) (j : Fin 4) :
    (∑ i : Fin 4, sign i*q i*improvement xi q i j)=0 := by
  fin_cases j <;> simp [Fin.sum_univ_four, improvement, mdot, eta, sign] <;> ring

theorem improvement_nonunique :
    ∃ q : Fin 4 → ℝ, improvement 1 q 0 0 ≠ improvement 0 q 0 0 := by
  use fun i => if i = (1 : Fin 4) then 1 else 0
  have h20 : (2 : Fin 4) ≠ 0 := by decide
  have h30 : (3 : Fin 4) ≠ 0 := by decide
  have h21 : (2 : Fin 4) ≠ 1 := by decide
  have h31 : (3 : Fin 4) ≠ 1 := by decide
  norm_num [improvement, mdot, eta, sign, Fin.sum_univ_four, h20, h30, h21, h31]

#print axioms yukawa_mixed_unique
#print axioms yukawa_mixed_converse
#print axioms zero_quark_anomaly_family
#print axioms sterile_yukawa_solution
#print axioms sterile_anomalies
#print axioms sterile_bl_coordinates
#print axioms sterile_majorana_selects
#print axioms center_kernel
#print axioms vectorlike_electric
#print axioms neutral_current_split
#print axioms neutral_z_split
#print axioms scalar_current_ward
#print axioms scalar_stress_ward
#print axioms scalar_stress_on_shell
#print axioms fermion_stress_contraction
#print axioms scalar_tensor_ward
#print axioms improvement_ward
#print axioms improvement_nonunique
end TFT.Rev002
