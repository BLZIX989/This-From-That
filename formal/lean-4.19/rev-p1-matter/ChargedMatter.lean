import Mathlib

namespace TFT.PhaseI.ChargedMatter

section Ring
variable {R : Type*} [Ring R]
def c (a b : R) := a*b-b*a

-- Connections on commuting spin and internal factors.
theorem combined_curvature (s t a b ds dt da db : R)
    (h₁ : s*b=b*s) (h₂ : a*t=t*a) :
    ds+da-(dt+db)+c (s+a) (t+b) =
      (ds-dt+c s t)+(da-db+c a b) := by
  unfold c
  calc
    _ = (ds-dt+(s*t-t*s))+(da-db+(a*b-b*a))+
        (s*b-b*s)+(a*t-t*a) := by noncomm_ring
    _ = _ := by rw [h₁,h₂]; simp

-- Inverse transition identity gives covariance of the associated-bundle derivative.
theorem transition_derivative (u v a du phi dphi : R) (h : v*u=1) :
    du*phi+u*dphi+(u*a*v-du*v)*(u*phi)=u*(dphi+a*phi) := by
  calc
    _ = du*phi+u*dphi+u*a*(v*u)*phi-du*(v*u)*phi := by noncomm_ring
    _ = _ := by rw [h]; noncomm_ring

theorem yukawa_intertwiner (l r h dh y : R)
    (equiv : dh=l*h-h*r) :
    (-y*l)*h+y*dh+(y*h)*r=0 := by
  rw [equiv]
  noncomm_ring

theorem covariant_product (a b da db C : R) :
    (da-a*C)*b+a*(db+C*b)=da*b+a*db := by noncomm_ring

theorem curvature_force (a b x : R) :
    a*(b*x)-b*(a*x)=c a b*x := by
  unfold c
  noncomm_ring

end Ring

-- Actual differentiable flux product underlying the compact-support Ward computation.
theorem flux_derivative (f g : ℝ → ℝ) (x df dg : ℝ)
    (hf : HasDerivAt f df x) (hg : HasDerivAt g dg x) :
    HasDerivAt (fun t => f t * g t) (df*g x+f x*dg) x :=
  hf.mul hg

-- Pointwise lapse cancellation; functional bracket requires support and regularity.
theorem charged_lapse_cancel (n m p a q b : ℝ) :
    n*p*(m*a)-m*p*(n*a)+n*q*(m*b)-m*q*(n*b)=0 := by ring

theorem normal_normal_local (n m dn dm p grad z s : ℝ)
    (hz : z ≠ 0) (hs : s ≠ 0) :
    (n*p/(s*z))*(s*z*dm*grad)-(m*p/(s*z))*(s*z*dn*grad)
      = (n*dm-m*dn)*p*grad := by
  field_simp <;> ring

-- Yukawa charge arithmetic in units of 6Y (ordinary right-handed convention).
theorem sm_yukawa_weights :
    -(1 : ℤ)+3+(-2)=0 ∧ -(1 : ℤ)-3+4=0 ∧
    -(-3 : ℤ)+3+(-6)=0 ∧ -(-3 : ℤ)-3+0=0 := by decide

theorem force_exchange (f j divMatter divGauge : ℝ)
    (hm : divMatter=f*j) (hg : divGauge=-(f*j)) :
    divMatter+divGauge=0 := by rw [hm,hg]; ring

theorem charge_moment (p q a b : ℝ) :
    p*(a*(b*q))-p*(b*(a*q))=0 := by ring

#print axioms combined_curvature
#print axioms transition_derivative
#print axioms yukawa_intertwiner
#print axioms covariant_product
#print axioms curvature_force
#print axioms flux_derivative
#print axioms charged_lapse_cancel
#print axioms normal_normal_local
#print axioms sm_yukawa_weights
#print axioms force_exchange
#print axioms charge_moment
end TFT.PhaseI.ChargedMatter
