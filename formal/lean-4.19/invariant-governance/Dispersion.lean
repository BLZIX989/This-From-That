import Mathlib

namespace TFT.UG.Dispersion

/-! LSR.061–063, RTR (50)–(53): polynomial coefficient matching.
Set x=k², s=c_*² and y=s*x+a*x²+b*x³. The exact full response
needs even-frequency analyticity, reduction and pole existence separately. -/

theorem leading_coefficient (C I₀ s : ℝ) (hI : I₀ ≠ 0) :
    C-I₀*s=0 ↔ s=C/I₀ := by
  constructor
  · intro h
    apply (eq_div_iff hI).2
    linarith [mul_comm I₀ s]
  · intro h
    have h' := (eq_div_iff hI).1 h
    linarith [mul_comm I₀ s]

theorem quartic_coefficient (D I₀ I₂ J₀ s a : ℝ) (hI : I₀ ≠ 0) :
    D-I₀*a-I₂*s-J₀*s^2=0 ↔ a=(D-I₂*s-J₀*s^2)/I₀ := by
  constructor
  · intro h
    apply (eq_div_iff hI).2
    linarith [mul_comm I₀ a]
  · intro h
    have h' := (eq_div_iff hI).1 h
    linarith [mul_comm I₀ a]

theorem sextic_coefficient (F I₀ I₂ I₄ J₀ J₂ L₀ s a b : ℝ) (hI : I₀ ≠ 0) :
    F-I₀*b-I₂*a-I₄*s-2*J₀*s*a-J₂*s^2-L₀*s^3=0 ↔
    b=(F-I₂*a-I₄*s-2*J₀*s*a-J₂*s^2-L₀*s^3)/I₀ := by
  constructor
  · intro h
    apply (eq_div_iff hI).2
    linarith [mul_comm I₀ b]
  · intro h
    have h' := (eq_div_iff hI).1 h
    linarith [mul_comm I₀ b]

/-- Leading agreement does not force higher derivative agreement. -/
theorem common_leading_distinct_quartic :
    ∃ C I₀ D₁ D₂ : ℝ, 0 < C ∧ 0 < I₀ ∧
      (D₁-0*(C/I₀)-0*(C/I₀)^2)/I₀ ≠ (D₂-0*(C/I₀)-0*(C/I₀)^2)/I₀ := by
  exact ⟨1,1,1,2,by norm_num,by norm_num,by norm_num⟩

theorem polynomial_remainder (x C D F I₀ I₂ I₄ J₀ J₂ L₀ s a b : ℝ) :
    C*x+D*x^2+F*x^3-(I₀+I₂*x+I₄*x^2)*(s*x+a*x^2+b*x^3)
      -(J₀+J₂*x)*(s*x+a*x^2+b*x^3)^2-L₀*(s*x+a*x^2+b*x^3)^3 =
    x*(C-I₀*s)+x^2*(D-I₀*a-I₂*s-J₀*s^2)+
      x^3*(F-I₀*b-I₂*a-I₄*s-2*J₀*s*a-J₂*s^2-L₀*s^3)+
      x^4*(-I₂*b - I₄*a - I₄*b*x - J₀*a^2 - 2*J₀*a*b*x - J₀*b^2*x^2 - 2*J₀*b*s - J₂*a^2*x - 2*J₂*a*b*x^2 - 2*J₂*a*s - J₂*b^2*x^3 - 2*J₂*b*s*x - L₀*a^3*x^2 - 3*L₀*a^2*b*x^3 - 3*L₀*a^2*s*x - 3*L₀*a*b^2*x^4 - 6*L₀*a*b*s*x^2 - 3*L₀*a*s^2 - L₀*b^3*x^5 - 3*L₀*b^2*s*x^3 - 3*L₀*b*s^2*x) := by ring

#print axioms polynomial_remainder
#print axioms leading_coefficient
#print axioms quartic_coefficient
#print axioms sextic_coefficient
#print axioms common_leading_distinct_quartic
end TFT.UG.Dispersion
