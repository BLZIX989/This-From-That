import Mathlib

namespace TFT.PhaseI.SpinReduction
section Ring
variable {R : Type*} [Ring R]
def comm (x y : R) := x*y-y*x

-- Maurer-Cartan decomposition: the skew part of [A+S,B+T]
-- is [A,B]+[S,T], once the mixed part is removed by transpose.
theorem curvature_decomposition (a b s t : R) :
    comm (a+s) (b+t) - comm a t - comm s b = comm a b + comm s t := by
  unfold comm
  noncomm_ring

theorem connection_curvature (a b s t dA : R)
    (h : dA=comm a b+comm s t) :
    -dA+comm (-a) (-b) = -comm s t := by
  rw [h]
  unfold comm
  noncomm_ring

theorem comm_representation (a b c : R) :
    comm a (comm b c)-comm b (comm a c)=comm (comm a b) c := by
  unfold comm
  noncomm_ring

-- Under local frame change in right Maurer-Cartan convention.
theorem velocity_frame_change (r ri m dr mnew : R)
    (h : mnew=dr*ri+r*m*ri) :
    mnew*r = dr*(ri*r)+r*m*(ri*r) := by
  rw [h]
  noncomm_ring

end Ring

-- Actual derivative of the half-density cancellation on a positive density path
-- is represented here by its product rule, not a global spin bundle.
theorem half_density_product (f g : ℝ → ℝ) (x df dg : ℝ)
    (hf : HasDerivAt f df x) (hg : HasDerivAt g dg x) :
    HasDerivAt (fun y => f y*g y) (df*g x+f x*dg) x := hf.mul hg

theorem frame_moment_cancel (j ferm : ℝ) (h : ferm = -j) :
    j+ferm=0 := by linarith

theorem sylvester_entry (ei ej j : ℝ) (hi : 0 < ei) (hj : 0 < ej) :
    (ei+ej)*(j*(ej⁻¹-ei⁻¹)/(2*(ei+ej)))=j*(ej⁻¹-ei⁻¹)/2 := by
  have h : ei+ej ≠ 0 := by positivity
  field_simp <;> ring

theorem sylvester_unique (ei ej p q : ℝ) (hi : 0 < ei) (hj : 0 < ej)
    (h : (ei+ej)*p=(ei+ej)*q) : p=q := by
  have hn : ei+ej ≠ 0 := by positivity
  exact mul_left_cancel₀ hn h

theorem diagonal_shift_symmetry (ei ej j : ℝ) :
    (-j)*(ei⁻¹-ej⁻¹)/(2*(ej+ei))=j*(ej⁻¹-ei⁻¹)/(2*(ei+ej)) := by
  rw [add_comm ej ei]
  congr 1
  ring

theorem nonzero_anisotropic_shift :
    ((1 : ℚ)*(1/3-1/2)/(2*(2+3))) = -1/60 := by norm_num

theorem canonical_oneform_shift (p shift dq ferm : ℝ) :
    p*dq+shift*dq+ferm=(p+shift)*dq+ferm := by ring

theorem momentum_bracket_expansion (pp dpi dpj spin : ℝ) (h : pp=0) :
    pp+dpi-dpj+spin=dpi-dpj+spin := by rw [h]; ring

-- Actual finite matrix transpose kernel on the rotation connection.
theorem skew_comm_symm {n : Type*} [Fintype n] [DecidableEq n]
    (S T : Matrix n n ℝ) (hs : S.transpose = S) (ht : T.transpose = T) :
    (S*T-T*S).transpose = -(S*T-T*S) := by
  rw [Matrix.transpose_sub, Matrix.transpose_mul, Matrix.transpose_mul, hs, ht]
  abel

theorem nonflat_matrix_witness :
    let S : Matrix (Fin 2) (Fin 2) ℚ := !![1, 0; 0, 0]
    let T : Matrix (Fin 2) (Fin 2) ℚ := !![0, 1; 1, 0]
    (S*T-T*S) 0 1 = 1 := by
  norm_num [Matrix.mul_apply, Fin.sum_univ_two]

#print axioms skew_comm_symm
#print axioms nonflat_matrix_witness
#print axioms curvature_decomposition
#print axioms connection_curvature
#print axioms comm_representation
#print axioms velocity_frame_change
#print axioms half_density_product
#print axioms frame_moment_cancel
#print axioms sylvester_entry
#print axioms sylvester_unique
#print axioms diagonal_shift_symmetry
#print axioms nonzero_anisotropic_shift
#print axioms canonical_oneform_shift
#print axioms momentum_bracket_expansion
end TFT.PhaseI.SpinReduction
