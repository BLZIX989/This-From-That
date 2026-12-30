import Mathlib.Tactic
import Mathlib.LinearAlgebra.TensorProduct.Basic

/-! A first algebraic many-body foundation for BRIDGE-014.
No specific physical spin model, Hilbert completion, unbounded generator,
or spectral theorem is asserted here. -/
namespace TFT.Bridge014.ManyBody
open scoped TensorProduct
variable {R : Type*} [Field R]
variable {V W : Type*} [AddCommGroup V] [Module R V] [AddCommGroup W] [Module R W]

def physical (P : V →ₗ[R] V) : Submodule R V :=
  LinearMap.ker (P - LinearMap.id)

theorem mem_physical (P : V →ₗ[R] V) (v : V) :
    v ∈ physical P ↔ P v = v := by
  simp [physical, sub_eq_zero]

theorem disjoint_factor_commute (A : V →ₗ[R] V) (B : W →ₗ[R] W) :
    (TensorProduct.map A (LinearMap.id : W →ₗ[R] W)).comp
      (TensorProduct.map (LinearMap.id : V →ₗ[R] V) B) =
    (TensorProduct.map (LinearMap.id : V →ₗ[R] V) B).comp
      (TensorProduct.map A (LinearMap.id : W →ₗ[R] W)) := by
  rw [← TensorProduct.map_comp, ← TensorProduct.map_comp]
  simp

theorem tensor_projection (P : V →ₗ[R] V) (Q : W →ₗ[R] W)
    (hP : P.comp P = P) (hQ : Q.comp Q = Q) :
    (TensorProduct.map P Q).comp (TensorProduct.map P Q) = TensorProduct.map P Q := by
  rw [← TensorProduct.map_comp,hP,hQ]

theorem physical_invariant (P A : V →ₗ[R] V)
    (hc : P.comp A = A.comp P) (v : V) (hv : v ∈ physical P) :
    A v ∈ physical P := by
  rw [mem_physical] at hv ⊢
  have h := DFunLike.congr_fun hc v
  simpa [LinearMap.comp_apply,hv] using h

theorem projection_range_fixed (P : V →ₗ[R] V) (hp : P.comp P = P) (v : V) :
    P v ∈ physical P := by
  rw [mem_physical]
  exact DFunLike.congr_fun hp v

theorem physical_range (P : V →ₗ[R] V) (hp : P.comp P = P) :
    LinearMap.range P = physical P := by
  ext v
  constructor
  · rintro ⟨w,rfl⟩
    exact projection_range_fixed P hp w
  · intro hv
    exact ⟨v,(mem_physical P v).mp hv⟩

/-- All Gauss-like local constraints annihilate physical vectors.
They need not define tensor factors; shared supports are allowed. -/
def constrained {ι : Type*} (G : ι → V →ₗ[R] V) : Submodule R V :=
  ⨅ i, LinearMap.ker (G i)

theorem mem_constrained {ι : Type*} (G : ι → V →ₗ[R] V) (v : V) :
    v ∈ constrained G ↔ ∀ i, G i v = 0 := by
  simp [constrained]

theorem constrained_invariant {ι : Type*} (G : ι → V →ₗ[R] V)
    (A : V →ₗ[R] V) (h : ∀ i, (G i).comp A = A.comp (G i))
    (v : V) (hv : v ∈ constrained G) : A v ∈ constrained G := by
  rw [mem_constrained] at hv ⊢
  intro i
  have hi := DFunLike.congr_fun (h i) v
  simpa [LinearMap.comp_apply, hv i] using hi

#print axioms mem_physical
#print axioms disjoint_factor_commute
#print axioms tensor_projection
#print axioms physical_invariant
#print axioms projection_range_fixed
#print axioms physical_range
#print axioms mem_constrained
#print axioms constrained_invariant
end TFT.Bridge014.ManyBody
