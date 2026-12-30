import Mathlib.Analysis.SpecialFunctions.Gaussian.FourierTransform
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Data.Matrix.Kronecker
import Mathlib.Analysis.SpecialFunctions.Log.NegMulLog
import Mathlib.Analysis.Convex.Jensen
import Mathlib.Tactic

noncomputable section
open scoped BigOperators ComplexOrder Matrix
open Finset

namespace TFT.Bridge001

def damp (s w : ℝ) : ℝ := Real.exp (-(s * w^2) / 2)

theorem damp_pos (s w : ℝ) : 0 < damp s w := Real.exp_pos _

theorem damp_zero (w : ℝ) : damp 0 w = 1 := by simp [damp]

theorem damp_diag (s : ℝ) : damp s 0 = 1 := by simp [damp]

theorem damp_add (s t w : ℝ) :
    damp (s+t) w = damp s w * damp t w := by
  unfold damp
  rw [← Real.exp_add]
  congr 1
  ring

theorem damp_le (s w d : ℝ) (hs : 0 ≤ s) (hd : d^2 ≤ w^2) :
    damp s w ≤ damp s d := by
  apply Real.exp_le_exp.mpr
  nlinarith [mul_nonneg hs (sub_nonneg.mpr hd)]

theorem damp_le_one (s w : ℝ) (hs : 0 ≤ s) : damp s w ≤ 1 := by
  rw [← damp_diag s]
  exact damp_le s w 0 hs (by simpa using sq_nonneg w)

theorem damp_strict (s w : ℝ) (hs : 0 < s) (hw : w ≠ 0) :
    damp s w < 1 := by
  unfold damp
  rw [← Real.exp_zero]
  exact Real.exp_lt_exp.mpr (by have hh := mul_pos hs (sq_pos_of_ne_zero hw); linarith)

-- B.24: phase factors need only have norm at most one.
theorem suppression {ι : Type*} (F : Finset ι) (s d : ℝ)
    (w : ι → ℝ) (c z : ι → ℂ) (hs : 0 ≤ s)
    (hw : ∀ i ∈ F, d^2 ≤ (w i)^2) (hz : ∀ i ∈ F, ‖z i‖ ≤ 1) :
    ‖∑ i ∈ F, (damp s (w i) : ℂ) * c i * z i‖ ≤
      damp s d * ∑ i ∈ F, ‖c i‖ := by
  calc
    _ ≤ ∑ i ∈ F, ‖(damp s (w i) : ℂ) * c i * z i‖ := norm_sum_le _ _
    _ ≤ ∑ i ∈ F, damp s d * ‖c i‖ := by
      apply Finset.sum_le_sum
      intro i hi
      rw [norm_mul, norm_mul, Complex.norm_real, Real.norm_eq_abs,
        abs_of_pos (damp_pos _ _)]
      calc
        _ ≤ damp s (w i) * ‖c i‖ * 1 :=
          mul_le_mul_of_nonneg_left (hz i hi) (mul_nonneg (damp_pos _ _).le (norm_nonneg _))
        _ ≤ damp s d * ‖c i‖ := by
          rw [mul_one]
          exact mul_le_mul_of_nonneg_right (damp_le s (w i) d hs (hw i hi)) (norm_nonneg _)
    _ = _ := by rw [Finset.mul_sum]

theorem phase_norm (w t : ℝ) :
    ‖Complex.exp (-(w : ℂ) * (t : ℂ) * Complex.I)‖ = 1 := by
  rw [Complex.norm_exp]
  simp [Complex.mul_re, Complex.mul_im]

-- B.25, equivalent log-tolerance condition.
theorem tolerance (A eps s d : ℝ) (hA : 0 < A) (he : 0 < eps)
    (h : Real.log (A/eps) ≤ s*d^2/2) :
    damp s d * A ≤ eps := by
  have hpos : 0 < A/eps := div_pos hA he
  have h2 : Real.log (eps/A) = -Real.log (A/eps) := by
    rw [Real.log_div he.ne' hA.ne', Real.log_div hA.ne' he.ne']
    ring
  have hh : damp s d ≤ eps/A := by
    unfold damp
    rw [← Real.exp_log (div_pos he hA)]
    apply Real.exp_le_exp.mpr
    linarith
  exact (le_div_iff₀ hA).mp hh

theorem tolerance_sqrt (A eps σ d : ℝ) (hA : 0 < A) (he : 0 < eps)
    (heA : eps ≤ A) (hd : 0 < d)
    (hσ : Real.sqrt (2 * Real.log (A/eps))/d ≤ σ) :
    damp (σ^2) d * A ≤ eps := by
  apply tolerance A eps (σ^2) d hA he
  have hlog : 0 ≤ Real.log (A/eps) :=
    Real.log_nonneg ((le_div_iff₀ he).2 (by simpa using heA))
  have hsq : (Real.sqrt (2 * Real.log (A/eps)))^2 = 2 * Real.log (A/eps) :=
    Real.sq_sqrt (by positivity)
  have hb := (div_le_iff₀ hd).1 hσ
  have hc : 0 ≤ σ*d := le_trans (Real.sqrt_nonneg _) hb
  have hsq2 := mul_self_le_mul_self (Real.sqrt_nonneg _) hb
  nlinarith [show (σ*d)^2 = σ^2*d^2 by ring]

-- B.26 positivity of the surviving time-averaged squared oscillatory weight.
theorem residual_positive {ι : Type*} (F : Finset ι) (s : ℝ)
    (w c : ι → ℝ) (i : ι) (hi : i ∈ F) (hc : c i ≠ 0) :
    0 < ∑ j ∈ F, (c j)^2 * damp s (w j)^2 := by
  have hp : 0 < (c i)^2 * damp s (w i)^2 :=
    mul_pos (sq_pos_of_ne_zero hc) (pow_pos (damp_pos _ _) _)
  exact lt_of_lt_of_le hp (Finset.single_le_sum (f := fun j => (c j)^2 * damp s (w j)^2) (fun j _ => mul_nonneg (sq_nonneg _) (sq_nonneg _)) hi)

-- B.23: normalized Gaussian Fourier transform, parametrized by b>0.
-- b = 1/(2σ²); division by the zero-frequency integral normalizes the kernel.
theorem normalized_gaussian_fourier (b w : ℝ) (hb : 0 < b) :
    (∫ x : ℝ, Complex.exp (Complex.I * (w : ℂ) * (x : ℂ)) *
        Complex.exp (-(b : ℂ) * (x : ℂ)^2)) /
      ((Real.pi / (b : ℂ)) ^ (1/2 : ℂ)) =
        Complex.exp (-(w : ℂ)^2 / (4 * (b : ℂ))) := by
  rw [fourierIntegral_gaussian (b := (b : ℂ)) (by simpa using hb) (w : ℂ)]
  have hn : ((Real.pi : ℂ) / (b : ℂ)) ^ (1/2 : ℂ) ≠ 0 := by
    apply Complex.cpow_ne_zero_iff.mpr
    left
    exact div_ne_zero (by exact_mod_cast Real.pi_ne_zero) (by exact_mod_cast hb.ne')
  exact mul_div_cancel_left₀ _ hn

-- Finite matrices in the energy eigenbasis. E is in angular-frequency units E/ℏ.
def channel {ι : Type*} (E : ι → ℝ) (s : ℝ) (X : Matrix ι ι ℂ) : Matrix ι ι ℂ :=
  fun i j => (damp s (E i-E j) : ℂ) * X i j

theorem channel_zero {ι : Type*} (E : ι → ℝ) (X : Matrix ι ι ℂ) :
    channel E 0 X = X := by ext i j; simp [channel, damp_zero]

theorem channel_add {ι : Type*} (E : ι → ℝ) (s t : ℝ) (X : Matrix ι ι ℂ) :
    channel E s (channel E t X) = channel E (s+t) X := by
  ext i j
  simp only [channel, damp_add, Complex.ofReal_mul]
  ring

theorem channel_trace {ι : Type*} [Fintype ι] (E : ι → ℝ) (s : ℝ)
    (X : Matrix ι ι ℂ) : Matrix.trace (channel E s X) = Matrix.trace X := by
  simp [Matrix.trace, channel, damp_diag]

theorem channel_unital {ι : Type*} [DecidableEq ι] (E : ι → ℝ) (s : ℝ) :
    channel E s (1 : Matrix ι ι ℂ) = 1 := by
  ext i j
  by_cases h : i=j
  · subst j; simp [channel, damp_diag]
  · simp [channel, Matrix.one_apply, h]

theorem channel_energy {ι : Type*} [Fintype ι] (E : ι → ℝ) (s : ℝ)
    (X : Matrix ι ι ℂ) :
    (∑ i, (E i : ℂ) * channel E s X i i) = ∑ i, (E i : ℂ) * X i i := by
  simp [channel, damp_diag]

theorem channel_linear_injective {ι : Type*} (E : ι → ℝ) (s : ℝ) :
    Function.Injective (channel E s) := by
  intro X Y h
  ext i j
  have hh := congrFun (congrFun h i) j
  change (damp s (E i-E j) : ℂ) * X i j =
    (damp s (E i-E j) : ℂ) * Y i j at hh
  exact mul_left_cancel₀ (by exact_mod_cast (damp_pos s (E i-E j)).ne') hh

-- Gauge projector simultaneous diagonal basis (general [H,Π]=0 admits such a basis).
def project {ι : Type*} (p : ι → ℂ) (X : Matrix ι ι ℂ) : Matrix ι ι ℂ :=
  fun i j => p i * X i j * p j

theorem channel_project {ι : Type*} (E : ι → ℝ) (p : ι → ℂ) (s : ℝ)
    (X : Matrix ι ι ℂ) :
    channel E s (project p X) = project p (channel E s X) := by
  ext i j
  simp only [channel, project]
  ring

-- Entrywise derivative for real/imaginary components, and double commutator.
theorem damp_deriv (s w : ℝ) :
    HasDerivAt (fun t : ℝ => damp t w) (-(w^2)/2 * damp s w) s := by
  unfold damp
  have hf : HasDerivAt (fun t : ℝ => -(t*w^2)/2) (-(w^2)/2) s := by
    simpa using (((hasDerivAt_id s).mul_const (w^2)).neg.div_const 2)
  convert hf.exp using 1; ring

theorem double_commutator {ι : Type*} [Fintype ι] [DecidableEq ι]
    (E : ι → ℝ) (X : Matrix ι ι ℂ) (i j : ι) :
    let H := Matrix.diagonal (fun k => (E k : ℂ))
    (H * (H*X-X*H)-(H*X-X*H)*H) i j = ((E i-E j : ℝ) : ℂ)^2 * X i j := by
  simp [Matrix.mul_apply, Matrix.diagonal_apply, Finset.sum_ite_irrel,
    Complex.ofReal_sub, sub_mul, mul_sub]
  ring

theorem gksl_identity {R : Type*} [Ring R] (H X : R) :
    H*(H*X-X*H)-(H*X-X*H)*H =
       H*H*X+X*H*H-(H*X*H+H*X*H) := by noncomm_ring

-- B.37: finite squared Hilbert-Schmidt convergence to the energy-block pinching.
def pinching {ι : Type*} (E : ι → ℝ) (X : Matrix ι ι ℂ) : Matrix ι ι ℂ :=
  fun i j => if E i = E j then X i j else 0

theorem hs_squared_bound {ι : Type*} [Fintype ι] (E : ι → ℝ) (s d : ℝ)
    (X : Matrix ι ι ℂ) (hs : 0 ≤ s)
    (hg : ∀ i j, E i ≠ E j → d^2 ≤ (E i-E j)^2) :
    (∑ i, ∑ j, ‖channel E s X i j - pinching E X i j‖^2) ≤
      (damp s d)^2 * ∑ i, ∑ j, ‖X i j - pinching E X i j‖^2 := by
  simp only [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  apply Finset.sum_le_sum
  intro j _
  by_cases h : E i=E j
  · simp [channel, pinching, h, damp_diag]
  · simp only [channel, pinching, h, if_false, sub_zero, norm_mul,
      Complex.norm_real, Real.norm_eq_abs, abs_of_pos (damp_pos _ _)]
    rw [mul_pow]
    exact mul_le_mul_of_nonneg_right
      (pow_le_pow_left₀ (damp_pos _ _).le (damp_le s _ d hs (hg i j h)) 2) (sq_nonneg _)

-- Entropy lemma for eigenvalues related by a doubly stochastic matrix (B.34-35).
-- The analytical manuscript derives these spectral weights from unital positivity.
theorem entropy_doubly_stochastic {ι : Type*} [Fintype ι]
    (p : ι → ℝ) (W : ι → ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hw : ∀ i j, 0 ≤ W i j)
    (hr : ∀ i, ∑ j, W i j = 1) (hc : ∀ j, ∑ i, W i j = 1) :
    (∑ j, Real.negMulLog (p j)) ≤
      ∑ i, Real.negMulLog (∑ j, W i j * p j) := by
  have he : ∀ i, (∑ j, W i j * Real.negMulLog (p j)) ≤
      Real.negMulLog (∑ j, W i j * p j) := by
    intro i
    simpa only [smul_eq_mul] using
      Real.concaveOn_negMulLog.le_map_sum (t := Finset.univ)
        (w := W i) (p := p) (fun j _ => hw i j) (hr i) (fun j _ => hp j)
  calc
    _ = ∑ i, ∑ j, W i j * Real.negMulLog (p j) := by
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl
      intro j _
      rw [← Finset.sum_mul, hc, one_mul]
    _ ≤ _ := Finset.sum_le_sum (fun i _ => he i)

-- B.38 and B.41: observational equality and tensor trace factorization.
def obsEquiv {M J : Type*} (Z : M → J → J → ℂ) (x y : M) : Prop :=
  ∀ a b, Z x a b = Z y a b

theorem obs_equivalence {M J : Type*} (Z : M → J → J → ℂ) :
    Equivalence (obsEquiv Z) := by
  constructor
  · intro x a b; rfl
  · intro x y h a b; exact (h a b).symm
  · intro x y z h k a b; exact (h a b).trans (k a b)

theorem spectator_trace {ι κ : Type*} [Fintype ι] [Fintype κ]
    (X : Matrix ι ι ℂ) (Y : Matrix κ κ ℂ) (hY : Matrix.trace Y = 1) :
    (∑ ij : ι × κ, X ij.1 ij.1 * Y ij.2 ij.2) = Matrix.trace X := by
  rw [Fintype.sum_prod_type]
  simp only [← Finset.mul_sum]
  change (∑ i, X i i * Matrix.trace Y) = Matrix.trace X
  rw [hY]
  simp [Matrix.trace]

theorem spectator_nonselection (d k : ℕ) (hd : 0 < d) (hk : 1 < k) : d < d*k := by
  nlinarith


-- Complete positivity: prove Gaussian Gram positivity by the exponential
-- series (no PSD or channel axiom), then the Schur-product factorization.
theorem gaussian_factor (s a b : ℝ) :
    damp s (a-b) = Real.exp (-(s*a^2)/2) *
      Real.exp (-(s*b^2)/2) * Real.exp (s*a*b) := by
  unfold damp
  rw [← Real.exp_add, ← Real.exp_add]
  congr 1
  ring

def gram {ι : Type*} (E : ι → ℝ) (s : ℝ) : Matrix ι ι ℂ :=
  fun i j => (damp s (E i-E j) : ℂ)

theorem exponential_gram_nonneg {ι : Type*} [Fintype ι]
    (s : ℝ) (E : ι → ℝ) (z : ι → ℂ) (hs : 0 ≤ s) :
    0 ≤ ∑ i, ∑ j, star (z i) * z j * (Real.exp (s*E i*E j) : ℂ) := by
  have hex (i j : ι) : HasSum
      (fun n : ℕ => star (z i) * z j * ((s*E i*E j : ℝ) : ℂ)^n / (n.factorial : ℂ))
      (star (z i) * z j * (Real.exp (s*E i*E j) : ℂ)) := by
    convert (NormedSpace.expSeries_div_hasSum_exp ℂ ((s*E i*E j : ℝ) : ℂ)).mul_left
      (star (z i) * z j) using 1
    · ext n; ring
    · rw [← Complex.exp_eq_exp_ℂ, Complex.ofReal_exp]
  have hsum : HasSum (fun n : ℕ => ∑ i, ∑ j,
      star (z i) * z j * ((s*E i*E j : ℝ) : ℂ)^n / (n.factorial : ℂ))
      (∑ i, ∑ j, star (z i) * z j * (Real.exp (s*E i*E j) : ℂ)) :=
    hasSum_sum (fun i _ => hasSum_sum (fun j _ => hex i j))
  have hterm (n : ℕ) :
      (∑ i, ∑ j, star (z i) * z j * ((s*E i*E j : ℝ) : ℂ)^n / (n.factorial : ℂ)) =
      ((s^n / (n.factorial : ℝ) : ℝ) : ℂ) *
        (star (∑ i, z i * (E i : ℂ)^n) * (∑ j, z j * (E j : ℂ)^n)) := by
    rw [star_sum]
    simp only [Complex.ofReal_div, Complex.ofReal_pow, Complex.ofReal_natCast,
      Complex.ofReal_mul, mul_pow, star_mul, star_pow, Complex.star_def, Complex.conj_ofReal]
    simp only [Finset.mul_sum, Finset.sum_mul]
    conv_rhs => rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i _
    apply Finset.sum_congr rfl
    intro j _
    ring
  apply hsum.nonneg
  intro n
  rw [hterm]
  have hn : 0 ≤ (s^n / (n.factorial : ℝ)) := by positivity
  exact mul_nonneg (by exact_mod_cast hn) (star_mul_self_nonneg _)

theorem gaussian_gram_psd {ι : Type*} [Fintype ι]
    (E : ι → ℝ) (s : ℝ) (hs : 0 ≤ s) : (gram E s).PosSemidef := by
  constructor
  · ext i j
    simp only [gram, Matrix.conjTranspose_apply, Complex.star_def, Complex.conj_ofReal]
    congr 1
    unfold damp
    congr 1
    ring
  · intro x
    let z := fun i => (Real.exp (-(s*(E i)^2)/2) : ℂ) * x i
    have hz := exponential_gram_nonneg s E z hs
    change 0 ≤ ∑ i, star (x i) * ∑ j, gram E s i j * x j
    simp only [Finset.mul_sum]
    convert hz using 1
    apply Finset.sum_congr rfl
    intro i _
    apply Finset.sum_congr rfl
    intro j _
    simp only [gram, gaussian_factor, Complex.ofReal_mul, z, star_mul, Complex.star_def, Complex.conj_ofReal]
    ring

theorem schur_psd {ι : Type*} [Fintype ι] (A B : Matrix ι ι ℂ)
    (ha : A.PosSemidef) (hb : B.PosSemidef) :
    Matrix.PosSemidef (fun i j => A i j * B i j : Matrix ι ι ℂ) := by
  obtain ⟨C, rfl⟩ := Matrix.posSemidef_iff_eq_transpose_mul_self.mp ha
  obtain ⟨D, rfl⟩ := Matrix.posSemidef_iff_eq_transpose_mul_self.mp hb
  let R : Matrix (ι × ι) ι ℂ := fun ij k => C ij.1 k * D ij.2 k
  have hr : (fun i j => (Cᴴ*C) i j * (Dᴴ*D) i j : ι → ι → ℂ) = Rᴴ*R := by
    ext i j
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, R,
      Fintype.sum_prod_type, star_mul, Finset.sum_mul, Finset.mul_sum]
    conv_lhs => rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro a _
    apply Finset.sum_congr rfl
    intro b _
    ring
  rw [hr]
  exact Matrix.posSemidef_conjTranspose_mul_self R

-- CP for every finite ancilla κ, using its arbitrary dimension, not only a
-- finite test set. On ι×κ the frequencies are E∘fst, so this is Φ⊗Id.
theorem channel_completely_positive {ι κ : Type*} [Fintype ι] [Fintype κ]
    (E : ι → ℝ) (s : ℝ) (hs : 0 ≤ s) (X : Matrix (ι × κ) (ι × κ) ℂ)
    (hX : X.PosSemidef) : (channel (E ∘ Prod.fst) s X).PosSemidef := by
  exact schur_psd _ _ (gaussian_gram_psd (E ∘ Prod.fst) s hs) hX


open scoped Kronecker

theorem spectator_SK {ι κ : Type*} [Fintype ι] [Fintype κ] [DecidableEq κ]
    (U V ρ : Matrix ι ι ℂ) (B σ : Matrix κ κ ℂ)
    (hB : Bᴴ * B = 1) (hσ : Matrix.trace σ = 1) :
    Matrix.trace ((U ⊗ₖ B) * (ρ ⊗ₖ σ) * (Vᴴ ⊗ₖ Bᴴ)) =
      Matrix.trace (U * ρ * Vᴴ) := by
  rw [← Matrix.mul_kronecker_mul, ← Matrix.mul_kronecker_mul, Matrix.trace_kronecker]
  have h : Matrix.trace (B*σ*Bᴴ) = 1 := by
    rw [Matrix.trace_mul_comm, ← Matrix.mul_assoc, hB, one_mul, hσ]
  rw [h, mul_one]


-- Linear map structure for the Schur channel.
def channelLinear {ι : Type*} (E : ι → ℝ) (s : ℝ) :
    Matrix ι ι ℂ →ₗ[ℂ] Matrix ι ι ℂ where
  toFun := channel E s
  map_add' X Y := by ext i j; simp [channel, mul_add]
  map_smul' a X := by ext i j; simp [channel, mul_left_comm]

theorem psd_diagonal_re {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A : Matrix ι ι ℂ) (ha : A.PosSemidef) (i : ι) : 0 ≤ (A i i).re := by
  have h := ha.re_dotProduct_nonneg (Pi.single i 1)
  simpa [dotProduct, Matrix.mulVec, Matrix.transpose_apply, Pi.single_apply, Pi.star_apply, ite_mul] using h

-- A normalized PSD ensemble resolving identity defines a doubly stochastic
-- matrix of diagonal weights in any fixed orthonormal basis.
theorem entropy_psd_ensemble {ι : Type*} [Fintype ι] [DecidableEq ι]
    (p : ι → ℝ) (hp : ∀ i, 0 ≤ p i) (R : ι → Matrix ι ι ℂ)
    (hR : ∀ j, (R j).PosSemidef) (htr : ∀ j, Matrix.trace (R j) = 1)
    (hun : ∑ j, R j = 1) :
    (∑ j, Real.negMulLog (p j)) ≤
      ∑ i, Real.negMulLog ((∑ j, (p j : ℂ) • R j : Matrix ι ι ℂ) i i).re := by
  let W := fun i j => (R j i i).re
  have hw : ∀ i j, 0 ≤ W i j := fun i j => psd_diagonal_re (R j) (hR j) i
  have hr : ∀ i, ∑ j, W i j = 1 := by
    intro i
    have h := congrArg (fun M : Matrix ι ι ℂ => (M i i).re) hun
    simpa [W, Matrix.sum_apply, Complex.re_sum] using h
  have hc : ∀ j, ∑ i, W i j = 1 := by
    intro j
    have h := congrArg Complex.re (htr j)
    simpa [W, Matrix.trace, Complex.re_sum] using h
  convert entropy_doubly_stochastic p W hp hw hr hc using 2
  simp [Matrix.sum_apply, Complex.re_sum, W, Complex.mul_re, mul_comm]

-- The rank-one coordinate projectors have trace one and sum to identity.
def coordProj {ι : Type*} [DecidableEq ι] (i : ι) : Matrix ι ι ℂ :=
  Matrix.diagonal (Pi.single i 1)

theorem coordProj_psd {ι : Type*} [Fintype ι] [DecidableEq ι] (i : ι) :
    (coordProj i).PosSemidef := by
  apply Matrix.PosSemidef.diagonal
  intro j
  by_cases h : j=i <;> simp [Pi.single_apply, h]

theorem coordProj_trace {ι : Type*} [Fintype ι] [DecidableEq ι] (i : ι) :
    Matrix.trace (coordProj i) = 1 := by simp [coordProj, Matrix.trace, Pi.single_apply]

theorem coordProj_sum {ι : Type*} [Fintype ι] [DecidableEq ι] :
    (∑ i : ι, coordProj i) = 1 := by
  ext i j
  by_cases h : i=j
  · subst j; simp [coordProj, Matrix.sum_apply, Pi.single_apply]
  · simp [coordProj, Matrix.sum_apply, Matrix.diagonal_apply, Matrix.one_apply, h]

theorem coordProj_weighted {ι : Type*} [Fintype ι] [DecidableEq ι] (p : ι → ℝ) :
    (∑ j, (p j : ℂ) • coordProj j) = Matrix.diagonal (fun j => (p j : ℂ)) := by
  ext i j
  by_cases h : i=j
  · subst j; simp [coordProj, Matrix.sum_apply, Pi.single_apply, mul_ite]
  · simp [coordProj, Matrix.sum_apply, Matrix.diagonal_apply, h]

-- Generic spectral entropy result in an explicitly supplied pair of unitary
-- eigenbases. No assumption of entropy monotonicity. The spectral theorem
-- supplies the bases for every Hermitian density operator.
theorem channel_spectral_entropy {ι : Type*} [Fintype ι] [DecidableEq ι]
    (E p q : ι → ℝ) (s : ℝ) (hs : 0 ≤ s) (hp : ∀ i, 0 ≤ p i)
    (U V : Matrix ι ι ℂ) (hu : Uᴴ*U=1) (hu' : U*Uᴴ=1)
    (hv : Vᴴ*V=1) (hv' : V*Vᴴ=1)
    (hq : Vᴴ * channel E s (U * Matrix.diagonal (fun i => (p i : ℂ)) * Uᴴ) * V =
       Matrix.diagonal (fun i => (q i : ℂ))) :
    (∑ i, Real.negMulLog (p i)) ≤ ∑ i, Real.negMulLog (q i) := by
  let R := fun j => Vᴴ * channel E s (U * coordProj j * Uᴴ) * V
  have hpos : ∀ j, (R j).PosSemidef := by
    intro j
    apply Matrix.PosSemidef.conjTranspose_mul_mul_same
    exact schur_psd _ _ (gaussian_gram_psd E s hs)
        ((coordProj_psd j).mul_mul_conjTranspose_same U)
  have htr : ∀ j, Matrix.trace (R j) = 1 := by
    intro j
    dsimp only [R]
    rw [Matrix.trace_mul_comm, ← Matrix.mul_assoc, hv', one_mul, channel_trace,
      Matrix.trace_mul_comm, ← Matrix.mul_assoc, hu, one_mul, coordProj_trace]
  have hsum : (∑ j, R j) = 1 := by
    dsimp only [R]
    simp_rw [← Matrix.sum_mul, ← Matrix.mul_sum]
    change Vᴴ * (∑ j, channelLinear E s (U * coordProj j * Uᴴ)) * V = 1
    rw [← map_sum, ← Matrix.sum_mul, ← Matrix.mul_sum, coordProj_sum, Matrix.mul_one, hu']
    change Vᴴ * channel E s 1 * V = 1
    rw [channel_unital, Matrix.mul_one, hv]
  have hweighted : (∑ j, (p j : ℂ) • R j) =
      Matrix.diagonal (fun i => (q i : ℂ)) := by
    have hterm (j : ι) : (p j : ℂ) • R j =
        Vᴴ * ((p j : ℂ) • channelLinear E s (U * coordProj j * Uᴴ)) * V := by
      dsimp only [R, channelLinear]
      rw [Matrix.mul_smul, Matrix.smul_mul]
      rfl
    simp_rw [hterm]
    rw [← Matrix.sum_mul, ← Matrix.mul_sum]
    have hsrc (j : ι) : (p j : ℂ) • (U * coordProj j * Uᴴ) =
        U * ((p j : ℂ) • coordProj j) * Uᴴ := by
      rw [Matrix.mul_smul, Matrix.smul_mul]
    simp_rw [← map_smul, hsrc]
    rw [← map_sum, ← Matrix.sum_mul, ← Matrix.mul_sum, coordProj_weighted]
    exact hq
  have h := entropy_psd_ensemble p hp R hpos htr hsum
  rw [hweighted] at h
  simpa using h


-- Actual von Neumann entropy, using Mathlib's spectral theorem for PSD matrices.
def entropy {ι : Type*} [Fintype ι] [DecidableEq ι]
    (X : Matrix ι ι ℂ) (hX : X.PosSemidef) : ℝ :=
  ∑ i, Real.negMulLog (hX.1.eigenvalues i)

theorem channel_positive {ι : Type*} [Fintype ι]
    (E : ι → ℝ) (s : ℝ) (hs : 0 ≤ s) (X : Matrix ι ι ℂ)
    (hX : X.PosSemidef) : (channel E s X).PosSemidef :=
  schur_psd _ _ (gaussian_gram_psd E s hs) hX

theorem entropy_increase {ι : Type*} [Fintype ι] [DecidableEq ι]
    (E : ι → ℝ) (s : ℝ) (hs : 0 ≤ s) (X : Matrix ι ι ℂ)
    (hX : X.PosSemidef) :
    entropy X hX ≤ entropy (channel E s X) (channel_positive E s hs X hX) := by
  let hY := channel_positive E s hs X hX
  let U : Matrix ι ι ℂ := hX.1.eigenvectorUnitary
  let V : Matrix ι ι ℂ := hY.1.eigenvectorUnitary
  have hu : Uᴴ * U = 1 := Matrix.mem_unitaryGroup_iff'.mp hX.1.eigenvectorUnitary.property
  have hu' : U * Uᴴ = 1 := Matrix.mem_unitaryGroup_iff.mp hX.1.eigenvectorUnitary.property
  have hv : Vᴴ * V = 1 := Matrix.mem_unitaryGroup_iff'.mp hY.1.eigenvectorUnitary.property
  have hv' : V * Vᴴ = 1 := Matrix.mem_unitaryGroup_iff.mp hY.1.eigenvectorUnitary.property
  have hx : X = U * Matrix.diagonal (fun i => (hX.1.eigenvalues i : ℂ)) * Uᴴ :=
    hX.1.spectral_theorem
  have hy : Vᴴ * channel E s X * V =
      Matrix.diagonal (fun i => (hY.1.eigenvalues i : ℂ)) :=
    hY.1.star_mul_self_mul_eq_diagonal
  apply channel_spectral_entropy E hX.1.eigenvalues hY.1.eigenvalues s hs
    hX.eigenvalues_nonneg U V hu hu' hv hv'
  rw [← hx]
  exact hy

theorem entropy_resolution_monotone {ι : Type*} [Fintype ι] [DecidableEq ι]
    (E : ι → ℝ) (s t : ℝ) (hs : 0 ≤ s) (ht : 0 ≤ t)
    (X : Matrix ι ι ℂ) (hX : X.PosSemidef) :
    entropy (channel E s X) (channel_positive E s hs X hX) ≤
      entropy (channel E (s+t) X) (channel_positive E (s+t) (add_nonneg hs ht) X hX) := by
  have h := entropy_increase E t ht (channel E s X) (channel_positive E s hs X hX)
  have he : channel E t (channel E s X) = channel E (s+t) X := by
    rw [channel_add, add_comm]
  -- Proof irrelevance identifies the positivity witnesses after the equality.
  exact h.trans_eq (by congr)


-- B.30 for any energy-block-compatible projector, not necessarily diagonal.
theorem channel_left_block {ι : Type*} [Fintype ι]
    (E : ι → ℝ) (s : ℝ) (P X : Matrix ι ι ℂ)
    (hp : ∀ i j, E i ≠ E j → P i j = 0) :
    channel E s (P*X) = P * channel E s X := by
  ext i j
  simp only [channel, Matrix.mul_apply, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro k _
  by_cases h : E i=E k
  · rw [h]; ring
  · simp [hp i k h]

theorem channel_right_block {ι : Type*} [Fintype ι]
    (E : ι → ℝ) (s : ℝ) (P X : Matrix ι ι ℂ)
    (hp : ∀ i j, E i ≠ E j → P i j = 0) :
    channel E s (X*P) = channel E s X * P := by
  ext i j
  simp only [channel, Matrix.mul_apply, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro k _
  by_cases h : E k=E j
  · rw [h]; ring
  · simp [hp k j h]

theorem commute_implies_block {ι : Type*} [Fintype ι] [DecidableEq ι]
    (E : ι → ℝ) (P : Matrix ι ι ℂ)
    (h : Matrix.diagonal (fun i => (E i : ℂ)) * P =
       P * Matrix.diagonal (fun i => (E i : ℂ))) :
    ∀ i j, E i ≠ E j → P i j = 0 := by
  intro i j hij
  have hh := congrFun (congrFun h i) j
  simp only [Matrix.diagonal_mul, Matrix.mul_diagonal] at hh
  have he : ((E i : ℂ)-(E j : ℂ)) * P i j = 0 := by
    rw [sub_mul, mul_comm (E j : ℂ), hh, sub_self]
  exact (mul_eq_zero.mp he).resolve_left (sub_ne_zero.mpr (by exact_mod_cast hij))

theorem gauge_preservation {ι : Type*} [Fintype ι] [DecidableEq ι]
    (E : ι → ℝ) (s : ℝ) (P X : Matrix ι ι ℂ)
    (h : Matrix.diagonal (fun i => (E i : ℂ)) * P =
       P * Matrix.diagonal (fun i => (E i : ℂ))) :
    channel E s (P*X*P) = P * channel E s X * P := by
  have hb := commute_implies_block E P h
  rw [channel_right_block E s P (P*X) hb, channel_left_block E s P X hb]

-- B.23: normalized Gaussian integral of an arbitrary finite correlation.
open MeasureTheory in
theorem gaussian_finite_sum {ι : Type*} (F : Finset ι) (b : ℝ) (hb : 0 < b)
    (w : ι → ℝ) (c : ι → ℂ) :
    (∫ x : ℝ, ∑ i ∈ F, c i *
        (Complex.exp (Complex.I * (w i : ℂ) * (x : ℂ)) *
          Complex.exp (-(b : ℂ) * (x : ℂ)^2))) /
        ((Real.pi / (b : ℂ)) ^ (1/2 : ℂ)) =
      ∑ i ∈ F, c i * Complex.exp (-(w i : ℂ)^2 / (4 * (b : ℂ))) := by
  have hi (i : ι) : Integrable (fun x : ℝ =>
      Complex.exp (Complex.I * (w i : ℂ) * (x : ℂ)) *
          Complex.exp (-(b : ℂ) * (x : ℂ)^2)) := by
    convert integrable_cexp_quadratic (b := (b : ℂ)) (by simpa using hb)
      (Complex.I * (w i : ℂ)) 0 using 1
    ext x
    rw [← Complex.exp_add]
    congr 1
    ring
  rw [integral_finset_sum F (fun i _ => (hi i).const_mul (c i))]
  rw [Finset.sum_div]
  apply Finset.sum_congr rfl
  intro i _
  rw [integral_const_mul, mul_div_assoc, normalized_gaussian_fourier b (w i) hb]

-- B.2-B.3: image in kernel for a two-step chain.
theorem boundary_image_in_kernel {R M N P : Type*} [Semiring R]
    [AddCommMonoid M] [AddCommMonoid N] [AddCommMonoid P]
    [Module R M] [Module R N] [Module R P]
    (d1 : N →ₗ[R] P) (d2 : M →ₗ[R] N) (h : d1.comp d2 = 0) :
    LinearMap.range d2 ≤ LinearMap.ker d1 := by
  rintro x ⟨y, rfl⟩
  change d1 (d2 y) = 0
  exact LinearMap.congr_fun h y

theorem exchange_coefficient_positive (a U k : ℝ) (ha : a ≠ 0)
    (hU : 0 < U) (hk : 0 < k) :
    0 < a^2*(4*U+k)/(4*U*(U+k)) := by
  have h : 0 < a^2 := sq_pos_of_ne_zero ha
  positivity

theorem spectator_arbitrary_size (d M : ℕ) (hd : 0 < d) :
    ∃ k : ℕ, M < d*k ∧ 1 < k := by
  refine ⟨M+2, ?_, by omega⟩
  nlinarith

end TFT.Bridge001

-- Kernel dependency audit of every campaign theorem.
#print axioms TFT.Bridge001.damp_pos
#print axioms TFT.Bridge001.damp_zero
#print axioms TFT.Bridge001.damp_diag
#print axioms TFT.Bridge001.damp_add
#print axioms TFT.Bridge001.damp_le
#print axioms TFT.Bridge001.damp_le_one
#print axioms TFT.Bridge001.damp_strict
#print axioms TFT.Bridge001.suppression
#print axioms TFT.Bridge001.phase_norm
#print axioms TFT.Bridge001.tolerance
#print axioms TFT.Bridge001.tolerance_sqrt
#print axioms TFT.Bridge001.residual_positive
#print axioms TFT.Bridge001.normalized_gaussian_fourier
#print axioms TFT.Bridge001.channel_zero
#print axioms TFT.Bridge001.channel_add
#print axioms TFT.Bridge001.channel_trace
#print axioms TFT.Bridge001.channel_unital
#print axioms TFT.Bridge001.channel_energy
#print axioms TFT.Bridge001.channel_linear_injective
#print axioms TFT.Bridge001.channel_project
#print axioms TFT.Bridge001.damp_deriv
#print axioms TFT.Bridge001.double_commutator
#print axioms TFT.Bridge001.gksl_identity
#print axioms TFT.Bridge001.hs_squared_bound
#print axioms TFT.Bridge001.entropy_doubly_stochastic
#print axioms TFT.Bridge001.obs_equivalence
#print axioms TFT.Bridge001.spectator_trace
#print axioms TFT.Bridge001.spectator_nonselection
#print axioms TFT.Bridge001.gaussian_factor
#print axioms TFT.Bridge001.exponential_gram_nonneg
#print axioms TFT.Bridge001.gaussian_gram_psd
#print axioms TFT.Bridge001.schur_psd
#print axioms TFT.Bridge001.channel_completely_positive
#print axioms TFT.Bridge001.spectator_SK
#print axioms TFT.Bridge001.psd_diagonal_re
#print axioms TFT.Bridge001.entropy_psd_ensemble
#print axioms TFT.Bridge001.coordProj_psd
#print axioms TFT.Bridge001.coordProj_trace
#print axioms TFT.Bridge001.coordProj_sum
#print axioms TFT.Bridge001.coordProj_weighted
#print axioms TFT.Bridge001.channel_spectral_entropy
#print axioms TFT.Bridge001.channel_positive
#print axioms TFT.Bridge001.entropy_increase
#print axioms TFT.Bridge001.entropy_resolution_monotone
#print axioms TFT.Bridge001.channel_left_block
#print axioms TFT.Bridge001.channel_right_block
#print axioms TFT.Bridge001.commute_implies_block
#print axioms TFT.Bridge001.gauge_preservation
#print axioms TFT.Bridge001.gaussian_finite_sum
#print axioms TFT.Bridge001.boundary_image_in_kernel
#print axioms TFT.Bridge001.exchange_coefficient_positive
#print axioms TFT.Bridge001.spectator_arbitrary_size
