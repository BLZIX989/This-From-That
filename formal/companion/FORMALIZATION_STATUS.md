# Formalization status — 30 December 2026

## Status of the current package

**Prepared Lean 4 / Mathlib project; not yet kernel-checked in the authoring runtime.**
The current runtime has no `lean` or `lake` executable, and outbound DNS is
unavailable, so it cannot install the pinned toolchain or Mathlib dependency.
The source is written as a Mathlib-based formalization, but must be compiled with
`lake build` before any declaration is labelled machine-verified.

## Proof inventory

| Lean declaration | Mathematical content | Status |
|---|---|---|
| `kernel_tangent_identity` | Exact tangent-remainder algebraic identity | Source proof prepared; compile check pending |
| `kernel_tangent_lower` | Pointwise convex/tangent lower bound | Source proof prepared; compile check pending |
| `FiniteCompressedSpectrum.midpointDefect_eq_distinction` | Exact three-frequency cancellation identity for finite compressed measure | Source proof prepared; compile check pending |
| `FiniteCompressedSpectrum.distinction_lower_bound` | Jensen-type sharp lower bound from finite positive weights and first moment | Source proof prepared; compile check pending |
| `FiniteCompressedSpectrum.distinction_pos` | Strict positivity for positive frequency and positive compressed mass | Source proof prepared; compile check pending |
| `affine_fit_midpoint_error` | Minimax obstruction for any affine inverse-response fit | Source proof prepared; compile check pending |
| `affine_fit_error_ge_half_midpoint_defect` | Half-midpoint-defect lower bound | Source proof prepared; compile check pending |
| `plaquette_exact_jensen_equality` | Exact rational equality for reported `v`, `beta`, and defect | Source proof prepared; compile check pending |
| `plaquette_exact_minimax_error` | Exact rational half-defect identity | Source proof prepared; compile check pending |

## What must be added before formal verification of the full theorem

1. Formalize a finite-dimensional positive self-adjoint multiplication operator
   and its block decomposition relative to the constant vector.
2. Prove the Schur-complement resolvent identity in Lean, rather than taking the
   compressed response form as the definition of the finite response model.
3. Derive the compressed spectral measure's mass and first moment from the
   variance and third normalized moment of the original spectral variable.
4. Extend from finite support to general positive Borel measures, including the
   domain/self-adjointness conditions for unbounded multiplication operators.
5. Formalize the dense-probe spectral-edge identity using the spectral theorem
   and the `L^p`-norm convergence to the essential supremum.
6. Formalize continuum transfer only after the reconstruction and convergence
   hypotheses have explicit Lean representations.

## Editorial recommendation

The volume should distinguish three statuses:

- **Lean-verified:** compiled by the Lean kernel on the pinned toolchain.
- **Mathematically proved, not yet formalized:** paper proof exists, no Lean proof
  yet.
- **Conditional physical hypothesis:** theorem follows only after explicitly
  stated physical assumptions are supplied.

The current package is the first step toward the first category, not a claim that
the full Volume II is already formally verified.
