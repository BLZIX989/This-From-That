# This From That — Lean 4 verification layer

This is the first formal-verification companion to *This From That*, Volume II.
It is deliberately a small, auditable kernel rather than an attempt to translate
all of mathematical physics into Lean in one pass.

## Toolchain

- Lean: `leanprover/lean4:v4.37.1`
- Mathlib: `leanprover-community/mathlib4`, tag `v4.37.1`

The versions are pinned in `lean-toolchain` and `lakefile.toml` for reproducible
local builds.

## What this first layer formalizes

`TFT/FiniteSpectralDistinction.lean` contains:

1. An exact rational tangent-remainder identity for
   `x ↦ 1 / ((1+t*x)(1+2*t*x))`.
2. The tangent-line lower bound on the nonnegative half-line.
3. A finite compressed spectral-measure structure with nonnegative weights,
   positive total mass `v`, nonnegative support, and normalized first moment
   `beta`.
4. The exact midpoint-defect identity for the finite Schur-complement response.
5. The sharp Jensen lower bound

   ```text
   t^2 * v / ((1+t*beta)*(1+2*t*beta)) <= D(t).
   ```

6. The three-point minimax obstruction for every affine inverse-response fit.

`TFT/ExactArithmetic.lean` contains exact rational regression checks for the
published plaquette values of `v`, `beta`, the midpoint defect, and the claimed
half-defect minimax value.

No `sorry`, `admit`, or new axioms are used in these files.

## Important scope boundary

This is a formalization of the **finite compressed-spectrum inequality and its
algebraic consequences**. It does not yet formalize the entire operator-theoretic
pipeline which starts from an arbitrary positive self-adjoint Hamiltonian,
constructs the unbounded multiplication operator on `L²(pi)`, proves the
Schur-complement representation in that generality, and identifies its
compressed spectral measure. That bridge is the next formalization target.

Likewise, the following are not yet machine-checked here:

- the general spectral-edge reconstruction theorem for arbitrary self-adjoint
  operators and dense probe domains;
- the Osterwalder–Schrader continuum reconstruction / uniform-gap transfer;
- the physical hypotheses used in the conditional Yang–Mills and gravity
  closure statements;
- KMS/MSS analyticity arguments and interacting thermal-noise estimates.

The exact rational theorems check arithmetic identities for the stated inputs;
they do not independently derive those inputs from the source Hamiltonian.

## Build

With Lean 4.37.1 and network access available:

```bash
lake update
lake exe cache get
lake build
```

To inspect the public theorem statements in Lean:

```bash
lake env lean Main.lean
```

(If you prefer not to install Mathlib globally, Lake manages the project-local
dependency in `.lake/packages`.)

## Formalization policy

- A theorem is marked **machine-checked** only after `lake build` succeeds on the
  pinned toolchain.
- A theorem proved under explicit structure fields is reported as conditional
  on those fields; the fields are not silently promoted to derived physics.
- No finite-dimensional certificate is described as a continuum or
  thermodynamic-limit proof.
- Numerical regression checks and analytic theorems are kept as separate
  artifacts.
