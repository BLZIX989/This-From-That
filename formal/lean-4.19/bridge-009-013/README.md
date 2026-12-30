# BRIDGE-009–013 Lean 4 formalization

Target: Lean 4.19.0 and Mathlib c44e0c8ee63ca166450922a373c7409c5d26b00b. From the repository's formal/lean-4.19 project, run lake env lean bridge-009-013/SpectralDecoupling.lean. The updated verify.sh also includes this pending-check candidate in fresh CI and inspects all explicit axiom reports. There is no archived verification log for this source at the time it is added.

The source develops 18 declarations: a noncommutative product rule, scalar torque sign and collinearity, bond-bound aggregation, cosine and half-angle dispersion, finite positive spectral sums, finite-moment log-convexity, moment ratios, conditional source decoupling, epsilon-form collapse and suppression, and normalized response survival. The local spin-operator norm bound is an explicit hypothesis of the aggregation theorem. Scalar polynomial identity is not an operator-algebra verification of all spin commutators. Numerical Ritz values, a global ground state, a uniform spectral gap, and physical continuum identification are not Lean theorems.

No sorry, admit or custom axiom is supplied. This source must not be described as kernel-verified until the fresh check actually succeeds.
