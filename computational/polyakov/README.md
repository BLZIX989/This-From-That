# Polyakov action: discrete benchmark and microscopic derivation program

This experiment is a **fixed-weight Euclidean Dirichlet-energy benchmark**, not
a complete Polyakov action with a variable worldsheet metric and not evidence
that strings, a Lorentzian worldsheet or target geometry follow from TFT.

The benchmark uses
`S_h[X]=(T/2) sum_{unoriented {i,j}} w_ij ||X_i-X_j||^2`,
and verifies the exact finite variation
`dS_h/dX_i=T sum_{j~i} w_ij(X_i-X_j)=T(L_w X)_i`.

Run `python3 computational/polyakov/polyakov_discrete.py` using the Python
standard library. The script checks exact energy, gradient, Laplacian zero
mode, translations, target-space rotations and quadratic Taylor identity.

## Proof and implementation obligations

Before physical identification, independently establish a convergent
two-dimensional worldsheet discretization with chosen boundary conditions,
appropriate induced conductances, and a compatible target metric. Variable
worldsheet metric variation, the stress-tensor constraints and Weyl symmetry
are separate, unproved steps; fixed weights alone cannot test them. Lorentzian
signature and its causal/gauge structure require separate treatment.

A candidate TFT dictionary must be defined from the canonical microscopic
model (FM and BRIDGE data) into effective fields, and its residual and
continuum scaling must be estimated without fitting away discrepancies.

Future Lean modules must be added to the archived provenance and source
manifests truthfully. Do not alter or silently overwrite historic certificates.
The initial numerical check can run in a dedicated CI job without modifying
the pre-existing integrity checker.
