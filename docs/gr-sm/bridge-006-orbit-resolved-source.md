# TFT-BRIDGE-006 — Independent electronic orbit sources

Keith Blaze, Dec. 30, 2026. Read the [proof manuscript](../../manuscripts/bridges/TFT_BRIDGE_006_Orbit_Resolved_Source.pdf), [LaTeX](../../sources/latex/bridges/TFT_BRIDGE_006_Orbit_Resolved_Source.tex), [proof register](bridge-006-proof-register.csv), [equation register](bridge-006-equation-register.csv) and [exact certificate](../../computational/bridge-006/README.md).

## What was derived

GRSM.T13–T19 extend GRSM.T01–T12. The FM.18 Hamiltonian is unchanged at zero source. Distinct probe energies couple to collective orbit spin, rather than to the same shared homogeneous spin used in Bridge 005:

```math
H(j,k)=H_E+H_U+aT(\theta)-jS_X(\mathbf u)-kS_Y(\mathbf v),\quad
S_X(\mathbf u)=\tfrac12\sum_{f\in X}c_f^\dagger(\mathbf u\cdot\sigma)c_f.
```

The two probes commute with the exact gauge projector and preserve total number. Let d be lifted distance between X and Y. Any trace term with one spin insertion at each node vanishes unless its balanced hopping support connects the two. At least 2d hops are required. The first possible contribution to the mixed Hessian is order beta^(2d+2). If the nodes are disconnected, independent spin rotations force zero for every temperature.

For the full twisted rank sector and identity-spin transporter, the minimal-degree normalized coefficient follows exactly from the fixed-number fermion determinant:

```math
\partial_j\partial_k\Gamma\big|_0
=-\frac{\ell_{2d+2}(F)}{2(2d+1)!}\,
a^{2d}\beta^{2d+2}\mathcal W_{XY}(\theta)
(\mathbf u\cdot\mathbf v)+O(\beta^{2d+3}),
```

where F=24N, ell is the canonical binomial average of the log determinant derivative and W is the averaged squared Hilbert–Schmidt norm of the shortest-path transport block. In particular, at adjacent orbits linked by one edge,

```math
C_F=\frac{F^2}{6(2F-1)(2F-3)}>0,\qquad
\partial_j\partial_k\Gamma\big|_0
=C_F a^2\beta^4(\mathbf u\cdot\mathbf v)+O(\beta^5).
```

For infinitesimal positive source energies the mixed quadratic term favors antiparallel orientations, the opposite tendency to the homogeneous source in ES.04. The limit of C_F is 1/24, not a physical constant or a fixed-temperature continuum limit. A Cauchy bound in OR.10 gives a rigorous sufficiently-high-temperature sign interval at every fixed finite volume. The phase derivative of W is minus the average sum of squared differences of shortest path phase integrals. This is zero below the loop threshold and incorporates contact terms rather than using only paramagnetic current.

The archived two-cell pair-source columns are exactly b_+^dagger b_-^dagger acting on the number-F state. In the conditional case of a singlet base vector and positive Gram matrix, whitening gives an equivariant isometry and the contact is C=c_s P_s+c_t P_t, c_s,c_t nonnegative. Their difference is not fixed by positivity. The atomic flag singlet sum is 4I−S_X·S_Y, but this does not identify the whitened pair contact with the finite Gibbs Hessian.

## Verification and next obligation

There are 38 integer/rational assertions, including exact direct signed-Fock trace tests on paths and a diamond, and the archived residual-diagonal 3,270-dimensional physical two-cell benchmark, where the separate coefficient is 104/1635. The five adjacent exact fractions appear in the manuscript. Higher-distance coefficients per unit of walk weight are computed for d=1–4, not asserted to be universal in d. No new Lean kernel check has been performed.

GRSM.B02/B15 and B03/B04 remain open as physical obligations; GRSM.B22 is a finite mixed-response advance. An independently selected microscopic source map (low-energy, projected representation, normalization and controlled continuum limit) is still missing. The next proof obligation is the uniform or low-energy response comparison between the distinct pair channels, including their contact and exchange terms under refinement and the original nontrivial spin transporter. No physical c_R, Newton constant or weak coupling follows from the current result.

The [complete original 31-file campaign](../../reproducibility/grsm-complete-bridge/) is preserved separately from the active 26-node bridge map. The [Bridge 005 snapshot](../../reproducibility/bridge-005-snapshot/) preserves the 44 checkpoint archive entries. The [current consolidated registry snapshots](../../registers/grsm-progress/) extend the earlier records without renumbering them.
