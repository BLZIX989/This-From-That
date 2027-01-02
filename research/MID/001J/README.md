# TFT–MID–001J — Certified separator obstruction

**2 January 2027.** On the unchanged CAL.524 radial-affine regular 16-cell reference family, the stronger MID-I all-mesh top-two lower gap conjecture is **refuted**, not merely left unresolved.

The balanced alternating-coordinate separator
`s=(|p0|+|p2|-|p1|-|p3|)/sum|pi|=0` is invariant under coordinate sign flips and exchanged in sign under cyclic coordinate rotation. Exact adaptive dyadic interpolation over all nine intersecting support strata, all relevant clipped templates and both tangent signs certifies a uniform local upper bound 344205/100000. The MID-E independently checked recurrent Bloch lower witness is 34421/10000. The separator margin is at least 1/20000. The replay verifies 41,606 signed 64-dimensional ring matrices with exact integer residual checks and rational grid coverage.

Compactness and actual finite-mesh tangent recurrence give a fixed barred strip with form floor γ=1/40000 for sufficiently fine meshes. The nearest-neighbor ground-state identity yields exponentially small mass in the inner strip. In the minimal-rank case, the Clifford sign reflections make both squared-cutoff compressions scalar on the rank-four ground space, and the cyclic symmetry makes their scalars equal. Two disjoint localized four-dimensional images give eight trial vectors. Higher ground rank already repeats the reduced top eigenvalue. With eigenvalues ordered **with multiplicity**,
`0 <= m²(β1,m−β2,m) <= (8 c²/δ²) 2^(-floor(δ m/(2c/sqrt(γ)+c))) -> 0`, where c=6 and δ>0 exists but is not numerically evaluated. The weaker bound O(m^-4) on the unnormalized gap also follows without iteration.

This is a computer-assisted analytical all-mesh theorem for the reference top-two gap, **not** a proof of the physical interacting gap. If the reduced upper edge is eventually simple, the first positive reference gap collapses at quadratic scaling. Otherwise the result concerns top-edge multiplicity, not the gap above the entire ground space. The actual rank, positive-energy source residues, onset mesh, physical clock, and interacting dynamics remain open. Prior finite positive gap certificates are consistent with this theorem.

A fixed bounded Lipschitz source F=f₊−f₋ also obeys PFP=0 at rank four, with its entire positive-energy spectral mass tending to unit mass at zero for the quadratic reference clock along any unbounded rank-four subsequence. In particular every fixed-time connected Euclidean correlation tends to one. This does not apply to arbitrary rank, the four linear coordinate sources, or the original interacting model.

## Deliverables

- [Proof manuscript LaTeX](../../../manuscripts/refinement/TFT_MID_001J_Separator_Obstruction.tex), [PDF](../../../manuscripts/refinement/TFT_MID_001J_Separator_Obstruction.pdf).
- [Exact replay](../../../reproducibility/mid-001j/separator_replay.py), [pinned results](../../../reproducibility/mid-001j/results.json).
- [Lean 4.19 scalar/quantified closure kernels](../../../formal/lean-4.19/mid-001j/SeparatorObstruction.lean), [verification](verification-result.json), [archived axiom reports](lean-axioms.log). Both [scoped GitHub jobs](https://github.com/BLZIX989/This-From-That/actions/runs/53305336310) passed, including all 11 Lean declarations.
- [Equation registry](../../../registers/mid/001j-equation-register.csv), [dependency registry](dependency-register.csv).

## Next phase MID–001K

Measure and control the full soft spectral cluster and its source residues, including stable rank and projector convergence. Establish whether any physical superselection rule or gauge constraint removes the soft modes, and verify that actual connected observables descend; no arbitrary projection is permitted. Revisit MAP.12 fixed positive window, MAP.13 reference-to-interacting matching, MAP.06 physical coercivity, DYN–003 and REC–002N/Q/R/T in parallel as research directions. The stronger reference top-two floor must not be used as an assumption. No physical parameter, GCI milestone or Millennium theorem is promoted.
