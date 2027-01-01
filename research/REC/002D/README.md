# TFT–REC–002D — Nondegenerate radial refinement
Depends on REC–002C (PR #67), base 7411bd357caf9c827244dda09daf262dba8a272a.

A positive radial 1–4 subdivision is nondegenerate, preserves boundary and exterior flag projectivity, but is count-changing and retains all original edges. Exact replay checks 621 parents, 2,484 children, 1,242 exterior projectivities, 3,726 internal edges and 7,452 based triangles. Internal holonomies generate S3 on nonzero residual V4 labels; no nonzero parallel charge extends to a cluster. The real sum-zero charge-connection Laplacian has spectrum 1 (3), 3 (2), 5 (3), with dimensionless local lower bound 1. Summing disjoint internal cluster energies gives the same lower bound on the full unweighted fine charge-connection graph for any complete 1–4 subdivision (REC.002D.12). Conditional extension of the archived spin formula to irregular spherical circumcenters is diagnostic only.

- [Derivation (TeX)](../../../manuscripts/refinement/TFT_REC_002D_Nondegenerate_Refinement.tex) · [PDF](../../../manuscripts/refinement/TFT_REC_002D_Nondegenerate_Refinement.pdf)
- [Dependency register](dependency-register.csv) · [Source map](source-map.csv) · [Equation subregister](../../../registers/rec/002d-equation-register.csv)
- [Exact replay](../../../reproducibility/rec-002d/replay.py) · [Results](../../../reproducibility/rec-002d/results.json)
- [Lean 4.19 source](../../../formal/lean-4.19/rec-002d/Refinement.lean) — scoped CI passed (Lean 4.19.0; nine declarations); [axiom reports](lean-axioms.log), [declaration audit](declaration-audit.csv), [verification result](verification-result.json).
- [SHA-256 manifest](SHA256SUMS)

Next: shape-controlled mesh-vanishing refinement with edge/face subdivision and intrinsic nonflat physical transport. Full physical projector/state map, Hamiltonian, uniform continuum bounds and Millennium theorems remain open. No original microscopic action or earlier REC register changed.
