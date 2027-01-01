# REC–002M deterministic replay

Run from repository root:

```sh
set -euo pipefail
python reproducibility/rec-002m/replay.py | cmp - reproducibility/rec-002m/results.json
sha256sum -c research/REC/002M/SHA256SUMS
```

Ten canonical refined geometries (5-, 16- and 600-cell families) cover 38,512 tetrahedra, 57,768 internal edges, 19,256 exterior edges and 115,536 mixed paths. The replay checks exact exterior line graph incidence and degree, two rational coordinate decomposition checks per internal edge, a sharp abstract frame bound and null pattern, and rational spectral and two-level curvature examples. These are exact geometry/algebra certificates, not a numerical solution or approximation of the interacting ground state. The analytical operator and spectral proofs are in the manuscript.

Lean 4.19 and pinned Mathlib: from formal/lean-4.19 run `lake env lean rec-002m/Susceptibility.lean`. Axiom reports are audited; only scoped scalar identities and inequalities are formalized.
