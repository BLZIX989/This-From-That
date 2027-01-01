# REC–002N exact replay

Run from repository root: `python reproducibility/rec-002n/replay.py | cmp - reproducibility/rec-002n/results.json` with pipefail. Then `sha256sum -c research/REC/002N/SHA256SUMS`. Ten geometries, exact line-graph degree/incidence, rational Gram and Schur tests, five exact determinant evaluations for the 40-dimensional K5 example and scalar polynomial/threshold identities. These are not a numerical ground-state solver; general determinant identity is analytical. Lean 4.19: from formal/lean-4.19 run `lake env lean rec-002n/Infrared.lean`.
