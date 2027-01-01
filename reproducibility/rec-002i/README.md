# REC-002I deterministic replay

From repository root, run `python reproducibility/rec-002i/replay.py | cmp - reproducibility/rec-002i/results.json`. The exact graph budget and antisymmetric scalar trial-current identities use the unchanged REC-G/H mesh builder. The rational scale comparisons use 24 examples with common exponents zero, one and two. No interacting current matrix elements, propagation, physical normalization or continuum limit are numerically simulated.
