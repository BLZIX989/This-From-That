# REC–002P exact replay

From repository root with pipefail: `python reproducibility/rec-002p/replay.py | cmp - reproducibility/rec-002p/results.json` and `sha256sum -c research/REC/002P/SHA256SUMS`.

Exact rational illustrative 3-by-3 matrices check compressed-commutator and continuity identities, missing first-moment contact (four in this example) and 16 filtered transition identities. The rational filter inequalities, equal-first-moment illustrative spectra, nonzero-variance centroid counterexample, concentration and finite-time scalar constants are tested exactly. Ten geometries (38,512 cells, 77,024 links) check the sampled barycentric density-source budget with illustrative bounded bond weights, not interacting ground expectations. Compactification and locality results are analytical; no numerical interacting spectrum or physical field is computed.

From formal/lean-4.19 run `lake env lean rec-002p/SourceTransfer.lean`; scoped noncommutative and scalar algebra proof reports are audited for allowed axioms.
