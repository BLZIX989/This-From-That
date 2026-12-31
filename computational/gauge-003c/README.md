# Exact pair-insertion source and moment certificate

Run from the repository root using Python 3.11+ and SymPy 1.14.0:

    python computational/gauge-003c/certificate.py --check computational/gauge-003c/results.json

Exact spin matrices and rational checks; depends on both restored GAUGE-003B result JSON files. The analytical derivation is docs/gauge-003c/README.md. This proves and checks source algebra and spectral sum rules for the full spin-inclusive second-order operator, not an actual ground solve, full microscopic spectral response, fourth-order excitation band or physical color identification.
