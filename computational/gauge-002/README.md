# TFT-GAUGE-002 reproducibility

[Derivation](../../docs/gauge-002/README.md). Python 3.11 + SymPy 1.14.0; from repo root:

    python computational/gauge-002/certificate.py --check computational/gauge-002/results.json

Exact CAR one-hole basis, 10×10 symbolic Feshbach matrices and independent original four-state electric coordinate computation at three rational input pairs. Uses original Bridge 003 geometry helpers to calculate 15-sheet pair-cover signed holonomies. The normalized fourth operator includes folded terms. No new Lean check, diagonalization of full 600-cell matter Hamiltonian, isolated physical color band or continuum is claimed. Running without --check prints deterministic JSON.
# GAUGE-002 exact reproduction

Run `python computational/gauge-002/certificate.py --check computational/gauge-002/results.json` from repository root with Python 3.11 or later. The standard library alone is used, with exact signed occupation arithmetic and unbounded integers/fractions. The three direct four-hop replays and symbolic denominator-resolved path weights are independent aggregations of the same canonical hopping matrix. The script does not enumerate the full 600-cell Fock space. The proof extending the specified fourth-order transfer matrix element to the full graph is in [the GAUGE-002 research checkpoint](../../docs/gauge-002/README.md). No new Lean proof or continuum extrapolation is claimed.
