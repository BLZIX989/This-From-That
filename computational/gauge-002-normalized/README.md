# TFT-GAUGE-002 reproducibility

[Derivation](../../docs/gauge-002/README.md). Python 3.11 + SymPy 1.14.0; from repo root:

    python computational/gauge-002-normalized/certificate.py --check computational/gauge-002-normalized/results.json

Exact CAR one-hole basis, 10×10 symbolic Feshbach matrices and independent original four-state electric coordinate computation at three rational input pairs. Uses original Bridge 003 geometry helpers to calculate 15-sheet pair-cover signed holonomies. The normalized fourth operator includes folded terms. No new Lean check, diagonalization of full 600-cell matter Hamiltonian, isolated physical color band or continuum is claimed. Running without --check prints deterministic JSON.
