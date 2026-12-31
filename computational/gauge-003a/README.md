# TFT-GAUGE-003A — exact spectrum certificate

[Derivation](../../docs/gauge-003a/README.md). Python 3.11+ and SymPy 1.14.0.

    python computational/gauge-003a/certificate.py --check computational/gauge-003a/results.json

The complete spectrum is specified by monic characteristic factors with multiplicities per root and exact rational root isolation intervals. No floating eigensolver needed. Reconstructs signed adjacency from archived projectivities, verifies graph automorphisms, integer walks and exact CRT traces, and replays the Bridge 008 quaternion witnesses for the analytic coherent-embedding leakage theorem. No full Fock-space or Lean proof, no physical gauge identification. Without --check prints JSON.
