# TFT-GAUGE-003B exact reproduction

[Derivation and scope](../../docs/gauge-003b-pair-bound/README.md). Python 3.11+ and SymPy 1.14.0.

    python computational/gauge-003b-pair-bound/certificate.py --check computational/gauge-003b-pair-bound/results.json

The script reconstructs the original archived 600-cell graph; verifies exact spin raising and bond matrices, metric-preserving automorphisms and deck maps, bipartition, pair classes, matching, exact trace moments and rational inequalities for the analytic comparison theorem. Does not diagonalize the entire many-body Hamiltonian or perform Lean verification. No empirical matching or new interaction. Scoped source provenance in provenance.csv is independent of the concurrent repairs to central provenance.
