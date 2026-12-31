# TFT-GAUGE-003B exact reproduction

[Derivation and scope](../../docs/gauge-003b/README.md). Python 3.11+ and SymPy 1.14.0.

    python computational/gauge-003b/certificate.py --check computational/gauge-003b/results.json

The script reconstructs the original archived 600-cell graph; verifies exact spin raising and bond matrices, metric-preserving automorphisms and deck maps, bipartition, pair classes, matching, exact trace moments and rational inequalities for the analytic comparison theorem. Does not diagonalize the entire many-body Hamiltonian or perform Lean verification. No empirical matching or new interaction. Scoped source provenance in provenance.csv is independent of the concurrent repairs to central provenance.
# Spin-inclusive sector selection certificate

Run from the repository root, Python 3.11+ with SymPy 1.14.0:

    python computational/gauge-003b/certificate.py --check computational/gauge-003b/results.json

Generate a fresh result with --output /tmp/gauge-003b-results.json. Dependencies are the original bridge-003 geometry/projectivity helpers and the two merged GAUGE-003A result JSON files for the crosscheck. The certificate uses exact spin matrices, integer graph BFS/augmenting matching, exact angular momentum, global geometric symmetry over Q(sqrt(5)) and rational root isolation. The illustrative twisted square has a nonflat closing bond but is not a subgraph of the 600-cell dual lift. The all-spin-two sector ordering and explicit ultra-conservative gap bound are proved analytically in docs/gauge-003b/README.md; the certificate checks their finite inputs. No full 3600-spin eigensolver, Lean kernel check or physical mass calibration.
