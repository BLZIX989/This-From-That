# REC–002G exact replay

Run from the repository root: `python reproducibility/rec-002g/replay.py | cmp - reproducibility/rec-002g/results.json`.

The standard-library replay uses the canonical flag permutations, exact fermionic signs and integer bitstrings for the identity-spin two-site half-filled atomic trial. It checks all 24 projectivities and four link values, the orthogonality of the 48 one-hop states at each link value and the four Fourier components of squared norm 12. The local current star is certified by its exact integer cubic identity. Terminal perfect matchings are checked on ten predecessor mesh cases totaling 38,512 cells and 19,256 edges. Rational trial and window examples are certificates of the scalar inequalities, not many-body diagonalizations or estimates of the actual pole locations. The arbitrary-spin argument, variational bound for the interacting ground state and spectral sum rules are analytical. No couplings are fitted.
