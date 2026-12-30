# Source-selection certificate

Run from the repository root with Python 3 and SymPy:

    python computational/bridge-007/source_selection_certificate.py

The default geometry helper directory is computational/bridge-003 and can be overridden with --geometry-dir. The exact result is written beside the script, with an optional --output path. It uses exact SymPy integer/rational matrices on the spin-2 dimer and complete balanced four-node graph; the polynomial spin basis carries a nontrivial diagonal Gram metric. The response eigenvalues are 8,0 and 40/3,4/15,4/15,0 in dimensionless exchange units. These are small exact benchmarks, not actual large-cover spectra.

The script also reconstructs all five orbit covers with the archived ordered 600-cell vertices and independently verifies connectivity and bipartition. It traverses fundamental cycles on the regular lifted graph and checks the actual original full spin transporter using exact quaternion products in Z[phi]. The witness's scalar part vanishes exactly and the imaginary part is nonzero; the product represents a pi rotation. Real normalization factors are irrelevant to the flatness test. The total of 333,905 assertions mostly counts edge-by-edge coloring tests rather than independent theorems.

No floating-point diagonalization, new Lean proof or thermodynamic convergence claim is made. The theorem is analytic and the certificate independently checks finite examples and the exact geometry obstruction.
