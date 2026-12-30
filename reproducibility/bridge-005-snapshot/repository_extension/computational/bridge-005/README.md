# Bridge 005 reproducibility

Baseline: cd07b70fe9b2e497d9a6f68236f9da747b314c11. Python 3.11+ with NumPy and SciPy. Executed here with NumPy 2.3.5 and SciPy 1.17.0. The unchanged Bridge 003 geometry modules are dependencies; no new geometry or source field is inserted into the zero-source action. See the [proof](../../docs/gr-sm/bridge-005-electronic-source.md).

From the repository root run in a disposable copy, or supply fresh output paths:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 computational/bridge-005/electronic_certificate.py --numerical --output /tmp/electronic_results.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 computational/bridge-005/flux_certificate.py --output /tmp/flux_results.json
```

The electronic script performs 64 exact integer/rational assertions. It independently enumerates all 12,870 half-filled bitstrings in the one-orbit, two-cell gauge-fixed model, compares exact magnetization coefficients to the local V4 character formula, and checks invariant CAR and Ward commutators. The optional numerical part diagonalizes five spin blocks of that full 3,270-dimensional physical benchmark; four blocks follow by spin flip. The floating-point results are diagnostics and no full 600-cell many-body eigensolver was run.

The flux script reconstructs all five graph families, checks the twisted Gauss kernel and lift girth, enumerates shortest cycles at a specified edge and computes exact affine V4 holonomy image sizes. It independently verifies the determinant coefficient on direct signed-Fock spinful rings of length four and six and evaluates the large-system binomial coefficient ratios without constructing the many-body basis. The exact fraction output includes the five signs. The recorded outputs describe the leading high-temperature coefficient only. No new Lean check was performed.

The prior cover-girth script was rerun in a fresh directory, with identical output bytes. The archived source files remain unchanged. The Git source hashes and certificate hashes are in provenance.json.
