# Reproduction

**Historical numerical output:** The precision defect in this archived script is reproduced and corrected in [BRIDGE-009–013](../bridge-009-013/). The old numerical values do not constitute the current benchmark; consult the [correction ledger](../../docs/gr-sm/bridge-009-013-numerical-corrections.csv). The untouched script is retained for provenance.

From repository root run:

```sh
python computational/bridge-008/holonomy_axes.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python computational/bridge-008/loop_response.py
```

Exact geometry uses original Bridge 003 Python helpers; the first script verifies orthogonality in Z[phi]. The numerical calculation requires NumPy and SciPy; use a machine with sufficient memory for sparse matrices of dimension 856,945. The JSON contains Ritz residuals, CG residuals, symmetry defects, response spectra and magnetization sector scan. Floating-point output is not interval-certified, and independently reproducible residuals do not certify global ground-state ordering.
