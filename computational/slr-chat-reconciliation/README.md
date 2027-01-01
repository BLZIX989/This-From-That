# SLR chat reconciliation — replay

The original replay below predates the [SLR registry](../../registers/slr/), [Lean replay](../../formal/logs/slr.log) and [611 inverse-moment comparison](../../reproducibility/slr-611/). Those additions have separate checks.

Run from this directory:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 replay.py > results.json
```

Dependencies used: Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0. See [results.json](results.json) for full-precision values and ground-state and projected-linear-solve residuals. The exact symbolic assertions verify the two elementary filter inequalities and the reference two-pole Taylor series; finite rational data demonstrate the counterexample. Numerical checks use sparse eigensolvers (tolerance 1e-10 to 1e-11) and projected conjugate gradients (relative tolerance 1e-11). Numerical results are not rigorous interval bounds. Reference quantities are dimensionless. Spin-two uses J=1 for Hamiltonian diagonalization and rescales to J=N for physical moments; composite uses positive graph Laplacian L=D-A, kinetic K=-2L and distinguishable particles. The ground-state numerical residual does not certify a continuum limit. New inverse moments are for the twisted spin-two comparator only. 

Upstream SLR-609 aggregation was replayed without changing the checked-in input or output files using:

```sh
cd reproducibility
python3 TFT_SLR_609.py TFT_SLR_608_results.csv TFT_SLR_608_N6.csv --out /tmp/replay609 --no-plot
```

The generated summary and fit tables matched the saved CSVs exactly at the parsed-row level: 15 data rows and zero fit rows. No SLR-608 ground-state recomputation was attempted. See [reconciliation and derivations](../../docs/spectral-legendre/reconciliation-2026-12-31.md). No new Lean proof or full-repository validation is claimed.

After PR #48 merged, the latest SLR-609 script was replayed with the additional N=2 input and the existing N=4/N=6 inputs. All 21 summary rows and all 20 exploratory fit rows matched the newer `reproducibility/slr-610/results/` CSV files exactly. See SLR-610 for the N=2 degeneracy caveat and the distinction between unscaled and scaled energy windows.
