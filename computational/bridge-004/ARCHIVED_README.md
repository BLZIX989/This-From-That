# TFT-BRIDGE-004 — Microscopic Scalar Alignment and Mixed Gauge Response

## Scope
The archive's weighted shared Hermitian Gaussian source and SU(2) triangle are retained. The relative SU(2) probe is a newly specified external source, not the BRIDGE-003 electromagnetic number-current phase. The action `Gamma=-log Z` is dimensionless. There is no claim of a canonical electronic scalar-source derivation or prediction of the physical c_R. No spatial continuum or infinite graph limit is taken.

## Reproduce
Run from this directory using Python 3 with NumPy, SciPy, and SymPy:
```sh
python archived/TFT_CAL_Shared_Transport_Certificate.py
python haar_endpoint_certificate.py
OPENBLAS_NUM_THREADS=1 python triangle_qmc.py
```
The first command reruns the exact archived finite-algebra checks and its original sampling certificate. The second uses only Python's standard library rational arithmetic and analytic Haar moments. It reconstructs the exact interval certificate for the continuous compact group, with equal weights and s=1. The third performs eight scrambled Sobol replicates on the original unequal-weight parameters and the equal-weight benchmark. Numerical replicate SD is not a rigorously bounded quadrature error. The displayed floating endpoints of very narrow intervals can coincide; the exact rational endpoints are authoritative.

For Lean, use Lean 4.19.0 with Mathlib v4.19.0 (revision c44e0c8ee63ca166450922a373c7409c5d26b00b). From the Mathlib checkout (already built):
```sh
lake env lean /absolute/path/to/AlignmentCore.lean
```
The proof file has 14 declarations and an axiom report. No sorry, admit, or custom axioms. Standard Lean axioms: propext, Classical.choice, Quot.sound. Continuous integration, interval code, and identification of physical observables are not kernel-formalized.

To rebuild the manuscript, use a working LaTeX installation:
```sh
pdflatex -interaction=nonstopmode -halt-on-error TFT_BRIDGE_004_Scalar_Alignment.tex
pdflatex -interaction=nonstopmode -halt-on-error TFT_BRIDGE_004_Scalar_Alignment.tex
```

## Evidence hierarchy
| Result | Evidence |
|---|---|
| Gaussian completion, Lagrange identity, anisotropy | archived SymPy and new Lean algebra |
| Finite-volume positive scalar gradient and concavity | derivation, finite-sum Lean counterparts |
| Mixed derivative of a relative SU(2) twist | analytic connected-covariance identity |
| Nonzero negative mixed derivative at symmetric orthogonal endpoint | continuous Haar reduction, exact rational enclosure |
| Nonzero mixed derivative at original aligned point | QMC diagnostic, not exact sign certificate |
| Leading weak-transport coefficient at symmetric endpoint | analytic expansion, kernel-checked rational factor |
| Scalar source in FM.18; physical electromagnetic c_R | open |

The illustrative G and doublet norms used in the archive are inputs, not measured matching results. The Wilson coefficient beta need not be a physical inverse temperature.
