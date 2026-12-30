# TFT-CAL-001 — The Mathematical Origin of Calibration

This archive is a conditional finite Gaussian selection investigation.
It does not establish actual cosmic probabilities or deduce observed constants.

The checked Lean theorem `TFT.Calibration.calibration_iff` proves the
exact integer threshold for the benchmark, and
`TFT.Calibration.grid_calibration_iff` includes the integer lattice
enumeration. The general odds and sharpness lemmas are also checked.
The analytic passage from real Gaussian integrals to the rational
integer comparison is explained in the manuscript, not claimed as a
formalized QFT theorem.

Reproduce with Lean v4.19.0 (pinned in lean-toolchain), Python 3.11+
and no Mathlib or third-party Python packages:

    lean --version
    lean TFT_Calibration.lean
    python3 TFT_Calibration_Certificate.py

A successful Lean run exits zero and reports only standard foundational
axiom dependencies; the grid identity uses none. The Python run
performs exact rational/integer decisions and separately prints decimal
display values. Full verification logs and results are included.

Compile the manuscript using a LaTeX installation with amsmath,
amsthm, geometry, graphicx, booktabs and hyperref or Tectonic.
