# This From That — Constructive exchange and singlet selection
Extension of FM.34 (EX.01–EX.14), December 30, 2026.

This is a finite, identity-spin-transporter, fixed-half-filling benchmark. It
does not assume an infinite-size or continuum limit. U and κ are positive.
The exchange coefficient is derived, rather than fitted. The large graph is
constructed from exact golden-ratio coordinates and transported flags.

## Contents
- PDF and LaTeX: analytical derivation, local spectra, finite singlet theorem,
  energy enclosure, one-flip diagnostics and conditional perturbative transfer.
- geometry_base.py, twisted_certificate.py: geometry and projectivity routines.
- exchange_certificate.py: exact integer signed-Fock and projector tests,
  character-resolved cluster multiplicities, graph and seam certificates.
- one_flip_numerics.py: floating-point sparse Ritz estimates; not a singlet gap.
- JSON and logs: actual runs.
- TFT_Constructive_Exchange_Draft.lean: uncompiled algebraic draft only.
  No claim that the full proof is Lean-verified.
- SHA256SUMS: file integrity.

## Reproduce
From this directory with Python 3, NumPy and SciPy installed:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python exchange_certificate.py
    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python one_flip_numerics.py

The numerical diagnostic may take longer on other machines.
To compile the PDF with a standard TeX Live installation:

    pdflatex -interaction=nonstopmode -halt-on-error TFT_Constructive_Exchange.tex
    pdflatex -interaction=nonstopmode -halt-on-error TFT_Constructive_Exchange.tex

To try the algebraic draft in an existing Lean 4.19.0 / Mathlib v4.19.0 project:
copy the .lean file into the project and run
`lake env lean TFT_Constructive_Exchange_Draft.lean`.
The compiler was unavailable when this package was generated.

## Scope
The global uniqueness theorem is analytical; the graph property certificates
are exact finite computations. No numerical diagonalization of the full
57,420-collective-spin Hamiltonian was performed. No uniform gap, actual
large-system gap magnitude, particle identity, or gravity correspondence is
established. The transfer to the electronic Hamiltonian is only for sufficiently
small nonzero hopping at each fixed size. The original physical spin transporter
is not included in this benchmark.
