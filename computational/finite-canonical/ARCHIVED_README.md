# TFT finite canonical model, research specification v1
December 30, 2026. This package supersedes the neutral-electric counting and ordinary Potts transformation in the preceding finite-model package **for the archived projectivity-twisted residual gauge model**. The previous untwisted model remains a separate mathematical benchmark.

## Contents
- TFT_Finite_Canonical_Equations.tex: 36 numbered equations, explicit hypotheses, mathematical proofs, status and provenance. PDF if compilation succeeded.
- equation_register.csv: 36 local FM identifiers; original CAL/UFT identifiers are not renumbered.
- geometry_base.py and twisted_certificate.py: reconstruct five finite complexes exactly; certify girth, rank, neutral fluxes, singleton charges and 5/6 costs, two-cycle probe and rational thermal bound.
- interaction_certificate.py: exact finite gauge covariance and energy-denominator bookkeeping.
- archived_projected_two_cell.py: unchanged source from the archived gauge-dressed odd-mode package; two-cell numerical comparison, not full-system diagonalization.
- TFT_Finite_Canonical_Draft.lean: compilation candidate for Lean 4.19.0 + Mathlib v4.19.0; not compiled here. It contains only arithmetic and algebraic sublemmas, not full formalization.
- corresponding JSON and logs, hashes.

## Reproduction
Run from this directory:
    python twisted_certificate.py
    python interaction_certificate.py
    OPENBLAS_NUM_THREADS=1 python archived_projected_two_cell.py
The first two require standard-library Python 3.10+. The last requires NumPy and SciPy. It was rerun successfully in this environment. The fixed-spin benchmark is explicitly chosen; the full archived spin connection was not recovered. No global interacting eigensolve has been attempted on the 9,570-site model.

For the Lean draft use the user's matching Mathlib project:
    lake env lean /absolute/path/TFT_Finite_Canonical_Draft.lean

For LaTeX, use pdflatex twice or tectonic with the necessary packages. Exact graph and rational certificates do not depend on TeX or Lean.

## Main findings
The twisted coboundary is injective (rank 2N) on each tested connected complex. The neutral dimension is 4^N; girth five plus the single fixed nonzero character on every pentagon gives neutral gap 5*kappa and multiplicity C5. At repeated seams, 14 site–character pairs on the largest chain require six instead of five edges; exact six-edge flux witnesses and all rooted pentagon checks establish minimality. These are site-character pairs, not distinct measured particle species. With matter included, the half-filled zero-hopping gap above the whole degenerate ground band is min(U,kappa), not 5*kappa. The proof uses local nontrivial character states to compensate a single occupied link.

An explicit finite unitary flag transporter and centered matter-electric Hamiltonian give a gauge-covariant hopping benchmark; eliminating a single virtual hop in the neutral atomic ground space gives denominators U and U+kappa. The Feshbach error bound is finite and conditional. The global Weyl bound isolates the continued ground band for very small hopping; it does not bound splitting inside that band. Physical identification and original spin transport are open.

Source CAL packages: TFT_CAL_Gauge_Dressed_Odd_Modes_Reproducibility.zip and TFT_CAL_Geometry_Selection_and_Schur_Reproducibility.zip; original TFT proof collection and CAL.465–486 atomic weight baseline. See manuscript for source scope.
