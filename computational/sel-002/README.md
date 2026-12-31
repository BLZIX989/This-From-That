# TFT-SEL-002 — Exact 600-cell holonomy census

December 30, 2026 — Keith Blaze, This From That.

## Recorded results

Independent exact arithmetic reconstruction reported in the research conversation: 120 vertices, 600 tetrahedra, 3600 flag-lift vertices, 7200 bonds. No simple cycles of lengths 3–9. At length 10: 45360 unoriented simple cycles, 23760 identity rotations, 21600 half-turns, zero other rotations.

SEL.008: girth = first nontrivial holonomy length = 10.
SEL.009: nontrivial fraction = 21600/45360 = 10/21.
SEL.010: W_10 = sum_C (3 - tr R_C) = 86400.
SEL.011: for spin 2, normalized trace moment difference (twisted minus flat) vanishes at orders 1–9 and equals -10! * 2^10 * 86400 * J^10 = -321052999680000 J^10 at order 10.
SEL.012: complete spectra differ.
SEL.013: W_10 / |E| = 12.

## Mathematical scope

For a finite simple graph, J>0, positive spin s, and SO(3) exchange transport, at the girth L the normalized trace moment difference is -J^L L! [s(s+1)/3]^L times the sum of 3-tr R_C over unoriented simple L-cycles, for the Hamiltonian convention H=J sum S_i^T R_ij S_j. Forest-supported words are gauge equivalent to flat words. A cyclic word at this order uses each cycle edge once; normalized on-site traces of two spin operators are s(s+1)/3 times the Kronecker delta. The L! orderings therefore give the stated coefficient. This argument concerns the complete spectrum, not necessarily the ground energy or susceptibility.

## Provenance and limitations

Geometry definitions: ../bridge-003/geometry_base.py and ../bridge-003/twisted_certificate.py. Archived witness certificate: ../bridge-008/holonomy_axes.py. The preceding conversation reported an independent BigInt reconstruction and cycle census, not a rerun of the archived witness code. User-reported checks: three-site ring ground energies -21 and approximately -26.658; four-site -36 and approximately -34.447; first differing moment differences -192 and -1536; archived witness script 10813 exact assertions and orthogonal witness axes. These are reported checks, not new CI results.

The displacement bound is not featured because of its weak quantitative utility. No ground-state difference, susceptibility difference, continuum persistence, Lean kernel verification, or academic novelty is asserted. The next investigation SEL-003 requires a fixed enlargement family with seam-compatible transport; enlargement is not continuum refinement.
