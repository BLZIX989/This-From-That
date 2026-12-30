# COSMO-019–021 — Discrete–continuum voxel checkpoint

**Research checkpoint:** December 30, 2026. Reconciled research snapshot: `2f61ce572a08e004fd93a4da81d368c712693534`. This checkpoint preserves the existing BRIDGE and GRSM obligations; it does not identify the continuous SU(2) voxel regulator with the original residual-V4/electronic action.

## Artifacts and reproducibility

- [Compiled manuscript](../../manuscripts/gravity-cosmology/TFT_COSMO_019_021_Discrete_Continuum.pdf)
- [Editable LaTeX source](../../sources/latex/gravity-cosmology/TFT_COSMO_019_021_Discrete_Continuum.tex) and [figure](../../sources/latex/gravity-cosmology/figures/bulk_and_scaling.pdf)
- [Complete reproducibility package](../../reproducibility/gravity-cosmology/TFT_COSMO_019_021_Reproducibility.zip): calculations, exact rational results, numerical diagnostics, CSV inventories and provenance, original supplied COSMO notes, and verification logs.
- [Claim crosswalk](claim_crosswalk.csv), [CV.01–13 claim/equation register](equation_register.csv), and [dependency/acceptance plan](target_program.csv).

Extract the ZIP into a disposable directory, verify its `SHA256SUMS`, install the pinned Python requirements and run `bash run_all.sh`. For the manuscript, run `latexmk -pdf TFT_COSMO_019_021_Discrete_Continuum.tex` in the extracted directory or in the gravity-cosmology LaTeX source directory. The figure is included at its expected relative path. The original artifact bytes are retained.

## Results and scope

| Investigation | Result | Evidence |
| --- | --- | --- |
| COSMO-019 | Three missing inverse spectral moments and complete canonical fourth-order cube coefficients | Exact rational calculation, no spin cutoff at this insertion order |
| COSMO-019 correction | Unsubtracted E_g second-order shift is −57/35, not −23/15 | Exact, with removed-energy spectral weight check |
| COSMO-020 | 158 embedded connected triples, 19 diagonal and 31 ordered off-diagonal classes; bulk fourth-order stencil | Exact rational cluster arithmetic; all 121 two-voxel matrix elements independently agree |
| COSMO-020 | Fourth-order bulk zero-momentum coefficient −12097402853/3972969000 and long-wavelength stiffness 2441857/8334900 | Exact coefficients, uniform form comparison only for the truncated bulk operator |
| COSMO-020 | Open boxes through 8³ voxels (1,728 plaquette states) | Floating-point eigenvalues of the fourth-order effective operator, not nonperturbative gap certificates |
| COSMO-021 | Coordinate length/area/volume metric tangent map rank 3; augmented squared-diagonal probe Jacobian determinant 8 | Exact kinematic calculation, not dynamical geometry |

The next target is **COSMO-022 — Volume-uniform quantum spectral stability**: control connected all-order contributions and the full physical excited complement, followed by joint volume/refinement normalization, continuum state reconstruction, and physical source identification. An all-order Yang–Mills mass gap, gravitational tensor dynamics, and the original-action-to-voxel matching remain open. No fresh Lean kernel verification is claimed. All original BRIDGE/GRSM identifiers remain intact.
