# TFT-SLR — Spectral–Legendre Reconstruction (31 December 2026)

This snapshot consolidates the archived TFT-SLR research manuscript, equation registries, existing numerical outputs, and reproducibility code. These files preserve their original bytes. No new research calculations were performed for this repository upload.

## Manuscript
- [Consolidated manuscript (PDF)](../../../manuscripts/spectral-universality/tft-slr-2026-12-31/TFT_SLR_Consolidated.pdf)
- [Editable LaTeX source](../../../manuscripts/spectral-universality/tft-slr-2026-12-31/TFT_SLR_Consolidated.tex)
- [Manuscript ZIP (PDF and LaTeX)](../../../manuscripts/spectral-universality/tft-slr-2026-12-31/TFT_SLR_Manuscript.zip)

The PDF is a consolidated *research record*, not a claim to have proven all open continuum or physical-identification steps. The original 262 registry entries are historical metadata; later SLR stages are reconstructed from retained materials. Exact finite identities, conditional mathematical statements, finite-volume numerics, and open targets must remain distinguished.

## Equation registries
- `TFT_Spectral_Legendre_Equation_Registry.csv`: original registry.
- `TFT_Spectral_Legendre_Equation_Registry_Extended.csv`: extended 262-entry registry.

These are preserved separately, rather than rewriting the project's canonical equation identifier registry. Check semantic duplicates before cross-project import.

## Reproducibility material
The original standalone scripts, existing CSV result files, and `tft_solver.py` are under `computational/tft-slr-2026-12-31/`. The scripts are archival inputs and may depend on NumPy, SciPy, and Numba.

The earlier independent four-site benchmark reported full physical dimension 13,080, momentum-sector dimensions (3298, 3248, 3286, 3248), and ground-state energy -40.31819126721214 at rho=9. The six-site **basis dimension only** was independently reported as 2,706,928, split into (451352, 450978, 451302, 451016, 451302, 450978). No completed six-site ground-state or response result is included.

Representative commands (not rerun for this upload):

```bash
python TFT_SLR_608.py --N 4 --rho 9 --benchmark --steps 40
python TFT_SLR_608.py --N 6 --basis-only
```

Numerical agreement does not certify thermodynamic convergence, relativistic locality, a Standard Model/GR identification, or an independent determination of a physical constant.

## Provenance
Source: consolidated TFT-SLR conversation artifacts dated 31 December 2026. Git object hashes were compared with independently calculated hashes of the original archive bytes before this commit. The manuscript ZIP passed its stored CRC/integrity test. No original repository files were removed or overwritten.