# FRONTIER–002 exact rational kernels

This dense verifier extends EXEC–001A. It accepts rational real blocks (complex Hermitian input may be realified, with multiplicities doubled); exact inertia uses pivoted congruence including a shear to handle zero diagonals with nonzero off-diagonal entries. The two-sided Schur computation checks both complement bounds with EXEC–001A PSD witnesses before using any residual enclosure. The singular variational reduction validates full independent range/kernel bases, orthogonality, exact solve and compatibility.

Run `python -m unittest discover -s computational/frontier-kernels -v` and `python computational/frontier-kernels/replay.py | cmp - computational/frontier-kernels/results.json` from the repo root. 343 diagnostic integer 2×2 cases and six tests cover exact inertia, Schur residuals, positivity, null-direction rejection and full-basis validation. These are synthetic certificate benchmarks, not TFT spectra. The actual CAL.524 finite matrices use separate sparse signed factors.

See [analytical derivations](../../manuscripts/execution/TFT_FRONTIER_002_Three_Track_Expansion.tex).
