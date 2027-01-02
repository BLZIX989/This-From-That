# MID–001E deterministic spectral certificate

With Python 3.12 and the pinned NumPy/SciPy versions, run from the repository root:

```sh
python -m pip install -r reproducibility/mid-001e/requirements.txt
python reproducibility/mid-001e/replay.py | cmp - reproducibility/mid-001e/results.json
sha256sum -c research/MID/001E/SHA256SUMS
```

The full combined replay passed locally with the final code. The template algorithm enumerates clipped anchors, chain permutations, both opposite-edge ring stars and all admissible reflected parents using exact integer keys. It covers 123 trivial template pairs, all 15 nonempty free-coordinate support simplices and both tangent orientation signs. It checks a separating normal for every primitive edge direction to support the uniform analytic interpolation remainder. The resulting 360,286 signed trivial ring matrix upper endpoints are verified at denominator-64 grid nodes by integer component inequalities and exact integer complex factor residuals. The standard Bloch lower endpoint is certified from an independent 24-terminal-cell periodic quotient with 48 edge orbits and a verified integer Rayleigh quotient. The standard local axis test certifies 56 signed ring matrices, followed by 2,600 signed standard ring matrices covering all four nonalternating coordinate-edge families. Solver extrema and Cholesky factors are proposals; the exact arithmetic checks prove only the stated inequalities, not numerical eigenvalue estimates.

The replay imports archived MID-C exact interval, flag and projectivity routines. Parameter interpolation, recurrence, global ring majorization, spatial cutoff estimates and ground-projector rank quantization are analytical proofs in the manuscript. This is not an interacting ground-state calculation, numerical wavepacket, or physical causal dispersion.
