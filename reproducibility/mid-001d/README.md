# MID–001D finite replay

Run from the repository root using Python 3.12 and the pinned requirements:

```sh
python -m pip install -r reproducibility/mid-001d/requirements.txt
python reproducibility/mid-001d/replay.py | cmp - reproducibility/mid-001d/results.json
python reproducibility/mid-001d/symmetry_replay.py | cmp - reproducibility/mid-001d/symmetry-results.json
sha256sum -c research/MID/001D/SHA256SUMS
```

The replay imports only the archived MID-C exact interval, quaternion, lattice and flag routines. It reconstructs the same regular 16-cell radial affine center family in color frames. All 55,296 directed reflection checks, and the orientation parity on 27,648 undirected links among 13,824 terminal cells, use exact integer arithmetic. Exact rational intervals enclose the complex adjacency entries. Sparse solvers propose certificates; verified integer Rayleigh forms and integer factor residual row bounds certify strict endpoints. Complex binary64 matvec and factor products operate on integers with explicitly checked exactness bounds. Final sums use arbitrary-precision Python integers. Certified trivial/sign enclosures and standard lower endpoints are recorded as reduced rationals. No interacting diagonalization or extrapolation is performed. The source geometry and recurrence-limit arguments are analytical, not tested by finite samples.

The additional symmetry replay checks the determinant of all 24 flag permutations, antipodal and conjugation geometry at m=1 through 5, including 57,600 directed antipodal link checks and 3,600 cluster orientation checks. It verifies the finite combinatorial prerequisites of the analytical all-m parity-doublet theorem, not the spectral statement by diagonalization.
