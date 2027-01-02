# MID-001F deterministic finite certificate

From the repository root, install pinned packages with `python -m pip install -r reproducibility/mid-001f/requirements.txt`, then run:

```sh
python reproducibility/mid-001f/replay.py | cmp - reproducibility/mid-001f/results.json
sha256sum -c research/MID/001F/SHA256SUMS
```

The replay imports the actual MID-C and MID-D exact integer chamber, flag and rational interval arithmetic. It checks signed dihedral generator images of directed links, colors and orientation and constructs the joint (++ ) Clifford quotient directly. The two numerical solvers propose a signed sparse factor and a Rayleigh vector. Their outputs are rounded and independently checked with exact small-integer binary64 products under an explicitly verified 2^53 guard, rational rounding margins and arbitrary-precision Python integer row sums and Rayleigh scalars. The reported output stores invariant certified thresholds and bounds, not platform-sensitive factor entries or residual magnitudes. A certificate failure raises an assertion; no numerical eigenvalue gap is used as proof. The tested resolutions are finite only. The full all-resolution geometry and rank/coherence arguments are analytical.
