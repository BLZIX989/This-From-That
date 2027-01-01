# Exact replay
From repository root, use Python 3.11 with sympy==1.14.0:
```sh
python -m pip install sympy==1.14.0
python reproducibility/rec-002b/replay.py | cmp - reproducibility/rec-002b/results.json
sha256sum -c research/REC/002B/SHA256SUMS
```
The script imports archived geometry and transport functions and enumerates switches modulo path reversal. See manuscript for the precise fixed-surroundings theorem and scope.
