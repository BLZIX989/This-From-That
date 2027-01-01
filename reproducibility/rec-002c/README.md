# REC–002C exact replay
Run from repository root with Python 3.11 (stdlib only):
```sh
python reproducibility/rec-002c/replay.py | cmp - reproducibility/rec-002c/results.json
sha256sum -c research/REC/002C/SHA256SUMS
```
Uses original BRIDGE–003 regular geometry and flag functions. Exhausts all four-cell edge-star alternatives, labelings, and shortest central-switch factorizations for minimum-cost labelings; scope and assumptions in manuscript.
