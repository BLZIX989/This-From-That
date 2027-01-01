# Exact replay
From repository root, with Python 3.11:
```sh
python -m pip install sympy==1.14.0
python reproducibility/rec-002d/replay.py | cmp - reproducibility/rec-002d/results.json
sha256sum -c research/REC/002D/SHA256SUMS
```
Uses archived BRIDGE–003 geometry/projectivity and BRIDGE–008 exact quaternion arithmetic. Gram entries and coefficient determinants, closed face pairings, all external flag links, all internal triangle holonomies, and local integer characteristic polynomial are checked. The irregular circumcenter spin extension is only a conditional diagnostic.
