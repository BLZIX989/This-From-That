# REC-002A exact replay
Python standard library only. Run at repository root:
    python reproducibility/rec-002a/replay.py | cmp - reproducibility/rec-002a/results.json

Checks all 465 archived four-regular graphs and 17,640 directed switch channels, including inverses, degree, connected-component preservation, triangle variation and the exact witness. No floating-point, external libraries or continuum assumptions. See the analytical manuscript for the unitary operator obstruction.
