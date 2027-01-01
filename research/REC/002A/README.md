# TFT-REC-002A — Original switch and spatial intertwining obstruction

Base: merged Phase I main at 2441d73e880b4906ec50be23cc2e5c8bec342db0. Scope: the archived fixed seven-label four-regular configuration sector. The original move is not a refinement by itself.

- [Derivation, LaTeX](../../../manuscripts/refinement/TFT_REC_002A_Switch_Obstruction.tex) · [PDF](../../../manuscripts/refinement/TFT_REC_002A_Switch_Obstruction.pdf)
- [New equation register](../../../registers/rec/equation-register.csv)
- [Ordered obligation register](dependency-register.csv)
- [Source provenance](source-map.csv)
- [Exact replay](../../../reproducibility/rec-002a/replay.py) and [results](../../../reproducibility/rec-002a/results.json)
- [Lean 4.19 source](../../../formal/lean-4.19/rec-002a/Switch.lean)

The archived switch (2256–2258) preserves degrees, graph reachability and graph cycle rank. The new local triangle-change formula yields a cross-orbit witness with cubic trace mismatch 742 versus 748. Any isometry between these fixed-size unweighted spatial Laplacians has operator-norm defect at least 2(1−cos(2π/7)) > 0. This is analytically established; the replay checks the exact combinatorics, not the abstract norm inequality. The Lean file checks the general reachability relation, scalar identities and closed finite witness; formal status remains pending until pinned CI succeeds. The physical gauge–fermion Hamiltonian is NOT identified with this Laplacian.

Next: REC-002B requires genuine tetrahedral geometric realizations and the original quaternion/projectivity transport on both sides of a move, or an obstruction to that realization. The configuration switch alone has no rule for assigning new geometric spin transporters.
