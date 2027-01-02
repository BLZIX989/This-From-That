# MID–001I — conditional uniform spectral barrier and expanded finite certificates

The actual CAL.524 reduced standard-copy matrix and MID-H entry enclosures are unchanged. Signed-factor scale is increased to 4,000,000 with exact integer product checks. The m=6 normalized lower endpoint rises from 0.0576 to 0.23580, and positive intervals hold at m=7 (21,952 dimensions) and m=8 (32,768 dimensions). The upper endpoint of the new m=6 interval can be intersected with MID-H's earlier 0.3312 bound. The full family remains open.

For a threshold-shifted block M=[[A,B],[B*,C]], independently bound C between γI and ΓI with γ>0. For approximate Z=C^-1 B*, residual R=B*-CZ, the exact Schur complement is enclosed between A−U−R*R/γ and A−U−R*R/Γ, U=BZ+Z*B*−Z*CZ. Inertia of these small blocks bounds full strictly-negative inertia. If on every sufficiently fine mesh this check proves at most one negative direction for M=m²(ℓ_m I−B_m)−gI, with validated ℓ_m≤β1,m, then m²(β1,m−β2,m)≥g. This is a precise acceptance theorem, not proof of the required splittings or bounds.

Norm-resolvent transfer also requires stable ground rank: even norm convergence can collapse the finite first gap if the limit kernel expands.

- [Exact pinned results](../../../reproducibility/mid-001i/results.json), [replay](../../../reproducibility/mid-001i/replay.py)
- [New equation register](../../../registers/mid/001i-equation-register.csv), [dependencies](dependency-register.csv)
- [Integrated analytical proof](../../../manuscripts/execution/TFT_FRONTIER_002_Three_Track_Expansion.tex)

Next: actual all-mesh complement control with physically normalized error, or a rigorous collapsing-gap sequence. Do not promote finite rank four at m=1,…,8 to eventual rank or the physical Yang–Mills mass gap.
