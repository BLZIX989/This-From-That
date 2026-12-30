# COSMO-028 / FD-001B — collective phase space
Run from repository root with pinned requirements in computational/physical-continuum/requirements.txt:
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python computational/cosmo-028/collective_phase.py
lean formal/lean-4.19/cosmo-028/CollectivePhase.lean

Exact two-state canonical chart and mass/stiffness; projected electronic hopping and occupation-imbalance moments, Poisson bracket, restricted mass/stiffness, closure defect, and approximate Lanczos nodes. The script uses definitions from the unchanged archived four-flag two-cell comparison. No geometric length identification or continuum claim.
