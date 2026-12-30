# COSMO-027 — phase space and edge-source pullback

From repository root:
python -m pip install -r computational/physical-continuum/requirements.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python computational/cosmo-027/check_phase_space.py --output /tmp/phase-space.json
lean formal/lean-4.19/cosmo-027/PhaseSpace.lean

The script symbolically checks the axial midpoint shared-edge chart, residual, gauge image and leading Ward coefficient from COSMO-025/026. It then uses **definitions only** from the preserved archived four-flag gauge-fixed two-cell comparison to construct the half-filled projected amplitude and target spin-frame sources, numerical susceptibility and inverse-cubic inertia. Its direct spin-frame contact cancels the static susceptibility, even though inertia is positive. The amplitude stiffness is negative for the chosen point; its length dependence has not been derived. The archive remains a four-flag model, not a full 48-mode FM.18 or a computed gravitational sector. Lean 4.19.0 Std verifies 17 algebraic/finite enumeration statements, not the response solver or dynamical geometry.
