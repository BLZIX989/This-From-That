# TFT–REC–002I — Microscopic Scale Reconstruction and Energy Transport

Stacked on REC–002H at 52a17db9ccdab63cdb068d3c5264319f8e559f13. Its scoped remote run 53148550097 succeeded. The original FM.18 action is unchanged.

REC.002G.15–17 already bounds smooth counting-normalized density first moments by 48|a_m| C_g² h_m² Lip(f)². New: spectral Cauchy–Schwarz and the exact retarded representation bound two-point smooth response by 96 t |a_m| C_g² h_m² Lip(f)Lip(g)/ℏ². Even inverse-mesh hopping cannot prevent freezing for these probes at fixed time. The necessary inverse-square condition does not imply a physical scaling law.

New: assign each Hubbard term to its site and split link energies symmetrically. The exact microscopic energy continuity current is J_xy=(i/ℏ)[e_x,e_y], antisymmetric and supported within graph distance two. Its norm is bounded by 2A_m(2D_m+A_m)/ℏ, D_m=12U_m+2κ_m and A_m=96|a_m|. The normalized average energy of a smooth sample has state-independent finite-time variation at most 32 C_g Lip(f)|t| h_m A_m(2D_m+A_m)/ℏ. This does not determine the physical energy density, prove a nonzero current expectation, or identify transport.

New: under a tested common multiplicative scale s_m, the REC-F periodic quadratic benchmark coefficient Q_m=s_m|a|/m² and the stationary flux energy B_m=3s_mκ have invariant ratio |a|/(3κm²). They cannot both converge to positive finite limits. Common clock conversion is equivalent to common energy scaling for a fixed Hamiltonian. This comparison is restricted to specified REC-F benchmark sectors; it does not assert that either sector is a physical particle.

Analytical operator derivations and scoped formal scalar checks are distinct from numerical many-body propagation. No collective operator normalization, physical clock, transport coefficient, relativistic dispersion or universal causal tensor is obtained. The next obligation is independent collective normalization and positive, intensive energy-current spectral response rather than a fitted clock.

[Manuscript](../../../manuscripts/refinement/TFT_REC_002I_Scale_Reconstruction.tex) · [Equation registry](../../../registers/rec/002i-equation-register.csv) · [Exact replay](../../../reproducibility/rec-002i/replay.py) · [Lean source](../../../formal/lean-4.19/rec-002i/Scale.lean) · [Verification record](verification-result.json)
