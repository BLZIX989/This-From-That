# TFT–REC–002L — Mixed-Path Energy-Current Ground-State Coercivity

Based on the actual REC-K merge 72d9b59a7aa300f9eac1cdfbb192d320c5702bcc into the REC-J integration branch. REC-K scoped remote verification 53152453283 passed. FM.18 remains unchanged.

The exact mixed-path current commutators recover the constituent hopping terms: [J_p,T_yz]=iα T_xy, [J_p,T_xy]=−iα T_yz, α=a²/(4ℏ). The fixed diagnostic companion B_p=T_yz/2−T_xy/6 gives Σ_p[J_p,B_p]=iα T by the exact two/six incidence multiplicities. The companion norm is ≤8√10 and the path current norm ≤12a²/ℏ.

Using the normalized trace over the true physical ground space, the ground-block commutator cancels by cyclicity. REC-G's intensive kinetic lower bound therefore implies W_J≥w*=a²c²/(122880ℏ²)>0 for the per-cell total positive-energy mixed-path current measure. A pure ground vector with at least this weight exists at every size; if the ground state is unique the same result holds for it. A uniform bound for every vector in a degenerate ground space is not proved. Uniform second moments give positive weight in (0,R*], not yet [δ,R*] with δ>0.

The first-moment target Q_m and the companion inverse-energy moment Ξ_m satisfy Q_m Ξ_m≥(α c/(2|a|))². Thus Q_m is positive at each finite size in the trace, and a uniform upper bound on Ξ_m would imply the requested positive liminf. No such inverse-moment bound is assumed. If Q_m→0 along a subsequence, at least w* positive-energy spectral weight accumulates below every fixed positive threshold, and Ξ_m diverges. Conversely a positive liminf for Q_m implies finite-window survival and a positive shift-invariant energy residual. The collapse alternative cannot be identified with a physical massless propagating field.

The uniform first-moment lower bound, physical source/area/time normalization, nonzero macroscopic transport coefficient, finite causal propagation law and sector identification remain open. Exact local ground-state energy-current spectral survival is distinct from the earlier polarized-trial-state norm result and does not establish physical transport.

[Manuscript](../../../manuscripts/refinement/TFT_REC_002L_Mixed_Path_Coercivity.tex) · [Equation register](../../../registers/rec/002l-equation-register.csv) · [Exact replay](../../../reproducibility/rec-002l/replay.py) · [Lean](../../../formal/lean-4.19/rec-002l/Coercivity.lean) · [Verification](verification-result.json)
