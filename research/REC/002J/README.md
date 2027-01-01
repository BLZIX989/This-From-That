# TFT–REC–002J — Collective Normalization and Emergent Physical Transport

Stacked on REC–002I commit fa1d291f62befa48428f64af1b6e0bc12b99ddb0, scoped remote run 53149719367 successful. FM.18 remains unchanged.

The exact spectral current identity is μ_{dot A,dot B}(S)=ℏ⁻²∫_S E² dμ_{A,B}. REC-G/H therefore yield positive intensive window survival for the local number-current divergence, and neighboring cross spectral weight for the corresponding divergences. Neither identifies an energy current or macroscopic propagation.

For REC-I's symmetric local energy allocation, use the counting-normalized smooth source A_f=N⁻¹/²Σ_x f_x e_x and gradient-smeared current I_f=(i/ℏ)[H,A_f]. A zero-row-sum finite-range real first-moment matrix gives M₁(A_f)≤C₁h². Local support and double-commutator norms give M₁(I_f)=ℏ⁻²M₃(A_f)≤C₃h². Spectral Cauchy–Schwarz then gives total positive-energy current spectral weight at most √(C₁C₃) h²/ℏ. This is a state-ground spectral obstruction for the specified counting-normalized gradient current, not a bound on all currents or a physical energy density.

For preparation variance σ²=||F_{A_f}||²>0, the normalized positive-energy tail above η is bounded by C₁h²/(ησ²). Nonzero limiting normalized tail requires σ²=O(h²) along the responding subsequence; this is necessary, not sufficient. Scaling I_f by z_m with z_m h_m→0 still gives vanishing total unnormalized spectral weight. Normalizing the excitation vector to unit norm does not establish physical source strength. Exact toy measures demonstrate that identical variance scaling and upper moment bounds allow different normalized tails; these are not computed TFT spectra.

No intensive lower bound for actual local energy current, variance asymptotics, absolute source normalization, nonzero propagating pole or common causal tensor is derived. Next: ground-state energy-current spectral lower bounds for a specified physically motivated probe, its source normalization, and dispersion or an obstruction. No fitted scale.

[Manuscript](../../../manuscripts/refinement/TFT_REC_002J_Collective_Normalization.tex) · [Equation register](../../../registers/rec/002j-equation-register.csv) · [Exact replay](../../../reproducibility/rec-002j/replay.py) · [Lean](../../../formal/lean-4.19/rec-002j/Normalization.lean) · [Verification](verification-result.json)
