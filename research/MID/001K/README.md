# TFT–MID–001K — Eight-region localization and coordinate-source infrared weight

**2 January 2027.** Unchanged CAL.524 radial-affine regular 16-cell standard reference (one standard flag copy, not FM.18 interacting physics). MID-J's final-head scoped, aggregate and execution push checks all passed. New work:

- **Exact sign boundaries:** 48,992 signed 64-dimensional tangent ring matrices over 32 support/sign-boundary strata, including limiting zero coordinates in larger supports. The maximal accepted leaf upper is 275349/80000, below the target 34419/10000 and the recurrent Bloch lower edge 34421/10000. Combined with MID-J's balanced separator this gives eight labeled spatial regions.
- **Explicit finite mesh:** δ=1/10240000, γ=1/40000, m₀=28,800,000,000, sufficient but extremely conservative. The actual finite ring comparison has error ≤400/m; a sine-envelope Bloch patch of side 900 yields explicit lower edge. No crossover prediction.
- **All-mesh soft count:** the 16th one-standard-copy (fourth reduced) energy at quadratic reference scaling is at most 120795955200000000 · 2^(−floor(m/24637440000)). Thus four reduced levels collapse including multiplicities, independent of ground rank, with quantitative trial-projector leakage. If ground rank stays below 16 on an unbounded subsequence the reference first strictly positive gap collapses there.
- **Linear-coordinate soft mass:** every fixed real unit linear coordinate source has asymptotic positive weight at arbitrarily small strictly positive energy along any unbounded rank-four subsequence: lower floor δ/(8(1+δ²)) = 1280000/104857600000001. At every rank the corresponding lower bound including the ground atom holds. This is not a claim that all the spectral weight is soft.
- **Finite positive-window lower witnesses:** [1/10,3] ≥1/30 for m=1–8; [1/2,3] ≥1/2000 for m=2–8, trivial zero bound for m=1. Exact residuals, integer overlaps and inherited certified ground-edge brackets; no finite extrapolation.

- **Complete finite cluster rank:** exactly 16 in one standard copy (four reduced) at cutoff 1/2 for m=1–7, including multiplicities, via strict signed-factor certificates. The [1/2,3] witnesses for m=2–7 lie strictly outside that cluster. Mesh 8 has a source witness but no complete rank certificate in this record.

## Deliverables
- [LaTeX proof](../../../manuscripts/refinement/TFT_MID_001K_Eight_Region_Soft_Clusters.tex) and [PDF](../../../manuscripts/refinement/TFT_MID_001K_Eight_Region_Soft_Clusters.pdf).
- [Exact boundary replay](../../../reproducibility/mid-001k/boundaries.py), [results](../../../reproducibility/mid-001k/boundaries-results.json); [constants](../../../reproducibility/mid-001k/constants-results.json); [finite source verifier](../../../reproducibility/mid-001k/windows.py), [pinned lower bounds](../../../reproducibility/mid-001k/windows-results.json).
- [Complete finite rank replay](../../../reproducibility/mid-001k/cluster_rank.py), [pinned rank results](../../../reproducibility/mid-001k/cluster-rank-results.json).
- [Lean 4.19 companion](../../../formal/lean-4.19/mid-001k/SoftClusters.lean), [verification](verification-result.json), [16 kernel-verified axiom reports](lean-axioms.log).
- [Equation register](../../../registers/mid/001k-equation-register.csv), [dependencies](dependency-register.csv).

## What remains open
The complete soft-cluster upper rank and common-space projector convergence, eventual ground rank, strictly positive continuum source window and actual interacting source dictionary/physical clock. The next phase MID–001L should prove or disprove exactly one Kramers doublet per localization region after physically normalized scaling (no arbitrary removal of physical modes), sharpen the tangent spectral edge and bound all remaining modes. No Millennium problem, physical mass gap or GCI milestone is claimed. All analytical results are conditional on the unchanged reference-family hypotheses; Lean formalizes scalar/quantified kernels, not the full geometric/operator theorem.
