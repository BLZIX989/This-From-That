# TFT–MID–001H — exact source coercivity and continuum gap tests

**1 January 2027 · conditional reference-family advance; not physical gap closure**

The unchanged CAL.524 radial-affine regular 16-cell one-standard-copy model has
(K_m=A_m(\beta_m I-B_m)). MID–001F reduces the operator by an exact
four-dimensional Clifford factor. For rank-four ground space we now prove a
sharp coordinate positive-energy source weight of at least 3/16 per unit real
coordinate (3/4 in aggregate). An all-mesh adjacency chord estimate bounds the
first moment by 9 A_m/(32 m²), for any ground rank. Together these yield an
internal gap upper bound 3 A_m/(2 m²) at rank four, and a weight of at least 3/32
in (0, 3 A_m/m²]. A synthetic exact sharpness example also shows why this weight
alone does not exclude its collapse to zero energy.

The independent signed-factor and Rayleigh certificates give strictly positive
normalized internal gap intervals for every tested mesh m=1,...,6. The
normalization A_m=m² is a reference choice, **not a derived physical clock**.
The m=6 enclosure is conservative. No uniform positive limit follows from
finitely many meshes. Eventual rank four is not established.

## Deliverables
- [Manuscript PDF](../../../manuscripts/refinement/TFT_MID_001H_Continuum_Gap_Certificates.pdf) and [LaTeX](../../../manuscripts/refinement/TFT_MID_001H_Continuum_Gap_Certificates.tex), with [table source](../../../manuscripts/refinement/TFT_MID_001H_gap_table.tex).
- [Lean 4 companion](../../../formal/lean-4.19/mid-001h/GapCoherence.lean): 14 scoped algebraic and scalar inequality declarations; no sorry placeholders. Complex operator steps and continuum spectral theorem argument are analytical, not formalized here. The [scoped GitHub Actions run](https://github.com/BLZIX989/This-From-That/actions/runs/53232336798) passed Lean 4.19 compilation and all 14 axiom reports; the exact m=1–6 replay passed independently. See [archived reports](lean-axioms.log).
- [Exact sharpness replay](../../../reproducibility/mid-001h/coherence_replay.py) and [matrix certificates](../../../reproducibility/mid-001h/gap_replay.py); [exact gap intervals](../../../reproducibility/mid-001h/gap-results.json).
- [Equation register](../../../registers/mid/001h-equation-register.csv), [dependency register](dependency-register.csv), [source map](source-map.csv) and [verification status](verification-result.json).

## Next acceptance gates
1. All-mesh reduced spectral simplicity and a proof or disproof of
   liminf m²(β₁−β₂)>0. Do not fit a positive intercept and declare closure.
2. Construct common physical clock and the actual interacting FM.18 source
   dictionary on the complete physical complement; REC–N/Q/R/T and SLR remain
   independent prerequisites.
3. Construct a nontrivial positive continuum quantum state and dense connected
   source set. For each fixed finite family with convergent Gram matrices,
   prove G_h(t*) ≤ exp(−t*g) G_h(0)+o(1)I at one fixed physical time, g>0.
   Density plus the spectral theorem then gives the genuine continuum gap.
   Alternatively prove uniform full-complement form coercivity with controlled
   continuum convergence.

Neither finite reference evidence nor the separate fixed-regulator SU(2) rotor
gap is a physical mass gap or a solution of the Millennium Yang–Mills problem.
The 19 tagged equations expand the native register without reusing identifiers.
