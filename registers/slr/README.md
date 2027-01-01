# TFT-SLR equation register through 613

[Registry](registry.csv) · [Local equations](local.csv) · [Proofs](../../docs/spectral-legendre/proofs.pdf) · [Lean source](../../formal/lean-4.19/slr/SLR.lean) · [Numerical replay](../../reproducibility/slr-611/)

The index covers A01 and 001–613. **305 of 614 positions contain a formula or partial reconstruction.** Sixteen additional rows distinguish 610A–D, 612A–D and 613A–H. The 309 gaps carry no mathematical assertion. A blank formula means that its historical assignment still needs a tagged source. Neither a file number nor a nearby display number determines that assignment.

| Source | Treatment |
|---|---|
| [001–262](../grsm-progress/records/TFT_Spectral_Legendre_Equation_Registry_Extended.csv) and [A01, 263–266](../../docs/spectral-legendre/register-supplement.csv) | All seven fields retained as published. Historical status is independent of formal coverage. |
| [Later entries](recovered.txt) | Transcribed from numbered discussion excerpts, with subscripts abbreviated. Entry 429 is partial. The frequency expression in 578 and lower bound in 602 are reconstructions. Stages 608–611 summarize the merged implementations and proofs. |
| [Local displays](local.csv) | All 200 consolidation tags and 41 provisional U01 tags in the recovered manuscript. These preserve source fragments including damaged markup. They have no assigned numeric crosswalk. |
| [Formal reports](../../formal/logs/slr.log) | 48 Lean declarations plus [11 for 612](../../formal/logs/slr612.log) and [7 for 613](../../formal/logs/slr613.log). The final column links 51 rows to relevant components. It does not certify the entire row, numerical premises, original Hamiltonian, or physical interpretation. |

The source for local tags was TFT_SLR_Recovered.tex, SHA-256
**79c11d49adbb9b400687e858f4d60608085a6c1e990f54b2a7bd21e19c4b5e81**.
The proof appendix adapts the earlier TFT_SLR_Proof_Manuscript.tex. The main text derives the additional fixed-energy results. The inverse-moment refinement is a companion to 611 with no new canonical number.

[612](../../reproducibility/slr-612/) supplies a uniform vector survival theorem. See the [proof](../../reproducibility/slr-612/proofs.pdf) for its assumptions and the larger cutoff. Formal links for 612 refer to the TFT.SLR612 namespace.

[613](../../reproducibility/slr-613/) tests fixed-energy paired separation and a separate electronic resolvent. Its Lean links use the TFT.SLR613 namespace. The numerical 613D benchmark carries no Lean verification.

## Equations recoverable only by script name

These computations in the combined archive are useful even where the corresponding numbered displays are missing. Keep them separate until an original tagged source confirms the mapping.

| File | Calculation |
|---|---|
| TFT_SLR_492.py | $H=A-B/\rho+C/\rho^2$, $\eta=M_1^2/(M_{-1}M_3)$ |
| TFT_SLR_523.py | $w_j=\Vert f\Vert^2\lvert Z_{1j}\rvert^2$, $M_r=\sum_{\epsilon_j>10^{-9}}w_j\epsilon_j^r$ for the projected Lanczos matrix |
| TFT_SLR_542.py | $\chi=2F^T K^{-1}F$, $\mathrm{coh}=\chi_{12}^2/(\chi_{11}\chi_{22})$ for real connected probe columns |
| TFT_SLR_559.py | $\chi=2 f^T K^{-1} f$, $d=8 f^Tf/\chi$ for four sites |
| TFT_SLR_595.py and 608 | Residual for the shifted solve $r=f-(K-i\Lambda/J)x$, conditional error $\Vert f\Vert\Vert r\Vert/(J\Lambda M_1)$ |

## Formal scope and replay

The mathematical statements in Lean determine their exact scope. For example, finiteVariance with weights $d\mu/E$ and variable $E^{-2}$ proves the finite sum inequality in 068. The bond polynomial is evaluated on the supplied spin spectrum in mixingSpectrum. The spectrum itself is an input. The two-site lemmas check cancellation after commuting distinct-site factors and the integer momentum index. They do not construct the gauge-projected Hilbert space.

For 611, finiteComparison integrates the kernel bounds over two finite measures. The inputs are scaled inverse energies, a normalized vector measure, response bounds and a vector inverse-moment bound. uniformTangent and uniformGapless prove conditional implications. A proof that either hypothesis holds eventually for the microscopic sequence remains open. Index the sequence by half-size to restrict to even systems.

From the repository root with Python 3.10+, Lean 4.19, the pinned Mathlib environment and a standard TeX installation, run

    python3 registers/slr/build.py
    git diff --exit-code -- registers/slr/registry.csv
    (cd formal/lean-4.19 && lake env lean slr/SLR.lean)
    (cd reproducibility/slr-611 && python3 -m unittest -v && python3 tangent.py | diff - tangent.csv)
    (cd docs/spectral-legendre && pdflatex -no-shell-escape proofs.tex)

To add recovered tags, use one line per identifier in recovered.txt with ID, title and TeX separated by the first two vertical bars. Record the source in build.py and update counts here. Never assign a provisional local tag by position.

## Reconciled chat and proof companion

The [combined source index](combined-source-index.csv) preserves every existing canonical position and recovered local display together with the [new chat equation and proof companion](../spectral-legendre/). It has 1,235 distinct record IDs including 650 canonical positions (341 populated, 309 unresolved), 241 recovered local source fragments and 344 additional records. Of these, 926 contain a formula or recovered source fragment. This is a navigation count, not a count of mathematically distinct laws. The 267 inherited IDs are represented once in the combined index; canonical historical assignments remain authoritative here. Neither local series is renumbered or matched to a canonical slot by position. Source fragments may duplicate formulas from the independent transcriptions.

The [24 additional checked declarations](../../formal/lean-4.19/slr-611/SpectralSurvival.lean) and [scope crosswalk](../spectral-legendre/proof-coverage.csv) complement, not replace, the 48 declarations in SLR.lean. The older comparison of staggered and scalar probes and the newer single-source survival criterion are distinct investigations. Their proofs and numerical evidence are complementary. The [direct-survival manuscript](../../manuscripts/spectral-universality/TFT_SLR_611_Spectral_Survival.pdf) records the newer criterion, including a positive-frequency resolvent equivalence, and its limits.

To rebuild this non-destructive navigation index after changing either source registry, run `python registers/slr/build_combined_index.py`; use `--check` to verify the tracked bytes.

The [SLR-613E–H exact companion](../../reproducibility/slr-613-exact/) adds four canonical records and twelve checked scalar/finite components. The graph, matrix and ground certificate are exact rational replay outside Lean; the original all-size paired margin remains open. The seven existing SLR-613 declarations and their original A–D records remain intact.


[SLR-614A–F](../../reproducibility/slr-614/) adds seven canonical records including the parent target and ten Lean-checked supporting declarations. Absolute uniform local bounds are proven analytically; uniform normalized scalar control and paired separation are open.


[SLR-615A–F](../../reproducibility/slr-615/) adds seven canonical records and ten checked scalar/finite-sum declarations. Exact scalar finite positivity and upper bound, rational local relaxation counterexamples and the conditional stability hierarchy do not establish the uniform scalar floor.


[SLR-DIM-002A–E](../../reproducibility/slr-dim-002/) adds six parallel canonical records and seven Lean arithmetic components, supplementing the merged DIM-001 graph benchmark without changing it.
