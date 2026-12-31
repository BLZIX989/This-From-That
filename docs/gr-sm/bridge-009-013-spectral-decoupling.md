# TFT-BRIDGE-009–013 — Spectral survival and conditional decoupling

Research checkpoint: December 30, 2026. The [reconciled manuscript](../../manuscripts/bridges/TFT_BRIDGE_009_013_Continuation.pdf), [editable LaTeX](../../sources/latex/bridges/TFT_BRIDGE_009_013_Continuation.tex), [original reproducibility archive](../../reproducibility/bridges/TFT_BRIDGE_009_013_Reproducibility.zip) and [browsable computations](../../computational/bridge-009-013/) continue the MS.09 transported spin-two exchange model. The historical [BRIDGE-009 manuscript](../../manuscripts/bridges/TFT_BRIDGE_009.pdf), [BRIDGE-010 archive](../../reproducibility/bridges/TFT_BRIDGE_010.zip) and [BRIDGE-011 archive](../../reproducibility/bridges/TFT_BRIDGE_011.zip) are retained unmodified. Local equation IDs in the new manuscript and [lineage register](../../computational/bridge-009-013/proof_lineage.csv) are not replacements for canonical GRSM identifiers.

## Correction of the archived numerical benchmark

The old BRIDGE-008–011 scripts constructed off-diagonal ladder weights using a square root on an int8 array. In the tested NumPy environment the square-root result is float16, so the rounding occurred before the sparse matrix was passed to the Lanczos solver. Reconstructing the same spin-two Hamiltonian with float64 radicands reproduces the published ten-site M=0 gap within approximately 8.8e-14 exchange units. The false precision is exposed by evaluating the archived-style eigenvectors against the corrected operator, which gives residuals near 1e-3 despite residuals near 1e-12 in the rounded matrix.

| N | Corrected M=0 gap divided by exchange J | Nakano–Sakai Table I |
| ---: | ---: | ---: |
| 4 | 0.036054324381446 | 0.0360543243815 |
| 6 | 0.058863657462968 | 0.0588636574630 |
| 8 | 0.069809929213946 | 0.0698099292140 |
| 10 | 0.075784149630081 | 0.0757841496301 |

The independent precision-isolation run gives 0.07578414963018787 and reproduces 0.07568453334114622 with the archive-style rounding. The [full benchmark CSV](../../computational/bridge-009-013/benchmarks.csv) records all sampled sectors and sources. The [correction ledger](bridge-009-013-numerical-corrections.csv) identifies the old GF.05 / GRSM.T30 numerical values requiring supersession or recalculation. The original proof and equation registers remain historical source records; exact holonomy and coherent-product results are unaffected. The archival transverse maximum and axial-to-transverse ratio are not recomputed by the new long-wavelength transverse source, so no corrected ratio is asserted.

The reference is H. Nakano and T. Sakai, J. Phys. Soc. Jpn. 87, 105002 (2018), [Table I](https://arxiv.org/pdf/1809.01393). Their thermodynamic estimate is conditional numerical extrapolation. The corrected M=0 and M=1 Ritz estimates do not certify all-sector ground ordering or a thermodynamic lower bound.

## New analytical result

For a real spin source x, consider its transported difference d = u − v on an edge, where u = x_j and v = R_ji x_i. Let A = S_j and B = R_ji S_i. The manuscript derives the exact double commutator, whose bond-local quadratic expression contains the torque coefficient (u × v) · (A × B). For bondwise collinear sources, u × v = 0 identically; no assumption of zero vacuum chirality is then necessary. Using the spin component norm s gives the first-moment bound

$$0\leq M_1(x)\leq Js^2\mathcal{E}_R(x).$$

For the even twisted ring, the exact lowest transverse connection eigenvalue is

$$\lambda_N^\perp=4\sin^2(\pi/(2N))=\pi^2/N^2+O(N^{-4}).$$

Positive source spectral measure with total weight g and positive support threshold δ gives the conditional comparison

$$\delta_N g_N\leq M_{1,N}\leq Js^2\lambda_N^\perp.$$

If the source threshold has a uniform positive lower bound δ*, then at fixed exchange and spin the unrenormalized variance and Euclidean susceptibility obey

$$g_N\leq Js^2\lambda_N^\perp/\delta_*,
\qquad \sup_\xi\chi_N(i\xi)\leq 2Js^2\lambda_N^\perp/\delta_*^2.$$

A persistent positive unrenormalized source weight instead forces the source threshold toward zero. Rescaling the source by Z_N multiplies its measure and response by Z_N²; under a uniformly positive threshold, persistent nonzero static response requires Z_N² λ_N bounded away from zero. On the ring, growth of |Z_N| at least of order N is necessary, not sufficient. This is a restricted-source theorem and not a universal quantum coercivity result.

The four executed finite sizes satisfy the first-moment comparison. The ratios g/λ and χ/λ increase over this range; they do not establish the hypothesized uniform positive transverse source threshold or asymptotic N^-2 suppression. The numerical staggered pole and transverse long-wavelength source sample distinct magnetization channels. The exact symbolic certificate checks the spin-two commutator polynomial through 21 input probes and four signed-cycle characteristic polynomials.

The [Lean 4.19 source](../../formal/lean-4.19/bridge-009-013/SpectralDecoupling.lean) formalizes finite positive sums, scalar and noncommuting algebraic pieces, conditional bounds and epsilon criteria. The spin-operator local estimate is a hypothesis, not reconstructed by the finite-sum proof. Its initial repository status is pending-check; fresh kernel and axiom reports are required. Symbolic arithmetic and numerical tests are different evidence classes.

## Next proof obligations

BRIDGE-014 is certified finite-size scaling and source survival across increasing even cycles, including competing magnetization sectors and rigorous enclosures. The [next-phases register](../../computational/bridge-009-013/next_phases.csv) then specifies transfer to intersecting holonomies, joint physical refinement and normalization, reconstruction, physical identification and empirical validation. No full electronic reduction, continuum Yang–Mills mass gap, Standard Model or general-relativistic identification follows from this benchmark.
