# Derivation and acceptance plan
Use the exact source files and per-problem matrices as the complete requirements baseline. No archive claim is promoted based on a label alone. Every experiment records inputs, units, normalization, parameter ranges, exact versus numerical arithmetic, and negative results. Reference theorem targets: Clay Mathematics Institute official problem descriptions (https://www.claymath.org/millennium-problems/). Publication and acceptance belong to external review, not the code certificate.
 
| Phase | Input → output | Exit condition |
|---|---|---|
| 0 | Archive → source-indexed equation and obligation ledger | SHA-256, paths, status/assumption fields |
| 1 | Finite configuration → gauge reduction and exact operators | unitary transport, projection, signed incidence, obstruction control |
| 2 | Fixed graph → canonical coercivity and spectral probe identities | tree/holonomy bound; independent examples and countermodels |
| 3 | Mesh families → geometric- and spectral-uniform estimates | actual law, uniform dimension/domain, stable measures, controlled holonomy; not merely transporter-preserving construction |
| 4 | Microscopic response → common reduced propagation | positive inertia, full stiffness, direct-sum diameter and reference midpoint tests |
| 5 | Problem-specific finite analogues → exact target objects | preserve axioms and quantifiers; no cross-domain transfer without proof |
| 6 | Limits and closure | all problem-specific estimates and reconstruction theorems independently discharged |
| 7 | Formalization and reproducibility | pinned toolchain, no admitted proofs, all dependencies declared, exact replay |
| 8 | External review | independent peer review and applicable CMI eligibility |

| Track | Proof-of-concept | Next missing bridge | Falsification |
|---|---|---|---|
| YM | Gauge projector, Schur coercivity, positive spectral measure | nontrivial OS limit, dense probes and uniform physical gap across UV/IR, all compact simple G | closing-gap invisible sector; trivial/free limit |
| NS | Energy cancellation, Galerkin transfer, vorticity identity | critical-scale estimate for arbitrary admissible data, or genuine finite-time breakdown | scaling concentration despite bounded energy; finite truncation not smoothness |
| PNP | SAT Hamiltonian and partition-count separation | universal resource algorithm or unrestricted lower bound | exponential state/precision costs, isospectral encodings; relativization/natural proof/algebrization scope |
| RH | Möbius critical-line identity and moment positivity | establish required positivity from actual zeta, all indices, convergent representations | finite truncated moments; arbitrary self-adjoint model not zero correspondence |
| HC | Signed incidence d²=0; discrete Hodge positivity | algebraicity of rational Hodge classes in all smooth projective varieties | harmonic classes without algebraic-cycle realization |
| BSD | finite-field point counts, Euler factors | arithmetic rank and leading term at s=1, all elliptic curves over Q | finitely many local factors do not determine analytic order; parity insufficient |
| PC | round sphere flow/scaling and exact 3-sphere incidence | reconstruct published noncollapse, surgery and extinction without replacing topology by spectral proxy | same Betti numbers need not classify manifolds |

Bibliography anchor: Jaffe–Witten Yang–Mills CMI statement; Fefferman Navier–Stokes CMI statement; Cook P vs NP CMI statement; Bombieri RH CMI statement; Deligne Hodge CMI statement; Wiles BSD CMI statement; Milnor Poincaré CMI statement; Perelman arXiv:math/0211159, math/0303109, math/0307245; Baker–Gill–Solovay (1975), Razborov–Rudich (1997), Aaronson–Wigderson (2009), Li (1997). The source manuscripts supply further proposed lemmas; their named closure files are intentionally open plans until proved.

No action replacement, no newly fitted constants, no claim of a common quantum generator. Preserve the distinction mathematical proof / microscopic derivation / physical identification. GCI-0/1 audit per result: no upgraded GCI milestone from finite scaffolding.
