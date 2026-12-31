# Independent reconstruction roadmap — v0.1

Each gate specifies an input boundary, proof target, evidence and stop condition. Coverage is measured against a frozen version of the registry, separated by classification and proof applicability. A reference assumption is not a failed proof; an open problem is not marked verified. No TFT microscopic assumptions enter any gate.

| Gate | Dependency | Deliverable | Acceptance/stop criterion |
|---|---|---|---|
| IPR.001 Inventory | None | Versioned sources, equations, assumptions, dependency DAG, constants, field content | Rebuild and integrity pass; no claim of complete coverage |
| IPR.002 Source ingestion | 001 | Pin PDG SQLite, NIST ASCII, SM.fr/UFO, SARAH model and PyR@TE versions; record SHA, licenses, source locators | Byte hashes, schema validation, explicit no-download states; separate empirical inputs |
| IPR.003 Mathematical core | 001 | Smooth sections, interactions, distributions, functional derivatives, Clifford/Lie algebra, representation and unit conventions | Exact formula-to-theorem correspondence; Lean proofs only after kernel replay |
| IPR.SM.01 Classical gauge/chiral | 002 003 | Gauge action, matter multiplets, independent anomaly coefficients, gauge variation, ghosts, gauge-fixing, global group options | Derive conditional identities; distinguish imported global anomaly theorem and group selection |
| IPR.SM.02 Broken phase | SM.01 | Full mass matrices, scalar Hessian, Goldstones, Yukawa and flavor, interaction vertices | Compare independent FeynRules/SARAH output and symbolic derivations; no parameter fit labeled derivation |
| IPR.SM.03 Quantum perturbation | SM.01 SM.02 | Propagators, LSZ, Ward/Slavnov-Taylor, renormalization scheme, full loop coefficient inventory | Independent derivations or archived generator checks by loop order, matching thresholds, uncertainty |
| IPR.SM.04 Observables | SM.03 | Particle property matching, cross sections, decays, precision observables, QCD lattice/low-energy inputs | Measured values with scale, scheme, covariance and uncertainty; no claim of rigorous nonperturbative SM construction |
| IPR.GR.01 Geometry | 003 | Global Lorentzian metric, Levi-Civita, curvature symmetries, Bianchi, spin structure | Mathematical assumptions explicit, global proofs versus local witnesses |
| IPR.GR.02 Variational dynamics | GR.01 | EH/GHY variation, stress source, Einstein equation, Lovelock conditional uniqueness | Boundary and differentiability requirements, no inference of G or Lambda values |
| IPR.GR.03 Canonical dynamics | GR.02 | ADM/constraint algebra, BSSN evolution and gauge conditions | Check functional identity, coordinate and sign normalization; numerical checks not existence proofs |
| IPR.GR.04 Solutions | GR.02 GR.03 | Schwarzschild/Kerr, FLRW, weak field, gravitational waves, geodesics, perturbations and numerical cases | Analytic residual and convergence benchmarks, domain and boundary conditions |
| IPR.GR.05 EFT | GR.02 SM.03 | Covariant derivative expansion and leading quantum corrections | Power counting, independent Wilson coefficients; no UV completion claims |
| IPR.C.01 Coupled classical | SM.02 GR.03 | Spin/gauge bundles, stress/current, corrected graded symplectic reduction, full normal-bracket proof | Explicit functional domain, frame/gauge smearings derived, boundary algebra and anomalies tracked separately |
| IPR.C.02 Review | SM.04 GR.04 GR.05 C.01 | Independent reference archive and uncertainty/proof gaps | Freeze target version; separate genuinely open mathematical problems and measured inputs |

## Implementation order for next increment

1. Retrieve PDG 2026.0 SQLite through documented official API; normalize PDG IDs/edition, quantities, units, asymmetric errors, confidence levels and provenance; do not flatten multiple results into a single unlabeled mass.
2. Fetch NIST 2022 ASCII and parse fixed-width value/uncertainty/unit fields, preserving exact symbolic SI definitions versus ellipsis-truncated display. Store correlation data when using combined uncertain constants.
3. Pin SM.fr and generated UFO particles/parameters/vertices/couplings/Lorentz structures. Compare representation and normalization conventions; use FeynRules or SARAH only when licensed toolchain is available. Archive exact model inputs and versioned exports.
4. Extract all existing PyR@TE coefficient functions by loop and target parameter; derive independent trace arithmetic, then compare one/two-loop expressions with a separately pinned generator. Add source offsets and scheme metadata.
5. GR: import explicit benchmark metric definitions from EinsteinExact/Cadabra, tensor expressions from xAct/Cadabra, BSSN from Einstein Toolkit/Kranc. Verify symbolic curvature and numerical discretization separately.
6. Extend the typed expression representation, distinguish tensor index binders, Grassmann ordering, operator domain and units. Generate proof tasks in topological order, not by unordered CSV traversal.

## Coverage

Report separately: eligible derived theorem rows with complete analytical proof; theorem rows with exact kernel statement verified; numerical applicability with independent enclosure/diagnostics; empirically testable rows with comparison. Denominators are frozen per scope and version; imported or finite witness checks cannot be counted as complete analytical or formal proofs. Unresolved Yang–Mills mass gap, constructive 4D interacting QFT and UV quantum gravity remain explicit open problems. Classical reference completeness is bounded by the declared theory and observables, not every possible algebraic consequence. Microscopic identification is a later independent comparison, outside this program.
