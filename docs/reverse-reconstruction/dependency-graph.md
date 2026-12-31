# Dependency graph and staged reconstruction

The edges below denote logical prerequisites and not historical priority or derivation from TFT. A shared prerequisite does not establish a common microscopic origin.

```mermaid
flowchart TD
  A[Linear algebra and positivity] --> B[Hilbert spaces and spectral measures]
  A --> C[Lie algebras and representations]
  A --> D[Differential geometry and topology]
  B --> E[Quantum evolution and response]
  D --> F[Lorentzian structure and connections]
  C --> G[Gauge principle and representations]
  F --> H[Variational identities and constraints]
  G --> H
  E --> I[Correlation functions and effective actions]
  H --> I
  F --> J[Einstein-Hilbert dynamics and constraints]
  G --> K[Chiral SM gauge and matter action]
  I --> K
  I --> J
  J --> L[Linearized Einstein Ward kernel]
  K --> M[Maxwell and relativistic matter symbols]
  L --> N[Physical quotient and reference inertia]
  M --> N
  B --> O[Connected spectral reconstruction]
  I --> O
  O --> P[Microscopic response with source normalization]
  N --> Q[Comparison gate: poles, residues, Ward identities and cones]
  P --> Q
  K --> R[Anomalies, breaking and running couplings]
  J --> S[Nonlinear, Newtonian and cosmological limits]
  E --> T[Statistical mechanics and thermal response]
  R --> U[Quantitative physical identification]
  S --> U
  T --> U
  Q --> U
```

The next derivation should not start from the complete Standard Model or Einstein action as a microscopic ansatz. The reference branch establishes their independently known implications and then uses them as tests. Linear algebra, positivity and the usual differential and representation structures are mathematical prerequisites, while Lorentz covariance and the fixed reference gauge algebra are physical assumptions of the tested theory. A proof from a set of hypotheses is not proof that all those hypotheses are necessary: supply countermodels to weaker assumptions and explicitly specify alternative classes. Physical input status is recorded in the adjacent register.

The first checkpoint derives the reference symbol and kernel quotient (REV.01–06), positive bosonic inertia and reference residue (REV.07), an obstruction to inferring a common cone from positivity (REV.08), and the conditional inverse-response identity (REV.09). This isolates the meeting point at physical inverse response, not at matching coupling lines or particle labels. The following phases remain open: deriving and checking the global gauge group alternatives, chiral anomalies and observed representations; quantization, interacting Ward/Slavnov–Taylor identities and spectral/RG control; electroweak breaking, Yukawa and flavor inputs, confinement and physical correlators; nonlinear gravity and constraints, effective gravitational action and the Newtonian/cosmological limits; thermal KMS, fluctuation–dissipation, hydrodynamic and continuum controls. Each phase requires its own source registry, scope, independent proofs and exact replay where feasible.

A simultaneous forward calculation should use a fixed refinement family (REL-002), physical response projectors (BRIDGE-014 and the existing gauge neutral source program), and a single declared calibration. First solve or bound a ground state, compare spectral moments associated with actual sources, certify gaps or explicitly treat gapless modes, determine residues and continuum-normalized spatial/time derivatives, and test the common-cone condition against all reconstructed sectors. Do not introduce new terms just to pass a gate. Existing G3CM.007 full-spectrum trace inequivalence cannot establish ground-energy ordering, nonzero probe residue or continuum propagation; G3CM.012 remains an unresolved vacuum-correlation candidate.

## REV-002 extension (REV.10–20)

```mermaid
flowchart TD
  A[Fixed chiral multiplets and Lie representations] --> B[Triangle coefficients and Yukawa invariants]
  B --> C[Charge ratios and central kernel]
  C --> D[Covariant derivative and EW vertices]
  D --> E[Current and contact vertices]
  F[Metric variation and REV-001 kernels] --> G[Scalar spinor vector stress]
  G --> H[Stress Ward and improvement alternatives]
  E --> I[Source-dependent matching gate]
  H --> I
  J[REV.09 physical inverse response] --> I
  I --> K[Higher connected response and uniform refinement limits]
```

See the [full dependency register](foundation-roadmap.md) for later mathematical foundations, electroweak breaking, nonlinear GR, quantum, thermal, spectral and physical matching gates. REV.10–20 do not close the anomaly-descent, nonlinear metric/tetrad or continuum proof obligations.
