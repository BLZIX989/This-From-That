# TFT proof-obligation map and calculation upgrade
**TFT-MAP-001 | 1 January 2027 | source checkpoint `2444a5d6b8462f9faf43d13fe8b881ccb73619f4`**

This is a research planning and evidence-navigation layer over the consolidated baseline, not a new physical assumption or a closure claim. All original equation IDs and source statuses remain intact. MAP identifiers refer to **work packages**, not equations or proved theorems.

## Dependency overview
Arrows below mean proposed research order (not mathematical implications, and not necessarily unique solution routes). In particular, the MID reference track is not a substitute for actual many-body REC/SLR calculations; the voxel and NCG routes are conditional and may be bypassed or falsified.

```mermaid
flowchart TD
 A["00–01 Canonical input + certified evidence"] --> B["02–03 Original action, gauge projection, dressing"]
 A --> R["28–32 Independent GR/SM reference targets"]
 A --> M["43–49 Independent Millennium tracks"]
 A --> Z["50 Recover unresolved SLR registry positions"]
 B --> G["04–07 Selected geometry, actual refinement, metric response"]
 B --> X["08–10 Gauge/holonomy selection"]
 G --> I["11–12 MID reference rank/coherence + IR window"]
 I --> T["13 Reference-to-interacting transfer"]
 B --> C["14–18 REC interacting local witnesses, IR, clock, transport"]
 G --> C
 B --> S["19–21 SLR scalar/paired survival, stiffness"]
 G --> S
 G --> V["22–24 COSMO/PCV candidate and continuum validation"]
 T --> J["25 Joint microscopic source dictionary"]
 S --> J
 C --> J
 G --> J
 J --> Q["26 Nontrivial positive continuum quantum state"]
 Q --> P["27 Common physical cone and principal symbol"]
 R --> H["33–34 GR: TT, constraints, EH, G, Lambda"]
 P --> H
 R --> E["35–39 SM: gauge, chirality, couplings, EW, flavor, quantum"]
 X --> E
 P --> E
 H --> F["40 Joint action and EFT consistency"]
 E --> F
 F --> W["41 Identifiable parameters + independent predictions"]
 R --> W
 V --> O["42 Physical observations"]
 W --> O
```

- [Work packages and acceptance criteria](work-packages.csv): 51 packages, each with source locator, scope, proposed dependency IDs, computational upgrade and stop condition.
- [Full package edge list](dependency-edges.csv) and [topologically sorted execution order](execution-order.csv): detailed DAG, not a prescribed serial schedule.
- [Source-indexed obligation register](obligation-source-index.csv): 1,396 rows with native source statuses, native prerequisites (if recorded), one or more candidate packages, exact source files and CSV/Markdown row locations.
- [Native dependency graph edges](native-dependency-edges.csv): source-level dependencies and problem-specific execution edges, retaining their distinct meaning. The generated strategic map never overwrites native dependencies.

The index intentionally retains closed/scoped/conditional/reference rows as context rather than counting them as unresolved theorems. 309 unresolved SLR registry positions are archival recovery slots, not 309 independently formulated proofs. The 93 Millennium matrix rows and 71 execution rows overlap by design; Poincare is a solved literature benchmark. GRSM.B22 is a finite theorem, not a passed continuum gate. No count of work packages or register rows is a percentage of physical unification.

## Coverage and scope
| Native source | Records included | Interpretation |
|---|---:|---|
| GRSM bridge register | 26 | full physical bridge gates, including conditional and finite results |
| COSMO target program | 13 | candidate regulator gates and original-action bridge |
| REV proof register | 96 | reference proof records (including five explicitly open/inherited-open rows) |
| UG formal coverage | 53 | outstanding scope of checked/conditional components |
| REV foundation roadmap | 15 | reference foundation stages |
| IPR roadmap | 14 | independent reference targets |
| REC scoped dependencies | 158 | all A–T dependency rows |
| MID scoped dependencies | 84 | all A–I dependency rows |
| DYN scoped dependencies | 8 | finite transfer/dressing results |
| REV quotient dependencies | 3 | conditional finite response identities |
| SLR canonical registry | 650 | all canonical/topic/extension records, including 309 unresolved slots |
| Millennium master matrix | 93 | all inherited problem-specific obligations |
| Millennium execution register | 71 | all investigation proposals |
| **Source rows** | **1,396** | overlapping provenance rows, not unique open theorem count |

The work-package layer reconciles the current frontier, the scoped physical-matching gates, gauge/SEL/BRIDGE/COSMO/PCV notes, the SLR local stability program, the REV/IPR reference roadmap and independent Millennium closure targets. It is exhaustive **relative to the enumerated active registers and these current frontier gates**, not a semantic claim that every historical manuscript/ZIP contains no additional open conjecture. New obligations must have a source locator and enter the map without renumbering canonical IDs. Older next-target headings may be superseded by the latest scoped result, rather than reopening them verbatim.

## Upgrade the calculation engine — certificate before extrapolation

| Tier | Change | Acceptance |
|---|---|---|
| C0 | Freeze exact configuration/state/operator, projector, units, scale and probe | Input hash, code/tool version, dimensions, explicit physical assumptions; reproduce reference case |
| C1 | Generate symmetry-reduced blocks automatically | Exact intertwiner/orthogonality, original-block equality, dimension count, gauge leakage bound |
| C2 | Replace point eigenvalues by validated enclosures | Residual plus rigorous lower/upper spectral counting (inertia, interval LDL*, rational Rayleigh quotient); eigenvector/subspace enclosure with verified separation |
| C3 | Evaluate source-specific matrix spectral measures | Project out exact ground cluster; certify M0/M1/inverse moment or finite-rational filter; include signed matrix spectral measures and operator-norm error |
| C4 | Upgrade full diagonalization to local/multiscale proof | Rational SDP dual or SOS/local energy witnesses, Schur complements with independently certified complement, parameter-cell interval bounds, explicit boundary errors |
| C5 | Derive uniform physical continuum bounds | Quantify every bound in mesh, volume, coupling, density, clock and source units; prove tightness, IR control, convergence and selected-sector transfer separately |
| C6 | Independently verify and falsify | Exact verifier independent of numerical proposal solver; Lean for reusable algebra/analysis with axiom report; adversarial planted countermodels; CI archives; no conflation of analytical and mechanized proofs |
| C7 | Match independent physics only after domain/limit gates | Typed observable dictionary, Ward contacts, shared pole residues and principal symbol; rank-identifiability, measured-vs-derived coefficients, uncertainty and blind validation |

### Immediate experimental campaigns (parallel, not mutually presupposed)
1. **MID-H / MAP.11–12:** use the existing reduced matrices and exact projectors. For each mesh, certify rank/ground-cluster separation and coordinate-source measures. Report `W_m`, `M_1`, inverse moment or a direct fixed-window lower bound, and errors under one declared clock. Use validated interval resolvent or matrix spectral SDP dual bounds. Low-mode count alone cannot establish residue; finite rank through m=6 cannot prove eventual simplicity. A uniform tail proof or adversarial collapse example remains necessary.
2. **REC-Q/R/T / MAP.14–18:** generate bounded-patch Hamiltonians from FM.18 exactly. Include known relaxation counterexamples, optimize rational dual local-ground witness, then bound missing environment contributions; test actual fixed smooth sources and signed cross spectra with continuity/contact identities. Require simultaneous nonzero separated retarded response, normalization and tightness; a diagnostic filter cannot select the physical source.
3. **SLR / MAP.19–21:** generate exact spin blocks with independent basis, compute scalar/vector mixed moments via local nested commutators and certified finite witnesses; prove or refute a uniform scalar M1 floor and paired fixed-window separation. Increase sizes only once error/normalization conventions are fixed.
4. **Geometry/clock / MAP.04–07,17,27:** compare actual transporter and refinement families, derive clock/length jointly. Compute normalized inertia/stiffness matrix blocks and eigenvalue spread in off-axis directions, not just one dispersion fit. Reject incompatible UV/IR scalings.
5. **REV / MAP.28–31:** continue independent coupled graded functional closure and quantum reference targets while forward estimates run. Reusable kernel proofs and symbolic exact checks serve the reference targets but cannot be evidence of physical emergence.

### Example stop rule for MID-H
For positive spectral measure `nu_m` on (0,infinity), the valid conditional criterion is
```text
nu_m((0,infty)) >= b > 0
integral E dnu_m <= C_plus
integral E^(-1) dnu_m <= C_minus
delta = b/(4 C_minus), R = 4 C_plus/b
nu_m([delta,R]) >= b/2
```
This follows by subtracting the low and high energy Markov tails. Prove bounds uniformly for the **original declared source and scaling**, or use a direct interior spectral witness that avoids assuming inverse-moment finiteness. It is not a newly closed MID-H theorem. The next calculation must specifically discharge the unproved constants and quantify whether the assumptions are true or false.

### Definition of done
Each research result records (1) source and exact hypotheses, (2) dependency nodes and whether imported, (3) derived theorem and counterexample boundary, (4) reproducible input/output and precision, (5) independent certificate and exact Lean scope where applicable, (6) finite versus uniform/continuum status, (7) physical parameter constraints and GCI consequences, and (8) remaining dependencies. A numerical fit, positive finite spectrum or successful CI run is never silently upgraded to the full mathematical or physical claim.

Rebuild/check: `python scripts/build_proof_obligation_map.py [--check]`. The script checks canonical work-package IDs, source paths, graph acyclicity and candidate routing, then regenerates the source and edge indexes deterministically. The topological order is one strategic sequencing, not a theorem proof order.

MID–001H advances MAP.11–12 through explicit rank-conditioned source coherence and exact finite gap intervals, but the uniform continuum lower bound and original interacting source transfer (MAP.13, 25–26) remain open.

The [executable research frontier](../execution/README.md) extends the existing graph with distinct calculation contracts, explicit falsifiers, and content-hashed scoped evidence. See [EXEC–001](../../research/execution/README.md) for the workflow; native statuses remain authoritative.

[FRONTIER–002](../../research/frontier/002/README.md) advances MAP.02–03, 06, 11–12, 25, 28–29 and 40 with the corresponding separate scopes; no package is promoted to closed.

[MID–001J](../../research/MID/001J/README.md) resolves the optional stronger MAP.12 top-two floor negatively; MAP.11 actual rank, MAP.12 fixed positive source window, MAP.06 physical coercivity and MAP.13 interacting transfer remain open.

[MID–001K](../../research/MID/001K/README.md) extends the reference obstruction to four soft reduced levels and a conditional linear-source infrared floor; complete finite soft-cluster count at cutoff 1/2 through mesh 7. MAP.11 asymptotic rank, MAP.12 positive continuum window, MAP.06 physical coercivity and MAP.13 interacting transfer remain open.
