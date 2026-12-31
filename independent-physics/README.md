# IPR-001 — Independent physical reconstruction, registry v0.1.0

Date: 2026-12-31. This standalone research subtree describes established reference physics. No microscopic TFT equation, assumption, parameter, source map, or proposed unification is a prerequisite. Prior REV/P1 identifiers are **candidate evidence cross-references only**, not proof inheritance or a declaration of any physical identification. The existing repository is not modified outside this subtree.

## What is delivered

- `registry/equations.csv`: canonical versioned seed rows, mathematical dependency IDs, assumption IDs, units/dimension, source and locator, verification status, optional machine expressions and topological order. `seed.psv` is the editable authored source; the CSV is generated.
- `registry/dependencies.csv`, `assumption_links.csv`: normalized DAG edges and assumption links. `assumptions.csv` distinguishes mathematical assumptions, conventions, reference postulates, approximation and domains.
- `sources.csv`: academic and machine-readable source register, including actual FeynRules attachment, PDG 2026 API/SQLite, NIST 2022 ASCII, PyR@TE and numerical GR resources. `constants.csv`: selected NIST values and standard uncertainties transcribed from the 2022 table; no assumption of independent uncertainties for multi-constant propagation. `field_content.csv`, `parameters.csv` and links: reference representation/parameter inventory, not measured particle-property completeness.
- `inputs/`: two byte-identical PyR@TE generated SM exports from the pinned existing repository objects, not code newly generated here. The AST importer does not execute the files. Integer division in imported expressions means **exact rational division** in the symbolic registry, not Python binary64 evaluation. Matrix products are ordered. `beta_mu` is the Higgs mass-squared coefficient, not the RG scale; the VEV beta is gauge dependent. The recorded coefficients omit loop factors; use SM.031. No RG integration or threshold matching is implied.
- `evidence/`: scoped exact symbolic/component checks and a decimal tree-level derived scale. Full Lean verification is **not** asserted for any IPR row; prior Lean cross-references require theorem-to-statement reconciliation.
- `ROADMAP.md`: acceptance gates and ingestion strategy. The dataset is deliberately finite, not an exhaustive equation corpus or a claim of full SM/GR recovery.

## Source scope and conventions

The authoritative PDG page offers named releases including pdg-2026.0.sqlite and pdgall-2026.0.sqlite. FeynRules attachment SM.fr contains an actual SM model (v1.4.6 on the viewed attachment); its hypercharge coupling name g1 is not automatically the GUT-normalized g1 of PyR@TE. We have located these resources, not downloaded or run FeynRules, SARAH, Cadabra, xAct, PDG SQLite or Einstein Toolkit this session. The AI Feynman mirror README identifies FeynmanEquations.csv and BonusEquations.csv, but the primary download was inaccessible in this session; these are parser benchmarks, not completeness sources. Sources in the seed are section-level provenance leads rather than line-by-line proof certificates. Before acceptance, add exact edition/page/equation locators and compare all conventions against pinned files.

Flat SM uses (+---), GR uses (-+++). Coupled C rows follow the mostly-plus reference with corresponding matter sign translation. SM.002 uses Hermitian gauge generators with coupling explicit; C.001–007 absorb coupling into the anti-Hermitian connection. Never equate their raw matrices or current definitions without translating. Mass dimensions are in natural units in local length coordinates unless stated otherwise; angular coordinates have different component dimensions. A source listed as a postulate is intentionally independent, not claimed to follow from mathematical axioms. The dependency graph is an editable prerequisite inventory, not a certified logical entailment DAG. A row can contain closely related components of one relation; count is inventory coverage only.

Verification states: reference_only = independently authored reference statement with source lead, proof pending; exact_control = a scoped executed test, not general proof; import_ast_crosschecked = first-loop expression matched across archived exports; import_ast_checked = structurally parsed second-loop expression; open = target not established. Evidence status adds scoped exact control where one exists for imported gauge coefficients. Empirical validation is not assessed per row here. All symbolic expressions are data, not arbitrary executable code. Selected scalar RHS expressions are incomplete for grouped rows; exact tensor semantics and typed ASTs remain a future deliverable.

## Reproduce (from this directory)

```sh
python -m pip install -r requirements.txt
python tools/build_registry.py
python tools/derived_scales.py
sha256sum -c SHA256SUMS
```

The build validates unique IDs, source/assumption references, and an acyclic dependency graph; regenerates all derived registries and checks first-loop AST equality; executes independent finite algebra and exact component calculations. Only the scoped tests recorded in evidence/verification.json have been executed. No new Lean declaration count or GCI advancement. Do not modify main automatically.
