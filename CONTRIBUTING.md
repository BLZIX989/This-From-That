# Research contributions

This is an active research repository. Changes should identify the original equation or theorem identifiers (FM, B, CAL, UFT, C36, etc.) and preserve their hypotheses and dependencies.

- Separate formal theorems, analytical derivations, exact computations, numerical estimates and proposed physical identifications.
- Preserve original source versions and their corresponding archived logs. Do not overwrite a formally checked source with an unchecked revision without updating its status and provenance.
- For Lean changes, use the pinned environment, run the relevant source independently, and inspect its axiom reports. Do not introduce admitted proofs or project-specific axioms into the verified target.
- For computational changes, include inputs, dependencies, reproducible commands, exact results or explicit numerical tolerances, and the verification outcome.
- Report counterexamples, model limitations and unresolved assumptions as clearly as positive results.

Before submitting changes, run `python3 scripts/check_repository.py` from the root. This check verifies archived material, not the truth of a physical identification. For fresh formal checks, follow the [Lean instructions](formal/README.md).

Retained originals are organized by proof family; their migration and exclusion dispositions are recorded in [the archive manifest](docs/archive-import-manifest.csv). Historical repository paths remain available in Git history. Submit documents that advance a stated theorem, certificate, dependency, correction, or falsification—not speculative synthesis alone. No license is selected by these guidelines.

For new investigations, select a work package from the [executable frontier](docs/execution/README.md), document a falsifier and quantitative stopping condition, register scoped evidence in [EXEC–001](research/execution/README.md), then run `python scripts/research_frontier.py` and `python scripts/research_frontier.py --check`. Do not treat a passing finite or scalar certificate as continuum closure.
