# This From That

**Unity without degeneracy — a finite mathematical research program for the emergence of physical law.**

> The unifying principle of everything is unified in its rules, precisely so that the universe can remain diverse in its outcomes.

**Author:** Keith Blaze · **Research snapshot:** December 30, 2026 · **Status:** Active research

*This From That* (TFT) asks how geometry, gauge constraints, matter interactions and effective physical dynamics can arise from an explicitly specified microscopic mathematical system. The aim is to derive the relationships, establish their domain of validity, and identify what still requires physical or empirical input.

```math
\boxed{\text{Unification}\neq\text{Uniformity}}
```

## Start here

| Resource | What it contains |
| --- | --- |
| [Canonical equations and research specification](docs/canonical-equations.md) | Complete original equation reference, FM.01–FM.36, B.1–B.43, dependencies and open problems |
| [Research and manuscript index](docs/research-index.md) | Published files in this repository, including PDFs and original reproducibility archives |
| [Kernel-verified spectral foundation](TFT_Kernel_Verified_Foundation.pdf) | Spectral-edge reconstruction, response distinction and Euclidean inverse moments |
| [Invariant generators and spectral response](This_From_That_Invariant_Generators_and_Spectral_Response.pdf) | Research manuscript |
| [C36 finite microscopic model](This_From_That_C36.pdf) | Explicit finite gauge benchmark, Gauss constraints and interacting plaquette |
| [Lean 4 formalization](formal/README.md) | Browsable source versions, archived kernel-check logs and instructions |
| [Computational reproducibility](computational/README.md) | Exact certificates, numerical diagnostics, recorded JSON outputs and commands |

## Mathematical architecture

The finite specification (B.1) separates topology, states, symmetry, observables, Hamiltonian and preparation:

```math
\mathfrak M=(\mathcal C,\mathcal H_{\mathrm{kin}},\mathcal U,\mathcal A,H,\rho_0).
```

The program follows the chain:

**Microscopic configurations → admissible transformations → relational interactions → constrained operators → connected spectral responses → effective physical dynamics.**

For a chain complex (B.3), boundaries compose to zero:

```math
\partial_{j-1}\partial_j=0,\qquad Z_j=\ker\partial_j,\qquad B_j=\mathrm{im}\,\partial_{j+1}.
```

```math
B_j\subseteq Z_j,\qquad H_j(\mathcal C)=Z_j/B_j.
```

The [full equation registry](docs/canonical-equations.md) specifies each model and its hypotheses. The C36 model is a separate finite benchmark; its untwisted gauge construction is not interchangeable with the projectivity-twisted residual gauge model.

## Research status

| Layer | Result or objective | Evidence and limits |
| --- | --- | --- |
| Mathematical foundation | Cellular and algebraic identities; moment reconstruction and response distinction | [Formal statements and archived checks](formal/README.md); exact hypotheses matter |
| Finite canonical model | Twisted gauge constraints, neutral fluxes and charge-cost certificates | [Finite model archive](TFT_Finite_Canonical_Reproducibility.zip); model-specific finite results |
| Microscopic exchange | Constructive exchange, singlet selection in a specified benchmark | [Exchange archive](TFT_FM34_Exchange_Reproducibility.zip); analytical proof and computational certificates; Lean draft |
| C36 dynamics | Neutral-state counting and finite plaquette spectral certificates | [C36 archive](TFT_C36_Complete_Reproducibility.zip); full-size gap argument is analytical, not fully kernel-formalized |
| Calibration and renormalization | Conditional selection inequalities and finite matching | [Calibration](TFT_Calibration.pdf), [renormalized selection](TFT_Renormalized_Selection.pdf); not predictions of measured constants |
| Microscopic-to-physical bridge | Controlled effective descriptions and independent physical identification | [Canonical reference](docs/canonical-equations.md#physical-validation-and-open-problems); open |

A **mathematical theorem** concerns precise hypotheses. A **microscopic derivation** concerns a specified model. A **physical identification** requires independent evidence relating the model to observed quantities. One does not automatically imply the next.

## Reproduce the research

```bash
git clone https://github.com/BLZIX989/This-From-That.git
cd This-From-That
python3 scripts/check_repository.py
```

The integrity check verifies source hashes, archive provenance and the correspondence between preserved Lean sources and their archived reports. It does not run the Lean kernel.

For a fresh Lean check, install [Elan](https://github.com/leanprover/elan) and use the pinned Lean 4.19.0 / Mathlib revision:

```bash
cd formal/lean-4.19
lake update
lake exe cache get
bash verify.sh
```

The default verification target includes 13 source versions with archived checks. Two unverified drafts and the separate Lean 4.37.1 companion are excluded. Both versions of the core file are retained and checked independently. See [formal verification](formal/README.md) for scope and logs.

Python certificates are organized by their original experiment; see [computational instructions](computational/README.md). Exact and floating-point calculations are distinguished.

## Repository layout

```text
docs/                      Canonical equations, paper index, archived registries
formal/                    Lean sources, provenance, archived verification logs
  lean-4.19/               Pinned formal-check project
  companion/               Separate, unverified archived companion
computational/             Scripts, archived results and experiment provenance
scripts/                   Repository integrity checks
.github/workflows/         Reproducibility automation
```

Original PDFs, ZIPs, root Lean files and media remain at their existing paths to preserve citations and links. The organized directories expose selected contents of the original archives without substituting new research claims.

## Open research questions

- Establish controlled transfer from finite spin benchmarks to the full electronic Hamiltonian.
- Recover and test the original spin transporter; determine geometry selection without adding an unjustified term to the microscopic action.
- Derive normalized response coefficients and identify physical gauge, matter and gravitational observables.
- Establish locality-sensitive scaling and continuum limits, with independent empirical tests.
- Extend formal verification from finite statements to their remaining operator and analytical dependencies.

The project does not establish the continuum Yang–Mills mass gap, a complete derivation of the Standard Model or general relativity, or a unique physical microscopic universe.

## Citation

Use the [citation metadata](CITATION.cff) and cite a specific commit or archive when reporting a reproducible result. See [contributing guidelines](CONTRIBUTING.md). No software or manuscript license is asserted here.

**This From That** — Establish what follows from the rules, preserve what remains distinct, and test the bridge between mathematics and physical reality.
