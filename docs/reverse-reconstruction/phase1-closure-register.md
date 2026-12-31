# Phase I — Functional/geometric completion register

Scope: the supplied Full Physical Recovery Roadmap starts with REV-001–004 and identifies unfinished functional and geometric formalization. Its master program is not registered as completed in this branch; the supplied full roadmap will be added when Phase I meets its completion gate, as requested. REV.41–49 are supplementary equation/result IDs under those same four checkpoints, not new checkpoint numbers. REV-005 remains a Phase II checkpoint.

| Checkpoint | New certified dependencies | Remaining kernel-level obligations | Status |
|---|---|---|---|
| REV-001 | Hilbert quadratic Fréchet derivative; interval first variation and weak integration by parts; mixed derivatives and local Abelian curvature | Multi-dimensional Maxwell/Dirac/linearized-Einstein actions, test-function fundamental lemma, gauge quotient and principal symbols in actual functional spaces; spectral measure differentiation and source-limit hypotheses | Extended; open |
| REV-002 | Local non-Abelian derivative commutator in a normed algebra; metric variation primitives | Global gauge and spin bundles, spinor covariant derivative, chiral representation/operator construction, complete nonlinear current and stress functional variations and Ward identities | Extended; open |
| REV-003 | Actual variational primitives plus exact representation arithmetic and conditional Fermi scale enclosure | Full Higgs multiplet/Yukawa/gauge action on specified field spaces, functional Hessian and mass/vertex extraction, flavor degeneracies; quantum matching belongs to Phase II onward | Extended; open |
| REV-004 | Inverse field derivative, local Koszul identities and first Bianchi, true manifold shift Jacobi | Global Lorentz metric and Levi-Civita connection, full Riemann symmetries and differential/contracted Bianchi, volume density and EH plus GHY variation on manifolds with boundary, differentiable ADM functionals and Poisson-bracket closure | Extended; open |

## Acceptance gates in dependency order

1. Establish suitable function spaces, derivative operators, test functions and integration by parts/the fundamental lemma; define each independent physical field and boundary/gauge variation, not arbitrary algebraic placeholders.
2. Construct bundle geometry and provide existence as well as uniqueness of the Levi-Civita connection; derive torsion, curvature symmetries, Bianchi identities; verify global transformation laws and Lorentz signature restrictions.
3. Build the specified reference actions and obtain actual functional derivatives, equations of motion, Noether identities and physical stress/current vertices. Fermionic variation must respect the appropriate algebra; not all field components are unconstrained real scalars.
4. Formalize the nonlinear Einstein and boundary variations, then the ADM Legendre transform, differentiable smeared generators and their Poisson algebra with field-dependent structure functions under explicit regularity/boundary assumptions.
5. Crosswalk every theorem to REV.01–40, preserving the distinction between exact finite controls, analytic continuum results and kernel-checked full functional statements. Independently check the physical interpretation, units, explicit inputs, and negative results.

This is a reference-physics formalization gate, not a demand to prove experimentally chosen parameters from the SM/GR themselves. Do not claim mathematical closure of an unresolved theorem of physics, or Phase I completion merely because a finite surrogate verifies. A nondegeneracy test, numerical comparison, or mathematical identity in an imported library alone does not establish the microscopic map. No new GCI milestone; no forced agreement.

## Evidence for this increment

- REV.41–49: [derivations](phase1-functional-geometry.md); [source](../../formal/lean-4.19/rev-phase1/FunctionalGeometry.lean); [Lean report](../../formal/logs/rev-phase1-functional-geometry.log).
- 23 reported theorem declarations kernel-checked locally with Lean 4.19.0 and Mathlib revision `c44e0c8ee63ca166450922a373c7409c5d26b00b`; each depends only on the permitted axioms `propext`, `Classical.choice`, `Quot.sound`. One nonfatal tactic-style warning retained.
- 38 passing exact/computational controls with SymPy 1.14.0: [script](../../computational/rev-phase1/certificate.py), [JSON](../../computational/rev-phase1/results.json), [replay](../../computational/rev-phase1/verification.log). These include exact rational error calculations around actual binary64 evaluations. No claim all computations are machine-proof certificates.
- [PyR@TE generation attempt](../../computational/rev-phase1/pyrate-generation.log): missing h5py; the user subsequently added h5py source on main, preserved in the merge. Its isolated offline build was attempted and failed at metadata generation because Cython was unavailable. The archived generated gauge functions were successfully replayed independently.
- Cumulative totals: 49 numbered result IDs, 177 exact/computational checks and 87 kernel-verified declarations (64 inherited and 23 new); theorem declarations include supporting lemmas and are not 87 distinct physical results.
- Main baseline commit `cbbe8f440ecf939779c7cc26a71d3f0228204e41`; earlier REV.01–40 proof sources and original manuscript preserved. Markdown math delimiters normalized for GitHub; no previous equation identifiers changed.

## Independent Einstein–scalar ADM supplement (PR 36)

The canonical REV.01–49 results remain unchanged. P1-ADM.01–05 are provisional identifiers, separate from the unavailable other-session chart/Bianchi/RGE extension. The other branch still pointed at merged main `a0f79cabfaba653869f3c3dc55a714cdaf7a5b10` when inspected; no unpushed artifacts could be recovered from the available workspace or Library search. Do not duplicate or count them. See [derivations](adm-matter-boundary.md), [formal source](../../formal/lean-4.19/rev-p1-adm/MatterConstraints.lean), [actual scoped Lean log](../../formal/logs/rev-p1-adm-matter-constraints.log), [certificate](../../computational/rev-p1-adm/results.json) and [verification record](verification-p1-adm.md).

New evidence: actual weighted interval scalar path derivative and weak boundary variation; local and integrated scalar bracket identity; analytic coupled Einstein–scalar constraint algebra for closed slices or supported fields; exact spatial boundary differentiability obstruction with a nonzero lapse-weighted compensating surface term. This does not finish the earlier manifold EH/GHY, global bundle or general functional-Poisson kernel obligations. Phase I remains open. Cumulative verified baseline plus independently scoped supplement: 49 canonical result IDs plus five provisional results, 232 computational checks, 96 kernel-checked declarations (nine new). Do not count the unavailable work or register the 60-checkpoint roadmap yet.

## Einstein–Yang–Mills supplement (draft PR 37)

[P1-YM.01–06](yang-mills-adm.md) derive the classical canonical Yang–Mills Gauss constraint, ordinary versus covariant spatial generators, nonzero off-shell curvature/Gauss corrections, stress response and the total Einstein–Yang–Mills deformation algebra. Actual local Fréchet derivative and curvature transformation, invariant SU(2) pairing and finite cancellation kernels are verified in [Lean](../../formal/lean-4.19/rev-p1-ym/YangMillsConstraints.lean), with [actual compiler report](../../formal/logs/rev-p1-ym-constraints.log). The 103 exact controls include nonzero bracket and backreaction witnesses. The newly added Gauss and gauge-modular notes on main are retained and hash-registered; no derivation of modular entropy or physical Newton constant is asserted. 49 canonical results plus 11 provisional supplement results; 335 cumulative exact/computational checks and 108 kernel-verified declarations. These are result/declaration counts, not the 60-checkpoint roadmap. Global bundle and manifold functional formalization, chiral/charged matter, general boundary charge algebra and quantum closure remain open. See [verification](verification-p1-ym.md). No Phase I closure.


## Chiral tetrad supplement (draft PR 38)

[P1-CH.01–06](chiral-tetrad-adm.md) extends the verified Yang–Mills predecessor by local tetrad and spin-lift identities, chiral projectors, Grassmann primary constraints and Dirac reduction, charged Gauss and spatial frame moment maps in a split chart, and fermionic stress and spin-current variations. The 279 exact controls and 15 kernel-checked local declarations extend the cumulative counts to 614 and 123, respectively; 49 canonical result IDs and 17 provisional supplement IDs. The global spin structure, full coupled graded functional algebra, independent-connection reduction, boundary charges and quantum anomalies remain open. The choice of torsion-free versus independent connection is a physical reference-action input. No new GCI milestone or Phase I closure is asserted. See [verification](verification-p1-chiral.md).


## Forward scalar bridge supplement (draft PR 39)

[TFT-RTR-EW-001](rtr-ew-001.md) derives a conditional collective Hessian criterion, radial self-interaction obstruction and local split-chart rotation/normal-deformation interface. Forty new exact controls and 12 kernel-checked local algebra declarations; no full graded constraint closure, continuum Higgs identification or microscopic selection. The canonical REV IDs and prior Phase I closure obligations are unchanged.
