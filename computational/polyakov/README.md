# Polyakov action: exact variable-metric benchmark

This directory preserves the original fixed-weight Euclidean graph benchmark
and adds an independently specified facewise classical action. It implements
the archived Polyakov derivation, not a derivation of strings from the
canonical gauge–fermion Hamiltonian. See [the source crosswalk](../../docs/polyakov/source-crosswalk.md).

Run from the repository root:

```sh
python3 computational/polyakov/polyakov_discrete.py
python3 computational/polyakov/test_worldsheet.py
python3 computational/polyakov/convergence.py > /tmp/polyakov-results.json
cmp /tmp/polyakov-results.json computational/polyakov/convergence-results.json
```

The Python standard library is sufficient (Python 3.11 or newer). All
certificate arithmetic is rational, including spatial and temporal chart
increments. Exact action evaluation requires a rational positive square root
of the absolute metric determinant. The mathematical identities in the Lean
module apply to arbitrary real nondegenerate symmetric two-by-two metrics,
not just rational square determinants. The finite target metric is constant,
diagonal with entries +1 or -1; the face action can also take any supplied
symmetric induced Gram matrix. The worldsheet metric is an independent input
per face; the test suite differentiates both covariant and contravariant
metrics, including off-diagonal components, and checks exact stress traces,
Weyl invariance, metric stationarity and rejection of invalid metrics.

For an affine triangle or supplied face stencil, write its chart measure as
A, its auxiliary metric as h, its induced metric as gamma and its tension as
T > 0. The action is s T A sqrt(|det h|) tr(h^(-1) gamma)/2,
where s = +1 for Euclidean and -1 for Lorentzian. The historical Lorentzian
stress convention is T_ab = T(gamma_ab - h_ab tr(h^(-1) gamma)/2);
the Euclidean benchmark uses the same normalized tensor. Contracting with a
symmetric variation includes twice the off-diagonal term. The covariant
variation uses delta(h^(-1)) = -h^(-1) delta(h) h^(-1). The independent
derivative uses the determinant/adjugate quotient, rather than the stress
implementation. No finite difference tolerance is used.

The refinement driver measures exact action error on a fixed unit square
with 2n² affine triangles and n = 2, 4, 8, 16, 32, 64. In the Euclidean
conformal experiment X=(x²,y²), the continuum action is 4/3 and error is
1/(3n²). In the Lorentzian experiment X=(x,y²), the continuum signed action
is -7/6 and absolute error is 1/(6n²). This embedding degenerates at y=0;
it is an action consistency experiment, not a timelike area convergence
certificate. The affine timelike rectangle X=(x,y) is tested separately and
has action -1 and stationary stress. The third experiment chooses a genuinely
nonconformal metric h=diag(1+x,1/(1+x)) sampled at strip midpoints,
X=(x+x²/2,y²); the continuum action is 7/4 and error is 1/(4n²).
All three errors decrease by exactly four on doubling n. These are
manufactured examples with prescribed embeddings and metrics, not a generic
convergence theorem or evidence of dynamically selected worldsheets.

The historical graph-switch test independently compares the finite Laplacian
update and the potential jump from WP.172 against the existing graph
implementation. The graph switch is not the hopping operator in FM.17.
The original four-corner stencil is retained as a distinct function; the
refinement implementation uses affine triangles as in Revision 2, chapter 17.

The new Lean source is in
[Worldsheet.lean](../../formal/lean-4.19/polyakov/Worldsheet.lean).
Its actual dependency reports are archived in
[polyakov-worldsheet.log](../../formal/logs/polyakov-worldsheet.log).
Use the repository's pinned Lean 4.19.0/Mathlib setup and `bash verify.sh`
in `formal/lean-4.19` to recheck it alongside the other registered sources.
The formal module covers local real algebra and the square-root scaling law;
it does not formalize functional differentiation, manifold admissibility
or the continuum limit.
