# Historical Polyakov derivation and canonical reconciliation

## Source record

The following author-provided archival texts were inspected in the ChatGPT
Library on Dec. 30, 2026. They are source references, not files imported into
the Git repository. The new Python and Lean source is newly authored
repository-root material, with its own hashes; it is not represented as
verbatim archive code.

| Original source | Location | Implementation / scope |
| --- | --- | --- |
| Worldcomplex_Volume_4.pdf, Library libfile_8c095a2dfa5c81918a22080f4aa9b613 | PDF pages 82–85, sections 51–58, Eqs. (274)–(295) | Supplied face charts and metric, centered incidence stencil (278–279), action (282), Weyl (283–285), Gram (286), stress and trace (291–295). Curved target interpolation and embedding derivative (288–290) not implemented. |
| Foundations_of_Unified_Physics_TFT_Revision_2.pdf, Library libfile_a15b5f419bc48191b9e928224e512b79, version 2 | PDF pages 295–298, chapter 17, Eqs. (54)–(64), Theorems 17.1–17.2 | Affine triangles, auxiliary metric, on-shell area identity on positive conformal branch. The link admissibility criterion and general conditional area convergence are source obligations, not implemented or formally proved here. |
| TFT_Finite_Dirac_Worldcomplex_REVTeX.tex, Library libfile_add22df866688191801e1029d7e03119 | lines 2563 onward, WP.169, WP.171–173, DFP.2–4 | Original semi-discrete graph action and Hamiltonian; exact Laplacian switch and potential jump implemented. The coupled Hamiltonian WP.173 is an explicitly enlarged model, not the current canonical Hamiltonian. |

The historical Lorentzian face action is
`S = -T/2 sum_f A_f sqrt(-det h_f) h_f^{AB} gamma^f_AB`,
with `gamma^f_AB = G_mu_nu d_A X^mu d_B X^nu`.
The historical Euclidean conformal-gauge (space-discrete, time-continuous)
action WP.169 is
`S_E = (T/2) integral d tau [a dot X^T dot X + X^T L_G X/a]`.
It has momentum `p = Ta dot X` and the Legendre Hamiltonian WP.171
`H_P = p^T p/(2Ta) + T X^T L_G X/(2a)`.
Here a is spatial length; the symbol a in FM.18 is a hopping energy and
must not be identified with it. The current implementation's T is
worldsheet tension, not the hopping operator T in FM.17.

For the historical switch ab,bc,cd to ac,bc,bd, take u=e_a-e_d and
v=e_c-e_b. Then `L_new-L_old=-uv^T-vu^T` and
`Delta V_P=(T/a)(X_a-X_d) dot (X_b-X_c)` (WP.172).
The test computes both sides independently using the original graph code.
The Lean scalar polynomial statement is the summand of this identity.
No transition amplitude or tension is inferred from the switch.

## Compatibility with the current finite canonical equations

The authoritative reference is [canonical-equations.md](../canonical-equations.md).
Existing identifiers are not replaced, and no new term is added to FM.18.

| Canonical locus | Compatibility and outstanding implication |
| --- | --- |
| FM.01–04 / B.2–3 | Ordinary incidence supports oriented edge differences and two-chain boundary closure. It does not select a manifold, coordinates, or timelike directions. The benchmark supplies a chart and triangles, rather than extracting them from tetrahedral projectivity. |
| FM.05–13 | The twisted V4 gauge map and Gauss projector are kept separate from ordinary chart derivatives. No claim is made that embedding variables are physical gauge-invariant canonical observables; demonstrate the dictionary commutes with the gauge action before identifying them. |
| FM.14–19 | H(a)=H_E+H_U+aT, restricted to im Pi, remains untouched. WP.173 is a historical enlarged graph-plus-embedding Hamiltonian, not a consequence of this fixed-complex operator. |
| FM.20–22 | Canonical unitary state evolution and its variational principle are not the independent classical worldsheet variation; derive an effective action using a specified projection and initial state. |
| FM.23–24, FM.34–36 | Spectral and Feshbach response are possible mechanisms to calculate a stiffness or tension, not evidence that either already has the worldsheet value. Define an invariant probe and compute a controlled derivative expansion. |
| B.42–43 and GRSM.B01–04 | A correspondence map, controlled continuum residual and independent observable are required before physical identification. Geometry supplied in the benchmark is not reconstructed from the microscopic model. |

## Exact finite variation and tests

Let h be symmetric and nondegenerate with the stated signature, s=+1
(Euclidean) or -1 (Lorentzian), and A>0 the reference chart measure. The
covariant stress tensor in the source convention is
`Theta = T(gamma - h tr(h^-1 gamma)/2)`.
The inverse metric derivative is
`delta S = s A sqrt(|det h|) Theta:delta(h^-1)/2`.
The covariant derivative is obtained from
`delta(h^-1)=-h^-1 delta h h^-1`.
The exact independent derivative of the covariant expression uses
d=det h, N=h_11 gamma_00 - 2 h_01 gamma_01 + h_00 gamma_11 and
`delta S = (s T A/2) sqrt(|d|) (delta N/d - N delta d/(2d²))`.
The inverse direction is independently checked by differentiating
`tr(k gamma)/sqrt(|det k|)` for k=h^-1. A symmetric off-diagonal
coordinate represents both matrix entries.

For lambda>0, det(lambda h)=lambda² det h and
sqrt(|det(lambda h)|)=lambda sqrt(|det h|). The stress trace vanishes
identically and the tensor is unchanged by rescaling. The stress equation
requires gamma proportional to h with ratio equal to half the trace.
Eliminating h gives the Nambu–Goto density when gamma is nondegenerate
and the relative conformal factor is positive; the negative branch is
not silently included. Lean checks the normalized algebra over the reals;
the Python rational tests independently check actual face action and
metric directional derivatives. Full Fréchet differentiation, finite
diffeomorphisms, quantum Weyl anomaly, moduli and BRST are not verified.

## Continuum and microscopic acceptance gates

The exact refinement runs preserve a supplied flat reference domain. The
Euclidean and Lorentzian conformal examples and the Euclidean nonconformal
example test signed action consistency, not a dynamical solution of the
embedding or metric equations. A uniform nondegeneracy margin, controlled
interpolation, signature compatibility and a shape-regular sequence are
needed for the general area theorem; the nonlinear examples are not
assertions of everywhere nondegenerate immersion. A generic continuum
limit from the canonical graph family remains unproved.

The missing microscopic map must take a state or history of the canonical
model into an admissible oriented two-complex, embedding and effective
target/auxiliary metric, respecting the physical projector. Test vertex
links and orientations instead of relying on boundary-of-boundary alone:
three triangular faces sharing one edge satisfy the chain identity but
do not form a two-manifold. Derive a stiffness/tension using an independent
gauge-invariant response or effective action and estimate the remainder
as the microscopic scale changes. Only then compare continuum observables,
including propagation/constraints, to independently validated data. This
gate prevents the archived conditional action from being used as its own
microscopic premise.
