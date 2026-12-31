# TFT-RTR-EW-002 — Microscopic interaction curvature and atomic source obstruction

Continuation of [EW.02](rtr-ew-001.md), reconciled against main `f479503c5e5a55f1f76374094b3ff6f673ddddad`. No change to FM.18 or its parameters. The archived physical four-flag, one-link, half-filled comparator (identity spin transporter) is the same as COSMO-028. It is not the 24-flag continuum model or a physical Higgs doublet.

## EW.07 — Exact extraction on the full ground branch

Let the unchanged Hamiltonian be $H=H_U+H_E+aT$ and use the archived physical occupation-imbalance source $Q=(N_y-N_x)/2$. For a component $W\in\{H_U,H_E,aT\}$ introduce a *diagnostic* scale $t$ in $H_t=H+(t-1)W$, and source $H_t-JQ$. At $t=1$ no dynamics has changed. For a simple isolated ground branch define $E_t(J)$, $\phi=-\partial_J E_t$, $\chi=\partial_J\phi>0$, $\Gamma_t=E_t(J)+J\phi$. Differentiation at fixed $\phi$ cancels the implicit $J$ derivative. Consequently

$$
\partial_t\Gamma_t(\phi)=\langle W\rangle_{t,\phi},\qquad
\Gamma_t''(\phi)=\chi_t(\phi)^{-1},
$$

$$
\boxed{K_W=-\partial_\phi^2\langle W\rangle
=\frac{\partial_t\chi_t}{\chi_t^2}\bigg|_{t=1,\phi=0}.}
$$

The equality is on the full ground family, not the restricted product-state family of EW.02. For the imbalance, cell exchange fixes the Hamiltonian components and reverses $Q$, so $J=0$ corresponds to $\phi=0$ near a simple symmetric ground branch. Positive $K_W$ means that component lowers the curvature; it is not sufficient for an instability.

Using $R=(H-E)^{-1}$ on the orthogonal complement of the normalized ground state $\psi$, $v=(Q-\langle Q\rangle)\psi$, $w=Rv$, and $e_W=\langle W\rangle$, we have $\chi=2\langle v,w\rangle$, $\psi_t=-R(W-e_W)\psi$ (parallel gauge), and

$$
\partial_t\chi=4\operatorname{Re}\langle (Q-\langle Q\rangle)\psi_t,w\rangle
-2\langle w,(W-e_W)w\rangle.
$$

This follows by differentiating the projected resolvent equation; terms parallel to $\psi$ vanish against $w$. Uniform scaling of all three terms gives $\Gamma_{tH}(\phi)=t\Gamma_H(\phi)$, hence

$$
\boxed{\sum_W K_W=-\chi^{-1}.}
$$

Thus the exact finite equilibrium Legendre curvature is positive where invertible. It cannot itself be the negative restricted Hessian of EW.02.

## EW.08 — Atomic source obstruction and first nonzero virtual response

At $a=0$ the half-filled atomic ground band has one electron per flag and zero electric energy. $Q$ commutes with $H_U+H_E$ and is zero on the entire band. In the fixed-total-number two-cell system, each excess electron at one cell entails one hole at the other, so $H_U\ge U|Q|$. For $|J|<U$ the band stays the ground band and $\chi_{\rm at}=0$. No inverse local susceptibility exists for this source. The original EW.02 instability criterion cannot be evaluated by pretending otherwise.

For the opposed fully polarized neutral atomic reference with four flags at each cell, a single hopping direction gives four orthogonal virtual states, each with two Hubbard defects. The relative signed V4 projector has neutral squared norm 1 and excited squared norm 3 per direction, checked using the actual signed Fock states. With $d=J_y-J_x$, the diagonal second-order Feshbach matrix element is

$$
E^{(2)}(d)=-a^2\sum_{\epsilon=\pm1}
\left[\frac{1}{U+\epsilon d}+\frac{3}{U+\kappa+\epsilon d}\right],
$$

$$
C=-\partial_d^2 E^{(2)}(0)=4a^2\left[U^{-3}+3(U+\kappa)^{-3}\right]>0
$$

for $a\ne0,U,\kappa>0$. Its two-source susceptibility matrix is $C\begin{pmatrix}1&-1\\-1&1\end{pmatrix}$; the uniform charge direction is null. This is a restricted diagonal second-order matrix element, **not** the ground eigenvalue of the degenerate atomic effective operator. No claim of a controlled thermodynamic limit or global gap.

## EW.09 — Numerical full-branch extraction

The original signed gauge projection was replayed at its archived dimensionless controls $U=\kappa=1,a=0.3$. The fixed-eight-fermion physical sector has dimension 3270. Binary64 results (not interval-certified eigenvalues, not measured quantities):

| Quantity | Numerical value |
|---|---:|
| $\chi$ | 0.672509211728137 |
| $\chi^{-1}$ | 1.486968479480475 |
| $K_{H_U}$ | -3.148694549899386 |
| $K_{H_E}$ | -1.045956321145013 |
| $K_{aT}$ | 2.707682391563967 |

The homogeneity identity residual is about $4.3\times10^{-14}$; ground Ritz residual about $4.9\times10^{-14}$; source linear solve residual about $1.4\times10^{-12}$. The independent finite difference of hopping-scale susceptibility derivative differs from the response derivative by $1.6\times10^{-8}$. Numerical diagnostics do not constitute a rigorous gap or machine-precision physical prediction.

## EW.10 — Acceptance gates

The next calculation must identify a bosonic, spin- and internal-representation-resolved source family from FM.18 with nonzero atomic susceptibility, or derive a properly restricted collective chart after diagonalizing the degenerate exchange operator. The full equilibrium Legendre transform must not be reused for the EW.02 restricted instability test. Compute mixed spatial source responses and higher vertices before attempting a Higgs identification; the continuum/refinement, weak doublet/hypercharge, electroweak and GCI gates remain open.

## Reproduce

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python computational/rtr-ew-002/certificate.py --check computational/rtr-ew-002/results.json
(cd formal/lean-4.19 && lake env lean rtr-ew-002/InteractionCurvature.lean)
sha256sum -c docs/reverse-reconstruction/SHA256SUMS
```

[Exact/numerical certificate](../../computational/rtr-ew-002/results.json), [Lean](../../formal/lean-4.19/rtr-ew-002/InteractionCurvature.lean), [kernel log](../../formal/logs/rtr-ew-002-interaction-curvature.log), [LaTeX](../../manuscripts/reverse-reconstruction/TFT_RTR_EW_002.tex), [PDF](../../manuscripts/reverse-reconstruction/TFT_RTR_EW_002.pdf). Lean verifies the inverse-response derivative and finite scalar algebra, not the spectral hypotheses or numerical eigensolves.
