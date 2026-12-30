# TFT-BRIDGE-005 — Electronic scalar alignment and geometric mixed response

Author: Keith Blaze. Dec. 30, 2026. Baseline: cd07b70fe9b2e497d9a6f68236f9da747b314c11.

Read the [full proof manuscript (PDF)](../../manuscripts/bridges/TFT_BRIDGE_005_Electronic_Source_Map.pdf), [LaTeX](../../sources/latex/bridges/TFT_BRIDGE_005_Electronic_Source_Map.tex), [proof register](bridge-005-proof-register.csv) and [exact calculations](../../computational/bridge-005/README.md). GRSM.T06–T12 extend T01–T05; they do not renumber FM, B, EX, SA or the older GRSM-B series. ES.01–10 are local equation labels. The 26-obligation map remains authoritative for physical acceptance tests.

## Electronic source construction and strict finite-temperature alignment

On the half-filled FM.18 physical sector, fix the identity-spin transporter and the original external electronic link phase. One normalized invariant spinor is

```math
b_{x\alpha s}=\tfrac12\sum_{f\in\alpha}c_{xfs},\quad
\{b_{x\alpha s},b^\dagger_{y\gamma t}\}=\delta_{xy}\delta_{\alpha\gamma}\delta_{st}.
```

There are six flag orbits, each containing four flags, at each base site. Gauge translation permutes summands; the CAR follows from disjoint support. Linear spinor operators change total number, so use source bilinears that preserve both number and the exact Gauss projector. The spinor is in the existing spin factor, not yet a weak-isospin representation.

Two external spinors of fixed norms give rank-one projectors P_i and discrepancy s=1-|H_q^dagger H_l|²/(r_q r_l). Choose positive energy weights k_q,k_l. J=k_q P_q+k_l P_l has eigenvalue difference h with h²=(k_q+k_l)²-4k_q k_l s. Couple its centered traceless matrix to the same spin at every flag; the source vanishes when both weights vanish. The reference at fixed nonzero aligned weights is biased. A global spin rotation yields H_s=H(a,theta)-hM, with M total spin projection. This realizes a finite, gauge-admissible shared-source dictionary without changing the zero-source canonical model.

The entire projected Gibbs partition is a finite sum Z=sum_m Z_m exp(beta h m), with Z_m=Z_-m. Fully polarized states are physical (the local residual permutation is even), have zero atomic energy and hopping annihilates them. Their weights are exactly one. Hence Gamma_s=2 beta k_q k_l <M>/h>0. At h=0 it is 2 beta² k_q k_l <M²> >0, by analytic dependence on h². This holds for arbitrary finite hopping in the specified transporter benchmark, not just second-order exchange.

At a=0 the spin/number resolved local identity and nonidentity V4 character traces are

```math
A(t,x)=[u+t(x+x^{-1})+ut^2]^{24},\quad
B(t,x)=[u^2-t^2(x^2+x^{-2})+u^2t^4]^{12}.
```

Here u=exp(-beta U/2), x=exp(beta h/2), and t is the number fugacity. The paired-flag minus sign follows from the signed permutation of singly occupied fermions. D_0=(A+3B)/4 and D_chi=(A-B)/4. Apply the original FM.12 electric-character sum, with the appropriate D at each vertex, and extract [t^(24N)]. Setting t=x=1 recovers FM.28 exactly. On the archived 16-mode two-cell benchmark, a full independent signed-Fock enumeration produces 3,270 physical states out of 12,870 at half filling. With u=1/2,z=exp(-beta kappa)=1/3,x=2, the exact Z=312259/256 and <M>=725070/312259. At x=1, Var(M)=6484/3823. These are parameterized finite certificates, not measured constants.

## Nonselection and contact terms

Independent orbit sources are independently rotatable at zero hopping: they give exactly zero scalar discrepancy derivative. The shared and split source dictionaries obey the same microscopic gauge constraints and agree at zero source, yet differ in their alignment. Thus gauge admissibility alone cannot select a physical doublet dictionary.

For the homogeneous spin source the finite electronic Gamma(h) is asymptotically linear as h→+infinity, whereas SA.05 of the auxiliary Gaussian model is at most a negative quadratic because R has a strictly positive lower bound. Both functions are real analytic on the real line. Equality on a nonempty open interval, even with positive constant scales and additive constants, contradicts these asymptotics. This rejects exact functional identification of this dictionary, not all candidate microscopic reductions, nonlinear reparametrizations or local effective matching.

For a base phase direction theta_e=theta v_e, each spin sector is even in theta by entrywise conjugation. Write K_m=partial_theta²(-log Z_m) at theta=0 and p_m=Z_m exp(beta h m)/Z. The exact electronic mixed response is

```math
\Gamma_{s\theta\theta}|_0=-\frac{2\beta k_q k_\ell}{h}\operatorname{Cov}_{p}(M,K_m).
```

This contains the diamagnetic contact, via GRSM.T05: H_s=2 k_q k_l M/h, H_s theta=H_s theta theta=0, H_theta=i a sum v_e(A_e-A_e^dagger), H_theta theta=-a sum v_e²(A_e+A_e^dagger). Gradient phases are removed by the original site-number unitary; all static mixed responses vanish on a tree even when Gamma_s>0.

Lifted orbit occupation is preserved by atomic factors and the physical projector. Every traced hopping monomial has balanced lifted-edge flow. With fewer than r hops, r the cover girth, the circulation must be zero. This extends the Bridge 003 static exclusion from the atomic band to the entire finite Gibbs trace. At fixed N, use the trace Hölder bound, B=96N, M_*=12N, b=beta |a|B and S_r(b)=sum_(j>=r) j² b^j/j!. The endpoint-safe estimate is

```math
|\Gamma_{s\theta\theta}|\le12 k_q k_\ell(\beta M_*)^2 e^b S_r(b).
```

The full proof is in ES.08. This bound is finite-volume, not uniform in N.

## A nonzero first coefficient on the five actual FM geometries

The phase-sensitive Taylor coefficient of total order r in the inverse temperature comes only from T^r. At beta=0, full twisted rank eliminates every nonidentity gauge translation from the trace over link configurations. For each fixed configuration the signed-Fock trace is a coefficient of det(I+t exp(+/- zeta/2) exp(u K)), with zeta=beta h and K the spinless flag hopping matrix. The log determinant gives L_j=(t partial_t)^j log(1+t).

Let F=24N, D=(1+t exp(zeta/2))^F(1+t exp(-zeta/2))^F, and Q_r(zeta) be [t^F]D(L_r(t exp(zeta/2))+L_r(t exp(-zeta/2))) divided by [t^F]D. Let W_v be minus the second phase derivative of the uniform link-average one-particle Tr K^r at zero phase. At fixed finite N and fixed a≠0, U,kappa,k_q,k_l and s,

```math
\boxed{\lim_{\beta\downarrow0}
\frac{\Gamma_{s\theta\theta}}{k_q k_\ell a^r\beta^{r+2}}
=-\frac{2 W_v}{r!}Q_r''(0).}
```

The remainder in the unnormalized mixed derivative is O(beta^(r+3)). In particular, the result is about sufficiently high temperatures, not a claim about beta=1 or the ground state. The full derivation and exact rational coefficient recurrence are in ES.09.

For each selected base edge, enumerate its length-r lifted simple cycles. The mean number of fixed flags in each cycle is 4/|image| if identity is in its affine V4 holonomy image, and zero otherwise. This accounts for correlations from repeat visits to the same base link. The exact weight is 2r times the sum over unoriented cycles of this mean multiplied by the square of the signed net base-edge traversals.

| N | Lifted girth | Edge (zero-based labels) | W_v | Leading normalized coefficient |
|---:|---:|---|---:|---:|
| 600 | 10 | (22,27) | 8640 | +0.205873507830 |
| 1198 | 8 | (600,602) | 96 | -0.018459214487 |
| 2394 | 8 | (600,602) | 96 | -0.018455800146 |
| 4786 | 8 | (600,602) | 96 | -0.018454091157 |
| 9570 | 8 | (600,602) | 96 | -0.018453236206 |

The 600-cell has 360 unit-flow cycles with mean fixed flags one and nine double-flow cycles with mean fixed flags two. The four seam graphs each have six unit-flow cycles with mean fixed flags one. Exact fractions in [flux results](../../computational/bridge-005/flux_results.json) establish the signs; displayed values are rounded. Two independent signed-Fock ring traces test the determinant coefficient and its second spin derivative at r=4 and 6. All five topology results and twisted rank-zero kernels were recomputed using actual archived projectivities, rather than inferring dimension or curvature from graph degree.

This establishes a geometry-sensitive sign change in the finite electronic source family at selected directions. It does not prove a universal gravitational coefficient, same-edge bulk subtraction across topologies, convergence, weak mixing or the physical electromagnetic charge.

## Disposition and proposed Bridge 006

GRSM.B02 (joint source dictionary) advances but is partial. GRSM.B15 (physical electronic two-doublet source, normalized alignment) stays open; this candidate source is explicit but does not independently identify q/l or physical weak representations, and it fails exact SA.05 functional matching. GRSM.B22 remains a finite derivative theorem and receives an explicit nonzero application. The loop calculation informs GRSM.B03/B04, but provides no uniform continuum estimate or dynamical geometry selection. No other physical obligation is promoted.

The next finite task is an orbit-resolved source calculation using distinct electronic channels linked to the archived pair-source vertices. Derive their mixed transport and contact terms, evaluate leading loop weights for all relevant edges and vary the original transporter and geometry. Seek a locality-sensitive estimate and a rigorous finite-temperature sign interval; do not use a chosen external source coefficient as a physical prediction. If a map s=delta_phys/(G r_q r_l) is independently established, the static density coefficient is Gamma_s/(beta V_phys G r_q r_l). Its conversion still requires physical volume, time, scalar normalization, representation and renormalization data. The isolated logarithm in c_R does not provide the missing matching datum.
