# TFT–MID–001G — Uniform low-energy cluster multiplicity

Jan. 1, 2027. Analytical extension of MID-D–F for the **same** CAL.524 radial-affine 16-cell standard-reference operator (one standard copy); no modification of FM.14–19. The new result is an all-resolution upper bound on the 16th ground-shifted eigenvalue, not a lower spectral gap.

## Theorem (MID.001G.01–07)

Write `K_m=A_m(β_m I−B_m)`, with `A_m>0`, and `ρ_m=P_m/r_m`. The MID-D graph has degree four and adjacent center distance at most `C/m`. MID-E excludes a fixed neighborhood of the nonalternating coarse arcs in the ground marginal, and MID-F provides commuting spatial lifts of G and the site-local quaternionic antiunitary Θ with Θ²=−I. Their consequence is that, for all sufficiently large m, there exists a constant D independent of m and A_m such that

\[
\lambda_{16}(K_m)\le D A_m/m^2,
\qquad
N_m([0,D A_m/m^2])\ge16.
\]

Eigenvalues are ordered increasingly with complex multiplicities, one-based. Here and below all statements concern the standard block, not the original interacting half-filled Hamiltonian.

1. **Orbit cover.** By MID-E/F there is a compact subset K outside the fixed excluded neighborhood with μ_m(K)→1. Each point of K has at least eight distinct G-orbit images. Choose a ball U around each point and a slightly larger ball V so that eight chosen translates of V have mutually separated closures. A finite subcover by L such U exists; choose real Lipschitz cutoffs f supported in V, equal to 1 on U and in [0,1]. Let ℓ be the maximum Lipschitz constant and d>0 the minimum separation of the eight support closures across this finite cover. For fine m, some U has μ_m(U)≥1/(2L). Averaging over an orthonormal ground basis gives a normalized ground vector ψ with ||fψ||²≥1/(2L).

2. **Ground-state localization.** MID.001E.22 and degree four give the exact identity and upper bound

\[
\langle f\psi,K_m f\psi\rangle
=A_m\sum_{\{x,y\}}(f_x-f_y)^2\operatorname{Re}\langle\psi_y,W_{yx}\psi_x\rangle
\le 2A_m C^2\ell^2/m^2.
\]

Consequently u=fψ/||fψ|| has Rayleigh quotient at most D A_m/m², D=4LC²ℓ². D is existential, not numerically calibrated.

3. **Quaternionic multiplicity.** Θ acts site-locally, commutes with K_m and preserves the support. The two normalized vectors u and Θu are orthogonal because Θ²=−I. They have equal energy and zero cross energy: the skew bilinear form ⟨Θv,w⟩ together with self-adjointness and ΘK_m=K_mΘ implies ⟨Θu,K_m u⟩=0. Thus their two-dimensional span has precisely that Rayleigh quotient for every unit vector.

4. **Eight disjoint trial doublets.** Transport the doublet by each of the eight commuting spatial lifts. Their supports are separated by at least d and, when C/m<d, no graph edge joins two supports. Hence all 16 vectors are mutually orthonormal and cross energy between distinct supports is exactly zero by nearest-neighbor locality. Every unit vector in the resulting 16-dimensional trial space has Rayleigh quotient ≤D A_m/m². The min–max principle proves the theorem.

5. **Consequences.** For ground rank r_m<16 the interval (0,D A_m/m²] contains at least 16−r_m excited eigenvalues counted with multiplicity. In particular, rank four forces at least twelve, and rank ≤12 forces at least four. If A_m/m²→0 along such a sequence, the first positive standard reference eigenvalue tends to zero. If A_m/m² is bounded, the low cluster is bounded in energy, with no lower bound on these excited levels or their coordinate-source overlap. By MID-F Clifford reduction the analogous reduced operator has at least four eigenvalues in the closed cluster window. Under MID-E eventual standard selection the reference conclusion holds in each of the two standard copies; full neutral multiplicities double (without excluding other isotypes from the closed window unless their energy separation is separately controlled).

6. **Physical boundary.** This proves a low-cluster multiplicity bound and a subquadratic-scale gap obstruction; it does **not** prove eventual simplicity, fixed strictly positive-energy source weight, infrared susceptibility control, interacting response, a causal cone, a physical clock or a Millennium problem. A mode count is not a nonzero spectral residue. At candidate A_m/m²→D₀>0 the next obligation is to bound the low-energy coordinate-source spectral weight (or directly certify a fixed positive window) without assuming the desired gap. REC–002N/Q/R/T remain parallel interacting obligations.

[Equation registry](../../../registers/mid/001g-equation-register.csv) · [Exact finite trial-space illustration](../../../reproducibility/mid-001g/replay.py) · [Dependencies](dependency-register.csv). The example is a synthetic cycle with quaternionic fibers, not an eigensolve of CAL.524. No Lean certificate or fresh remote verification is claimed for this theorem.
