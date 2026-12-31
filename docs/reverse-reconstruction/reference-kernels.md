# TFT-REV-001 reference kernel derivations

## Definitions and assumptions

Use real Minkowski coordinates with metric $\eta=\operatorname{diag}(-1,1,1,1)$, natural units $c=\hbar=1$, covector k and Fourier derivative $\partial\to ik$. These are reference conventions, not outputs of TFT. Assume a flat source-free background with zero effective cosmological constant for the graviton calculation, linear Maxwell theory, the two-derivative Einstein–Hilbert action with positive reduced Planck mass M, and a free relativistic scalar and Dirac principal operator. Interacting Yang–Mills reduces to the Maxwell principal symbol per generator about a trivial connection; this does not establish non-Abelian interactions or physical colored asymptotic states. Lower-order mass, background curvature, gauge-fixing, interaction and quantum corrections are excluded from the principal-symbol analysis. A common physical metric at the reference level is an input from the respective established continuum frameworks.

Let $q=k^T\eta k$, a be a covariant vector, h a covariant symmetric tensor, $u=h\eta k$ and $\tau=\operatorname{tr}(\eta h)$. Indices on solutions, sources and contractions are raised with η. The following numbered results are in a new branch-local namespace, not replacements for existing canonical equations.

### REV.01 — Maxwell variation and Ward identity

Starting with the action $-F_{\mu\nu}F^{\mu\nu}/4$, the quadratic Fourier symbol (suppressing complex conjugate pairing at −k) is represented by L = −(k aᵀ − a kᵀ)²_contracted/4. Expand the contraction to obtain −(q aᵀηa − (kᵀηa)²)/2. Vary a and remove the invertible −η factor to obtain

```math
P_1(k)a=q a-k(k^T\eta a).
\tag{REV.01}
```

Both $P_1(k)k=0$ and $k^T\eta P_1(k)a=0$ follow by cancellation using q. Thus gauge directions are annihilated and the source must satisfy its Ward constraint. This derivation applies to the specified Maxwell action, not arbitrary gauge-compatible actions.

### REV.02 — Linearized Einstein variation and Ward identity

Vary the Levi-Civita connection of η+h: $\delta\Gamma^\rho_{\mu\nu}=\tfrac12\eta^{\rho\sigma}(\partial_\mu h_{\sigma\nu}+\partial_\nu h_{\sigma\mu}-\partial_\sigma h_{\mu\nu})$. In a flat background $\delta R_{\mu\nu}=\partial_\rho\delta\Gamma^\rho_{\mu\nu}-\partial_\nu\delta\Gamma^\rho_{\mu\rho}$; subtract $\eta_{\mu\nu}\delta R/2$. Twice the linearized Einstein tensor in Fourier convention has the symbol

```math
P_2(k)h=q h-ku^T-uk^T+kk^T\tau
+\eta(k^T\eta h\eta k-q\tau).
\tag{REV.02}
```

The quadratic Einstein–Hilbert action after removing boundary terms is proportional to the Fierz–Pauli quadratic form −q tr(ηhηh)/2 + uᵀηu − (kᵀηhηk)τ + qτ²/2. Its variation with respect to a symmetric h yields −ηP₂η; off-diagonal coordinates carry a factor of two. This fixes the sign and confirms the independent variation. Under h → h+kξᵀ+ξkᵀ, u changes by k(ξᵀηk)+qξ, τ changes by 2ξᵀηk and the scalar kᵀηhηk changes by 2qξᵀηk. Substitution cancels every term. Likewise contraction with kᵀη cancels term by term. These are the linearized diffeomorphism and contracted Bianchi identities and necessitate a conserved tensor source.

### REV.03 — Unique reference gauge slices

At nonzero spatial momentum rotate coordinates so k=(−t,0,0,z)ᵀ with z≠0 and q=z²−t². Maxwell gauge fixing uses λ=−a₃/z to set a₃=0. If two gauge-related representatives obey this condition their λ difference is zero.

For Einstein gauge fixing use ξ₃=−h₃₃/(2z) and ξμ=−(h₃μ+kμξ₃)/z for μ≠3. Then h₃μ=0 in the new representative. Any residual transformation satisfies 2zξ₃=0 and then zξμ=0, hence is zero. This is a gauge slice for these Fourier modes, not a global spacetime gauge construction.

### REV.04 — Maxwell physical kernel theorem

Write the representative as (A,B,C,0)ᵀ. Direct substitution gives P₁a=(z²A,qB,qC,−tzA)ᵀ. The kernel condition is equivalent to A=0, qB=0, qC=0 since z≠0. Therefore for q=0 the gauge quotient has dimension two and for q≠0 it has dimension zero. All nonzero spatial directions are covered by spatial rotations. For k=(−t,0,0,0) with t≠0, temporal gauge sets a₀=0 and P₁ restricts to multiplication by −t² on spatial components, so there is no quotient kernel there either. Zero covector is excluded.

### REV.05 — Einstein physical kernel theorem

Write h in its unique slice with h₀₀=A, h₀₁=B, h₀₂=C, h₁₁=D, h₁₂=E, h₂₂=F, and h₃μ=0. Independent equations include

```math
\begin{aligned}
z^2(D+F)&=0,&z^2B&=0,&z^2C&=0,\\
z^2A-qF&=0,&qE&=0,&z^2A-qD&=0.
\end{aligned}
\tag{REV.05}
```

The remaining equations are multiples of those already listed: P₀₃=−tz(D+F), P₁₃=−tzB, P₂₃=−tzC, P₃₃=t²(D+F). From z≠0, B=C=0 and F=−D; summing the two diagonal equations gives 2z²A=0, then qD=qE=0. Conversely these conditions annihilate every equation. Thus for q=0 there are exactly two independent transverse traceless polarizations: D( e₁e₁ᵀ − e₂e₂ᵀ ) and E(e₁e₂ᵀ + e₂e₁ᵀ). Off cone the quotient is trivial. If the nonzero covector is purely temporal, temporal gauge removes h₀μ and the spatial equations require hᵢⱼ=δᵢⱼ tr(h_spatial); tracing gives tr=3tr and hence h=0. No characteristic kernel exists at a nonzero timelike covector. The proof concerns vacuum linearized theory, not the Hamiltonian constraints of full nonlinear gravity.

### REV.06 — Scalar and Dirac principal symbols

Vary the scalar action −(∂φ)²/2−m²φ²/2 to obtain the Klein–Gordon operator, whose principal characteristic condition is q=0; its massive finite-frequency dispersion is not the massless cone. For a Dirac principal operator $D(k)=\Gamma^\mu k_\mu$ with $\{\Gamma^\mu,\Gamma^\nu\}=2\eta^{\mu\nu}\mathbf1$, symmetrizing gives $D(k)^2=q\mathbf{1}$. For q≠0 D is invertible. On a nonzero null k choose l with k·l≠0. Since D(k)²=0, im D(k)⊆ker D(k). For v in the kernel, D(k)D(l)v=2(k·l)v, proving the reverse inclusion. In four complex Dirac dimensions rank and nullity therefore equal two. This is a principal-symbol result; it does not identify chiral matter representations, mass or couplings. For finite masses compare the full Dirac pole, not merely this characteristic identity.

### REV.07 — Physical inertia and residue

For scalar and transverse Maxwell variables with canonical normalization the physical quadratic Lagrangian has inertia I=1 and gradient matrix C=I in natural units. For the Einstein–Hilbert action (M²/2)∫√−g R, the transverse traceless tensor Lagrangian is M²/8 times [dot hᵢⱼ dot hᵢⱼ − ∂ₖhᵢⱼ∂ₖhᵢⱼ]. In the above unnormalized plus/cross coordinates, sum over i,j yields twice the norm D²+E², so I_TT=(M²/2)1₂ and C_TT=I_TT. This convention follows from the second variation; rescaling the field rescales inertia and sources together. For a positive I and a positive definite spatial metric with common cone, C^{ij}=I c_*² g^{ij}, so

```math
I^{-1/2}C^{ij}I^{-1/2}=c_*^2g^{ij}\mathbf1 .
\tag{REV.07}
```

For a canonically conjugate source and a free quadratic bosonic propagator $[I((\omega+i0)^2-|\mathbf{k}|^2)]^{-1}$, the residue in the variable ω² is $I^{-1}$; at a positive simple ω pole it is $I^{-1}/(2|\mathbf{k}|)$. These are different normalizations. A microscopic response must carry its own source overlaps; field normalization alone cannot be inferred from pole positions. Fermionic first-order time derivatives cannot be assigned the bosonic inertia formula without a separately justified reduction.

### REV.08 — Nonselection counterexample

Two independent local stable scalar fields in a preferred frame with kinetic coefficients 1 and gradient coefficients 1 and 4 have positive Hamiltonians and distinct squared propagation speeds 1 and 4. Energy positivity and translation invariance alone do not imply REV.07 across all sectors. This is not a counterexample to a theory that assumes a single Lorentz group acting with a common metric; it identifies the additional assumption that must emerge microscopically. Nonselection of the common cone by positivity is a mathematical obstruction to the inference, not evidence nature forbids a single law. Sharing a cone also does not equate interactions, masses or coupling strengths.

### REV.09 — First spectral interface: positive inverse response

For a fixed Hermitian bosonic probe, stationary ground state and the connected response, assume a positive measure on ω≥Δ>0 and integrability of ∫2/ω dμ. Use a Euclidean frequency convention

```math
\chi_E(x)=\int\frac{2\omega}{\omega^2+x}\,d\mu(\omega),
\qquad x=\nu^2.
\tag{REV.09a}
```

Then $S_0=\int(2/\omega)\,d\mu$ and $S_1=\int(2/\omega^3)\,d\mu$. The gap gives S₁≤S₀/Δ², and dominated convergence gives $\chi_E(x)=S_0-xS_1+O(x^2)$ for x near zero (the next integral is bounded by S₀/Δ⁴). If S₀>0, inversion gives

```math
\chi_E(x)^{-1}=S_0^{-1}+x\frac{S_1}{S_0^2}+O(x^2).
\tag{REV.09b}
```

The inverse slope is strictly positive when S₁>0. For matrix-valued response, assuming nonzero finite-dimensional physical source space, S₀ positive definite and finite moments, the inverse slope is $S_0^{-1}S_1S_0^{-1}$ by differentiating the inverse; this is positive semidefinite and positive definite if S₁ is. Consequently a microscopic connected spectral response offers a well-defined candidate inverse kernel. Different contact terms, projection and source conventions may change its coefficients. A finite gapped response Taylor expansion is not the expansion of a gapless continuum pole; the order of limits and uniform bounds must be proved, and massless poles require separate extraction. This is a conditional bridge, not a microscopic determination of I or C.

## Earliest common interface

Fix the existing microscopic constrained Hamiltonian H_h, its actual vacuum Ω_h, gauge-neutral source map O_{s,h}, physical quotient, refinement maps and energy/time/length units before looking at the resulting coefficients. Derive the spectral measures or matrix response with the existing G3CM.008–012 and BRIDGE-014 hypotheses, identify isolated poles with positive source weight, independently extract low-momentum inverse-kernel coefficients, and compare to REV.01–07. A pole's tensor rank and Ward identity must match independently of its normalized dispersion. Require uniform errors and limits; do not insert a consensus flow that forces the desired answer. If different sectors retain different cones under an admissible refinement, that is a legitimate negative result. Only a quantitative, calibrated surviving mismatch or prediction tied to an operational observable could support a physical test.

## Sources

Particle Data Group, 2024 review [Electroweak Model and Constraints on New Physics](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-standard-model.pdf), for the reference electroweak theory and its calibrated inputs. J. F. Donoghue, [General Relativity as an Effective Field Theory: The Leading Quantum Corrections](https://arxiv.org/abs/gr-qc/9405057), for the domain of low-energy gravitational effective theory. CODATA 2022, [Recommended Values of the Fundamental Physical Constants](https://physics.nist.gov/cuu/pdf/JPCRD2022CODATA.pdf), for the frozen numerical reference values in the input register. The algebra above is derived explicitly rather than attributed to a new published theorem. All reference model assumptions remain separate from TFT microscopic postulates.

## Inherited formal interfaces

The merged `formal/lean-4.19/invariant-governance/ReferencePrincipal.lean` independently establishes Maxwell gauge nullity, complete non-null Maxwell pure gauge kernel, wave support, and the Clifford square identity. `ReverseGRSM.lean` supplies Ward factorization, scalar Ward converse, conditional soft coupling, anomaly arithmetic and neutral mass matrix results. `SpectralMatching.lean` supplies finite positive weighted spectral moment implications; `MatrixMatching.lean` and `Dispersion.lean` supply existing matching criteria. REV extends the reference work with a full explicit axial-slice reduction, a directly varied Einstein symbol, physical source normalization and conditional analytic spectral interface. The independently replayed scalar-algebra lemmas are local coordinate bridges and not asserted as ten distinct new scientific theorems. The UG files are not copied or modified. The verifier checks independent .lean sources; importing a separately checked UG file into REV would require a shared compiled module organization, which is intentionally not introduced here.
