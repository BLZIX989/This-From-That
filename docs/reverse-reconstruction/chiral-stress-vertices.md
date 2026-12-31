# TFT-REV-002 — Full chiral and stress vertices: reference reconstruction

December 31, 2026. Continuation of TFT-REV-001 at commit `11cf76a1d74a3fc9b0a324ed88762304981471de`. Research checkpoint; not a microscopic derivation or an experimentally complete SM+GR theory.

## 1. Assumptions and order

Use REV.01–09, the canonical invariant-governance baseline, and the established reference gauge algebra as inputs. The mathematical order here is representation space → invariant tensors → anomaly coefficients → charge constraints → global kernel → covariant derivative → reference interaction and metric-source vertices → Ward checks → microscopic matching obligations. The Lie algebra, representation multiplets, number of observed families, locality, single Lorentz metric, kinetic terms and dynamical field content are **reference physical inputs**, not consequences of REV.09. No microscopic coupling is fitted. Natural units ℏ=c=1; metric η=diag(−1,1,1,1); hypercharge convention Q=T₃+Y, integer compact U(1) weight y=6Y, no GUT-rescaled g₁. All coefficients below are exact. The anomaly formulas are the standard perturbative triangle coefficients up to nonzero common normalization; the index/descent theorem, anomaly cancellation for arbitrary global bundles and quantized interacting correlation functions are separate obligations. We retain the UG ReverseGRSM algebra and derive stronger conditional implications, without changing any of its declarations.

## 2. REV.10 — Representation and anomaly register

Use all left-handed Weyl fermions in one minimal generation; right-handed physical particles are represented by their left-handed conjugates.

| Field | SU(3) | SU(2) | dimension | Y | y |
|---|---|---|---:|---:|---:|
| Q | 3 | 2 | 6 | 1/6 | 1 |
| uᶜ | anti-3 | 1 | 3 | −2/3 | −4 |
| dᶜ | anti-3 | 1 | 3 | 1/3 | 2 |
| L | 1 | 2 | 2 | −1/2 | −3 |
| eᶜ | 1 | 1 | 1 | 1 | 6 |
| H (complex scalar) | 1 | 2 | 2 | 1/2 | 3 |

There are 15 Weyl components per minimal generation, not 15 Dirac fields. Write the independent *continuous* hypercharges as q,u,d,l,e and Higgs hypercharge h. With trace normalization Tr(TᵃTᵇ)=δᵃᵇ/2 in the defining representation, the SU(3) cubic coefficient is 2−1−1=0: complex conjugation reverses the cubic trace and preserves the quadratic trace. In the SU(2) fundamental the symmetric cubic trace is zero by {σᵃ,σᵇ}=2δᵃᵇ I. Mixed products with only one nonabelian generator vanish by tracelessness. Scalar multiplets do not enter chiral triangle anomalies. The remaining anomaly equations are

```math
\begin{aligned}
A_{33Y}&=2q+u+d=0,\\
A_{22Y}&=3q+l=0,\\
A_{\mathrm{grav}^2Y}&=6q+3u+3d+2l+e=0,\\
A_{YYY}&=6q^3+3u^3+3d^3+2l^3+e^3=0.
\end{aligned}\tag{REV.10}
```

Each integer in the sums counts the untraced color or weak components. Substitution of y=(1,−4,2,−3,6) makes each sum exactly zero; multiplying charges by 6 does not affect vanishing. For conventional spin spacetime and the SU(2) doublet/singlet representation set the usual Witten global-anomaly parity is even: 3+1=4 doublets. The standard global-anomaly theorem is invoked, not proved from the residue arithmetic. Repetition of a complete family preserves these tests; they do not select the observed number of families. Other global forms and non-spin structures require separate checks.

## 3. REV.11 — Conditional charge reconstruction without assuming Higgs hypercharge

A color singlet can contract a 3 with an anti-3; the weak doublets contract via the invariant alternating tensor or the Hermitian pairing. The three nonzero Yukawa *types* QHuᶜ, QH†dᶜ, LH†eᶜ (suppressing the weak contractions and spinor indices) require

```math
q+h+u=0,\qquad q-h+d=0,\qquad l-h+e=0.\tag{REV.11a}
```

Thus u=−q−h, d=−q+h and e=h−l. The weak mixed anomaly gives l=−3q. Substituting into the mixed gravitational coefficient yields l+h=0. Hence

```math
\boxed{(q,u,d,l,e,h)=q(1,-4,2,-3,6,3).}\tag{REV.11b}
```

The remaining two anomaly coefficients vanish identically on this line (2−4+2=0 and 6−192+24−54+216=0). Conversely all charges on this line obey the specified Yukawa and anomaly equations. This is stronger than imposing h=3q by convention: under the stated matter and interaction assumptions it is implied. The all-zero charge solution is included; a nontrivial compact U(1) action and its normalization are additional input. Choosing h=1/2 gives q=1/6, but no electric coupling or absolute normalization is dynamically selected by this equation. UG ReverseGRSM already proves the anomaly-only nonzero-q branches; without the Yukawa assumptions, q=0 allows arbitrary u=−d with l=e=0. Thus anomaly freedom alone does not give the one-line theorem.

## 4. REV.12 — Sterile neutrino changes the solution space

Extend the representation set by nᶜ, an SU(3)×SU(2) singlet of initially undetermined hypercharge n. Suppose that the additional Yukawa type LHnᶜ is present, so l+h+n=0. The same mixed weak condition now yields

```math
\boxed{(q,u,d,l,e,n,h)=(q,-q-h,-q+h,-3q,3q+h,3q-h,h).}\tag{REV.12a}
```

Both the mixed gravitational and cubic coefficients include n, and both vanish identically for every q,h in this two-dimensional real solution space. For example, the cubic quark terms give −18qh², while the lepton terms including n give +18qh². In the same left-handed convention, define the reference vectors
Y_SM=(1/6,−2/3,1/3,−1/2,1,0,1/2) and B−L=(1/3,−1/3,−1/3,−1,1,1,0). Then

```math
Y=2hY_{\mathrm{SM}}+(3q-h)(B-L).\tag{REV.12b}
```

This is an exact statement about infinitesimal charges, not about the lattice of characters of a compact U(1). A compact group requires commensurate charges in one normalization; it does not remove all alternatives. If an invariant bare Majorana bilinear nᶜnᶜ is further required, 2n=0 implies h=3q, restoring the minimal line with n=0. A sterile state and its Yukawa/Majorana interactions are *not* being asserted as measured properties or added to the TFT action. This is a nonuniqueness control: matter assumptions and allowed interactions are indispensable in a reverse deduction of charges.

## 5. REV.13 — Global gauge-group alternatives

For the minimal normalized table, let ω₃=exp(2πi/3). A transformation acting trivially must have its SU(3) and SU(2) factors in the centers: triviality on the color anti-triplet dᶜ and on the Higgs doublet implies each respective defining-representation matrix is a scalar. Triviality on eᶜ then implies the U(1) phase has sixth power one. Write a∈Z₃, b∈Z₂, r∈Z₆ for an element (ω₃ᵃI₃,(−1)ᵇI₂,exp(2πir/6)). On triality t, weak doublet parity w and integer U(1) weight y its phase is exp[2πi(2at+3bw+ry)/6]. The table imposes

```math
2a+3b+r\equiv 0,\quad 4a+2r\equiv 0,\quad
3b+3r\equiv 0\pmod 6.\tag{REV.13a}
```

The second equation implies a≡r mod 3; the third implies b≡r mod 2; these suffice for the first and every table entry. Therefore the common kernel is exactly ⟨(ω₃ I₃,−I₂,exp(iπ/3))⟩$\cong$Z₆. The finite enumeration and the Lean theorem independently verify all 36 candidate triples. The subgroups of this cyclic group have orders 1,2,3,6. Within connected compact global forms obtained by central quotient of the specified product at this charge normalization, each acts consistently on these local multiplets:

```math
G_\Gamma=\frac{SU(3)\times SU(2)\times U(1)}{\Gamma},
\qquad \Gamma\le\mathbb Z_6.\tag{REV.13b}
```

The fully faithful action on the displayed local fields has quotient Z₆, but local field transformations do not fix the spectrum of allowed line operators, principal bundles or topological sectors. These are physically distinguishable global definitions, not four unrelated Lie algebras. No global-form selection by microscopic TFT is claimed.

## 6. REV.14 — Construct covariant transport and local interactions

Choose Hermitian generators Tᵃ; Pauli/2 for SU(2), Gell-Mann/2 for SU(3). For a conjugate representation use −Tᵃ*; for singlets use zero. Exact matrix multiplication verifies Hermiticity, tracelessness, normalization, closure and the conjugate representation. For the defining bases the commutator coefficients are fᵃᵇᶜ=−2i Tr([Tᵃ,Tᵇ]Tᶜ).

```math
\mathcal A_\mu=g_sG_\mu^AT_c^A+gW_\mu^aT_w^a+g'B_\mu Y,
\quad D_\mu=\partial_\mu-i\mathcal A_\mu,
\quad \mathcal F_{\mu\nu}=i[D_\mu,D_\nu].
\tag{REV.14a}
```

For a field Φ→UΦ, covariance D'Φ'=UDΦ fixes the inhomogeneous connection law $\mathcal A'_\mu=U\mathcal A_\mu U^{-1}-i(\partial_\mu U)U^{-1}$. For U=1+iΩ to first order, δA=∂Ω+i[Ω,A]; the exact symbolic doublet test varies both Φ and its derivative. Curvature follows by applying the commutator to a test field: ∂μAν−∂νAμ−i[Aμ,Aν]. The independent direct-product factors commute. For each nonabelian factor using canonically normalized components Fᵃ=∂Aᵃ−∂Aᵃ+g fᵃᵇᶜ AᵇAᶜ, set F=F₀+gC. The conventional kinetic density −FᵃFᵃ/4 fixes the cubic and quartic terms −g F₀·C/2 and −g² C·C/4. These are derived from curvature and the reference action, not from the gauge algebra alone. The Abelian factor has no such pure-gauge cubic/quartic term.

For scalar Φ the minimally coupled density −(DΦ)†DΦ expands (Lorentz indices contracted with η):

```math
-\partial\Phi^\dagger\partial\Phi
+i(\partial\Phi)^\dagger\mathcal A\Phi
-i\Phi^\dagger\mathcal A\partial\Phi
-\Phi^\dagger\mathcal A^2\Phi .\tag{REV.14b}
```

In a fixed component, the two-gauge-field Hessian is −gₐg_b Φ†{Tₐ,T_b}Φ (and the full contracted version carries the spacetime metric). This is the scalar seagull/contact term, which is missed by using first currents alone. The Weyl kinetic density is first order, so it yields a single gauge insertion gₐ times the generator and a Weyl spin matrix; conjugate reps give the correct opposite charges. In four-component notation the vertex is gₐ γ^μ(Tₐ,L P_L+Tₐ,R P_R) with projectors P_L,R=(1∓γ⁵)/2, after assembling the appropriate Weyl fields. The exact certificate tests projectors and their Clifford intertwining. The absence of a fermion two-gauge seagull in the minimal first-order kinetic term does not remove other interaction or metric contact terms.

## 7. REV.15 — Electroweak chiral vertices

Given the reference Higgs doublet, take a nonzero neutral vacuum v/√2 and g,g'>0. The mass term from its covariant kinetic density gives the neutral block $\frac{v^2}{4}\begin{pmatrix}g^2&-gg'\\-gg'&g'^2\end{pmatrix}$; its zero/massive eigenvectors are already Lean-checked in UG ReverseGRSM. Define $s_W=g'/\sqrt{g^2+g'^2}$, $c_W=g/\sqrt{g^2+g'^2}$, $e_{\rm EM}=gs_W=g'c_W$. The orthogonal fields are W³=s_W A+c_W Z and B=c_W A−s_W Z. Direct substitution gives

```math
gW^3T_3+g'BY=e_{\rm EM} A Q+
\frac{g}{c_W}Z(T_3-s_W^2Q),\qquad Q=T_3+Y.\tag{REV.15a}
```

With W±=(W¹∓iW²)/√2, T±=T¹±iT², the charged current is g(W⁺T⁺+W⁻T⁻)/√2. It acts on left doublets and not on right singlets. Physical right-handed fields have the opposite charge of the conjugate Weyl table entry. For up, down and charged lepton, the Yukawa charge relations with h=1/2 imply equal photon charges of the two chiralities. The Z coefficients differ because T₃ does.

| Physical field | Q | T₃,L | T₃,R | Z coeff. L (units g/c_W) | Z coeff. R (units g/c_W) |
|---|---:|---:|---:|---:|---:|
| u | 2/3 | 1/2 | 0 | 1/2−(2/3)s_W² | −(2/3)s_W² |
| d | −1/3 | −1/2 | 0 | −1/2+(1/3)s_W² | (1/3)s_W² |
| ν | 0 | 1/2 | absent | 1/2 | absent |
| e | −1 | −1/2 | 0 | −1/2+s_W² | s_W² |

Hence vectorlike U(1)_EM and chiral weak exchange coexist without equalizing the sectors. The color vertex is g_s γ^μT_c^A on both physical quark chiralities, absent for leptons. Standard generation mixing inserts the mismatch of unitary up/down flavor rotations in the charged current; no value of this matrix has been calculated. Charged and neutral tree masses obey m_W²=g²v²/4 and m_Z²=(g²+g'²)v²/4 with photon mass zero. Couplings, v, Yukawa matrices and mixing remain calibrated inputs; exact electroweak parameter and radiative reconstruction is the next phase. These formulas are reference interaction operators, not TFT predictions.

## 8. REV.16 — Scalar gauge Ward and source normalization

Let p,p' be contravariant Fourier momenta, k=p'−p, P=p'+p; contraction uses η. Set a=p², b=p'², d=p·p'. The minimally coupled scalar one-current vertex with the overall conventional i factor stripped is J^μ=e_EM P^μ, with inverse scalar kinetic polynomial a+m² (the common overall propagator sign is a source convention). Then

```math
k_\mu J^\mu=e_{\rm EM}(p'^2-p^2)
=e_{\rm EM}[(p'^2+m^2)-(p^2+m^2)].\tag{REV.16}
```

It is zero between equal-mass shell states. Off-shell conservation is **not** k·J=0; the difference of inverse propagators is required. A matrix-valued nonabelian source requires the representation generator and full gauge identities, not just the scalar equality. This is a tree identity, not a derivation of the renormalized quantum Slavnov–Taylor identities.

## 9. REV.17 — Metric source and scalar stress Ward

Define stress by T_{μν}=−2(−g)^(−1/2) δS_m/δg^{μν}. With g=η+κ_g h, inverse metric variation −κ_g h^{μν}, the first metric response of the matter action is $\frac{\kappa_g}{2}\int h_{\mu\nu}T^{\mu\nu}$. If the Einstein–Hilbert term uses 1/(16πG), canonical linear-graviton normalization is κ_g=√(32πG). This numerical strength is inherited from the reference action, not predicted.

For a minimally coupled real scalar $S=-\tfrac12\int\sqrt{-g}(g^{\mu\nu}\partial_\mu\phi\partial_\nu\phi+m^2\phi^2)$, use $\delta\sqrt{-g}=-\tfrac12\sqrt{-g}g_{\mu\nu}\delta g^{\mu\nu}$. The Hilbert tensor is $\partial_\mu\phi\partial_\nu\phi-\tfrac12g_{\mu\nu}[(\partial\phi)^2+m^2\phi^2]$. Fourier differentiation with respect to two scalar modes (one incoming, one outgoing) yields the stripped insertion

```math
V_0^{\mu\nu}(p',p)=p'^\mu p^\nu+p^\mu p'^\nu-
\eta^{\mu\nu}(p'\cdot p+m^2).\tag{REV.17a}
```

Contract with k using k·p'=b−d, k·p=d−a. The two momentum coefficients reduce independently to b+m² and −(a+m²), so

```math
\boxed{k_\mu V_0^{\mu\nu}=(p'^2+m^2)p^\nu-(p^2+m^2)p'^\nu.}\tag{REV.17b}
```

On shell p²=p'²=−m² this vanishes; at equal momenta the insertion is 2p^μp^ν. The tensor equation, not just its scalar coefficient proxy, has been checked with finite four-component sums in Lean.

## 10. REV.18 — Fermionic stress and current

Keep η=−+++; for this massive Dirac calculation choose γ with {γ^μ,γ^ν}=−2η^{μν}; this is obtained from the REV.06 massless Clifford convention by multiplying generators by −i. Define slash(p)=−γ^μ η_{μν}p^ν so that slash(p)²=−p² and S⁻¹(p)=slash(p)−m has mass shell p²=−m². This fixes the usual positive-energy spinor convention with plane wave exp(iη_{μν}p^μx^ν). Exact 4×4 matrices verify the relation and projectors.

The electromagnetic tree vertex obeys −k_μe_EM γ^μ=e_EM[S⁻¹(p')−S⁻¹(p)]. In a reference minimally coupled Dirac action the symmetrized derivative in the tetrad/Belinfante stress has on-shell expression −i barψ(γ^μ↔D^ν+γ^ν↔D^μ)ψ/4 in this Fourier convention; terms proportional to the Dirac equations are omitted only for external on-shell legs. Its stripped derivative insertion is

```math
V_{1/2}^{\mu\nu}=\tfrac14(\gamma^\mu P^\nu+\gamma^\nu P^\mu),\qquad
k_\mu V_{1/2}^{\mu\nu}=
\tfrac14[-\operatorname{slash}(k)P^\nu+\gamma^\nu(b-a)].
\tag{REV.18}
```

Between external bar u(p') and u(p) the first term vanishes since the two Dirac equations give the same mass; the second vanishes by equal virtuality. For the standard free normalization bar uγ^μu=2p^μ, forward insertion gives 2p^μp^ν. The exact Clifford contraction is not a proof of the full off-shell tetrad variation, spin connection, gauge-fixed ghost identities, or an interacting quantum graviton vertex. Those require EOM/contact/spin terms and a separate renormalized treatment.

## 11. REV.19 — Gauge field stress and current

From −√(−g) F_{μν}F^{μν}/4, varying the two inverse metrics and volume gives T^{μν}=F^{μρ}F^ν{}_{ρ}−g^{μν}F²/4. For a color-neutral leading-order gauge-field mode, with contravariant column vectors p,a and p',a' let F=p aᵀ−a pᵀ, G=p'a'ᵀ−a'p'ᵀ. The cross term, as a matrix with both indices up, is

```math
V_1=F\eta G^{\mathsf T}+G\eta F^{\mathsf T}
-\tfrac12\eta\operatorname{tr}(\eta F\eta G^{\mathsf T}).
\tag{REV.19a}
```

The trace vanishes in four dimensions. Let E_F=pᵀηF and E_G=p'ᵀηG (the Fourier Maxwell equations). Expansion, or applying the algebraic Bianchi identity to each wedge, gives the exact polynomial identity

```math
\boxed{k^{\mathsf T}\eta V_1=E_G\eta F^{\mathsf T}-E_F\eta G^{\mathsf T}.}\tag{REV.19b}
```

The cross Ward follows when both Maxwell equations hold. The linearized free Yang–Mills tensor has the same per-color structure; nonlinear field strengths supply further interaction insertions. Pure-gauge shifts a→a+λp leave F unchanged and likewise for G. At equal momenta with p²=0 and p·a=0, for a'=a and a²=1 this is 2ppᵀ. The Ward constraints on the total interacting stress are not conservation of every component in isolation: matter can exchange energy and momentum with gauge fields. Diffeomorphism invariance of the common action implies total on-shell covariant conservation (after integrating by parts); the full interacting local identities must retain exchange and Euler–Lagrange terms.

## 12. REV.20 — Conserved stress is not uniquely determined by Ward identities

The generally covariant coupling −ξ∫√(−g) R φ²/2 vanishes in the flat background but changes the metric derivative by the flat improvement ξ(η^{μν}□−∂^μ∂^ν)φ². For a Fourier insertion at k, absorb the external scalar normalization into its coefficient, obtaining

```math
\Delta V^{\mu\nu}=\xi(k^\mu k^\nu-\eta^{\mu\nu}k^2),\qquad
k_\mu\Delta V^{\mu\nu}=0.\tag{REV.20a}
```

The latter is an identity without using a mass shell. For k=(0,1,0,0) its 00 component equals ξ, so ξ=0 and ξ=1 give different conserved stress vertices. Exact symbolic and Lean four-component tests prove transversality and the witness. The improvement is invisible in the forward limit and in contraction with a transverse traceless polarization, yet changes generic off-shell metric response. Thus even common cones, correct free poles and stress conservation cannot select the metric source functional or its curvature coupling. This does not add a ξ term to the original microscopic action; it specifies a family of admissible reference stress couplings that a microscopic reconstruction must distinguish.

## 13. Matching gate: separate gauge and stress insertions

Let a source-dependent effective action Γ_micro[Φ,A,g] be obtained from the original Hamiltonian, constrained physical state, and source map with declared scaling. At a suitable reference background, the mixed derivatives

```math
\left.\frac{\delta^3\Gamma_{\rm micro}}{\delta A_\mu^a\delta\Phi\delta\bar\Phi}\right|_0,
\qquad
\left.\frac{\delta^3\Gamma_{\rm micro}}{\delta g_{\mu\nu}\delta\Phi\delta\bar\Phi}\right|_0
\tag{REV.20b}
```

must reproduce the sector-specific vertices above after physical projection, pole/residue extraction and normalization. Species for which Φ is real or bosonic use the corresponding conjugate/real variation. Four-point contact vertices (e.g. scalar seagull, metric–gauge contacts) have their own identities. The metric insertion is defined via common variation, not by equating an internal gauge generator with stress. A calibrated G or a chosen source redefinition is not a derivation of universal metric coupling. REV.09 provides a candidate two-point inverse kernel; it does not fix these three-point derivatives or their improvements. Establish uniform continuum limits before identifying these kernels with interacting physical fields.

## 14. Verification and limits

The companion certificate reproduces exact charge and central arithmetic, generator identities, classical gauge covariance and contact terms, electroweak vertex matrices and scalar, spinor, gauge and improvement Ward contractions. The Lean source formalizes the linear and cubic charge equations, exact finite center kernel, vertex coefficient algebra and explicit four-component stress and improvement identities. It is not claimed to formalize the full field-space variational calculus, topological/global anomalies, quantum chiral fermion measure, interacting BRST, Yang–Mills quantum field theory, or a nonperturbative continuum limit. These are separate dependency nodes. No new physical parameter is calculated from microscopic invariants; the derived ratios are conditional reference consequences. No GCI advancement.

## References and conventions

- Particle Data Group, J. Erler and A. Freitas, [Electroweak Model and Constraints on New Physics (2024)](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-standard-model.pdf), reference multiplets, couplings and electroweak structure.
- D. Tong, [Line Operators in the Standard Model](https://arxiv.org/abs/1705.01853), JHEP 07 (2017) 104, global quotient and line-operator alternatives.
- E. Witten, [An SU(2) anomaly](https://doi.org/10.1016/0370-2693(82)90728-6), Phys. Lett. B 117 (1982) 324–328, parity restriction on conventional SU(2) doublets.
- J. F. Donoghue, [General Relativity as an Effective Field Theory: The Leading Quantum Corrections](https://arxiv.org/abs/gr-qc/9405057), reference gravitational EFT regime (not a UV-complete construction).
- TFT-REV-001 reference kernels and merged UG ReverseGRSM, ReferencePrincipal, SpectralMatching and MatrixMatching: inherited conditional mathematical interfaces and explicit limitations.
