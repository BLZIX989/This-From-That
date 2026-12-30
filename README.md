# This From That

### A finite mathematical research program for the emergence of physical law

**Unity without degeneracy — constructive mathematics, microscopic dynamics, and physical reconstruction**

> The unifying principle of everything is unified in its rules, precisely so that the universe can remain diverse in its outcomes.

**Author:** Keith Blaze  
**Research snapshot:** December 30, 2026  
**Status:** Active research; finite mathematical results established, physical identification in progress.

## Overview

*This From That* (TFT) investigates whether an explicitly specified finite relational quantum system can generate the structures that describe observable physics: geometry, gauge constraints, matter interactions, spectral response, thermodynamics, and effective gravitational and field dynamics.

The objective is not to assume that these structures are identical. It is to derive the relationships between them from a common microscopic specification, determine the conditions under which those relationships hold, and identify precisely where additional mathematical or empirical input is required.

```math
\boxed{\text{Unification}\neq\text{Uniformity}}
```

TFT distinguishes three levels of scientific claims:

| Level | Meaning |
| --- | --- |
| **Mathematical theorem** | A conclusion follows from precisely stated mathematical hypotheses. |
| **Microscopic derivation** | A quantity or operator is computed from the specified finite dynamics, with controlled assumptions. |
| **Physical identification** | A microscopic or effective quantity is matched to an independently measured physical observable. |

A theorem at one level does not automatically establish the next.

## Contents

- [Foundational architecture](#foundational-architecture)
- [Finite canonical model](#finite-canonical-model)
- [Microscopic exchange and dynamical selection](#microscopic-exchange-and-dynamical-selection)
- [Spectral reconstruction and unity without degeneracy](#spectral-reconstruction-and-unity-without-degeneracy)
- [Real-time and thermodynamic reconstruction](#real-time-and-thermodynamic-reconstruction)
- [Finite-resolution quantum dynamics](#finite-resolution-quantum-dynamics)
- [Observational equivalence and nonselection](#observational-equivalence-and-nonselection)
- [Geometry and electromagnetic alignment](#geometry-and-electromagnetic-alignment)
- [Research status and proof campaign](#research-status-and-proof-campaign)
- [Reproducibility](#reproducibility)
- [Physical validation and open problems](#physical-validation-and-open-problems)
- [Citation and license](#citation-and-license)

## Foundational architecture

The defining specification is a tuple of six mathematical objects (B.1):

```math
\boxed{
\mathfrak M=
\bigl(\mathcal C,\mathcal H_{\mathrm{kin}},
\mathcal U,\mathcal A,H,\rho_0\bigr)
}
```

| Object | Role |
| --- | --- |
| $\mathcal C$ | Finite cellular topology and incidence structure |
| $\mathcal H_{\mathrm{kin}}$ | Kinematical Hilbert space |
| $\mathcal U$ | Unitary symmetry and gauge representation |
| $\mathcal A$ | Specified observable algebra |
| $H$ | Microscopic self-adjoint Hamiltonian |
| $\rho_0$ | Initial state or preparation |

The historical relational construction preserves the elementary resource transformation and its exact invariants:

```math
\begin{aligned}
\mathcal B &: (ab,bc,cd)\longleftrightarrow(ac,bc,bd),\\
\delta\mathbf d&=\delta\mathfrak p=\delta\beta_1=0,\\
H_N&=(1+\eta)M_N-B_N.
\end{aligned}
```

This historical graph Hamiltonian is distinct from the finite gauge–fermion realization below; their full microscopic equivalence is a separate proof obligation.

The organizing principles of the research are

```math
\begin{aligned}
\delta S&=0 &&\text{variational dynamics},\\
K&\succeq0 &&\text{spectral stability},\\
\partial_{k-1}\partial_k&=0 &&\text{topological consistency},\\
S&=S_{\mathrm{TD}}^{\mathrm{SK}} &&\text{effective real-time formulation}.
\end{aligned}
```

The fourth relation is an effective-action reconstruction target, not a claim that every closed finite Hamiltonian is fundamentally irreversible.

```mermaid
flowchart TD
    A[Microscopic configurations] --> B[Admissible transformations]
    B --> C[Relational interactions]
    C --> D[Gauge and physical constraints]
    D --> E[Effective operators and spectral measures]
    E --> F[Connected response and noise]
    F --> G[Finite-resolution reconstruction]
    G -. controlled approximation .-> H[Effective physical dynamics]
    H -. independent validation .-> I[Physical identification]
```

Solid arrows organize existing constructions; dotted arrows identify additional approximation and validation obligations. The diagram is a research dependency map, not a proof of universal emergence.

## Finite canonical model

The canonical finite equations retain the historical CAL and UFT numbering; the FM identifiers are local to the finite-model registry. The model is formulated on a fixed closed tetrahedral complex with the projectivity twist retained. No fundamental spatial continuum limit is assumed.

### Geometry and topology — FM.01–FM.04

**FM.01 — Dual geometry**

```math
X=(X_0,X_1,X_2,X_3),\qquad
\mathcal G=(\mathcal T,E),\qquad
xy\in E\iff |x\cap y|=3.
```

**FM.02 — Cellular consistency (B.2)**

```math
\partial_{j-1}\partial_j=0.
```

Consequently (B.3),

```math
Z_j=\ker\partial_j,\quad B_j=\operatorname{im}\partial_{j+1},
\qquad B_j\subseteq Z_j,\qquad H_j(\mathcal C)=Z_j/B_j.
```

**FM.03 — Tetrahedral projectivity**

```math
p_{xy}\in S_4,\qquad
p_{yx}=p_{xy}^{-1},\qquad
p_\gamma=p_{v_{m-1}v_0}\cdots p_{v_0v_1}.
```

The projectivity maps shared vertices and identifies the missing vertices in the local frames. The ordinary boundary operator and the potentially nonflat twisted gauge map must not be conflated.

**FM.04 — Tested connected-sum family**

```math
N_k=598k+2,\qquad L_k=2N_k,\qquad C_5=708k+12,
\quad k\in\{1,2,4,8,16\}.
```

Here $N$ is the number of tetrahedra (dual sites), $L$ is the number of dual links, and $C_5$ is the number of unoriented simple pentagons. The regular 600-cell and the tested connected sums have degree four and girth five. The gluing is a specified construction, not a dynamically selected universe.

### Microscopic state space — FM.05–FM.08

**FM.05 — Residual gauge group**

```math
V_4=\{e,(01)(23),(02)(13),(03)(12)\}
\cong\mathbb F_2^2.
```

**FM.06 — Local fermionic carrier**

```math
W_x=\mathbb C[S_4]\otimes\mathbb C^2,
\qquad \mathcal F_x=\bigwedge W_x,
\qquad \dim W_x=48.
```

**FM.07 — Total kinematical space**

```math
\mathcal H_{\mathrm{kin}}
=\mathbb C[V_4^E]\otimes\bigwedge\left(\bigoplus_x W_x\right),
\qquad \dim\mathcal H_{\mathrm{kin}}=4^L2^{48N}.
```

**FM.08 — Canonical anticommutation and number sectors**

```math
\begin{aligned}
\{c_i,c_j^\dagger\}&=\delta_{ij}I,&
\{c_i,c_j\}&=0,\\
\widehat n&=\sum_i c_i^\dagger c_i,&
\mathcal H^{(n)}&=\ker(\widehat n-nI).
\end{aligned}
```

### Gauge constraints and physical projection — FM.09–FM.13

**FM.09 — Twisted gauge transport**

```math
A_{xy}g=p_{xy}gp_{xy}^{-1},\qquad A_{yx}=A_{xy}^{-1}.
```

**FM.10 — Twisted coboundary**

```math
(\delta g)_{xy}=g_y+A_{xy}g_x,\qquad
h_{xy}\longmapsto h_{xy}+(\delta g)_{xy}.
```

Addition is in $\mathbb F_2^2$; the link coordinates are expressed in the target frame.

**FM.11 — Gauge representation and group-average projector (B.4)**

```math
U_g=T_{\delta g}\otimes
\Gamma\left(\bigoplus_x L(g_x)\otimes I_2\right),
\qquad
\Pi=4^{-N}\sum_{g\in V_4^N}U_g.
```

```math
\Pi^2=\Pi=\Pi^\dagger,\qquad
\operatorname{im}\Pi=\mathcal H_{\mathrm{kin}}^{V_4^N}.
```

**FM.12 — Physical Hilbert space and Gauss constraint**

```math
\mathcal H_{\mathrm{phys}}=\operatorname{im}\Pi,\qquad
\delta^{\mathsf T}\lambda+\mu=0.
```

Here $\lambda$ labels electric characters and $\mu$ labels matter characters. In general a twisted Gauss map $D_\tau$ of rank $r_\tau$ has fibers (B.5)

```math
|D_\tau^{-1}(q)|=
\begin{cases}
2^{2L-r_\tau},&q\in\operatorname{im}D_\tau,\\
0,&q\notin\operatorname{im}D_\tau.
\end{cases}
```

**FM.13 — Exact counting for the tested full-rank twist (B.6)**

```math
\begin{aligned}
\operatorname{rank}_{\mathbb F_2}\delta&=2N,\\
\dim\mathcal H_{E,0}&=4^{L-N},\\
\dim\mathcal H_{\mathrm{phys}}^{(n)}
&=4^{L-N}\binom{48N}{n},\\
\dim\mathcal H_{\mathrm{phys}}&=4^{L-N}2^{48N}.
\end{aligned}
```

For $L=2N$ the neutral electric dimension is $4^N$ and the grand-canonical physical dimension is $2^{50N}$. The projectivity twist is essential to this counting.

### Hamiltonian and microscopic interactions — FM.14–FM.19

**FM.14 — Electric energy**

```math
H_E|\lambda\rangle
=\kappa|\operatorname{supp}\lambda|\,|\lambda\rangle.
```

**FM.15 — Centered Hubbard energy**

```math
H_U=\frac U2\sum_{x,f}
(n_{xf\uparrow}+n_{xf\downarrow}-1)^2.
```

**FM.16 — Gauge-dressed flag and spin transporter**

```math
W_{xy}(h)=L(h_{xy})P(p_{xy})\otimes S_{xy},
\qquad S_{xy}\in U(2),\qquad S_{yx}=S_{xy}^\dagger.
```

**FM.17 — Hopping**

```math
T=\sum_{xy\in E}\left(
c_y^\dagger W_{xy}(\widehat h)c_x+
c_x^\dagger W_{xy}(\widehat h)^\dagger c_y
\right),\qquad T=T^\dagger.
```

**FM.18 — Canonical finite Hamiltonian**

```math
\boxed{
H(a)=H_E+H_U+aT,
\qquad H_{\mathrm{phys}}=H(a)|_{\operatorname{im}\Pi}.
}
```

**FM.19 — Exact conservation and gauge invariance**

```math
[H(a),U_g]=[H(a),\Pi]=[H(a),\widehat n]=0.
```

The covariance of the transporter under the twisted gauge transformation makes the preceding identity exact. Here $U,\kappa>0$ are energies; $a\in\mathbb R$ is a hopping energy. The benchmark transporter $S_{xy}=I_2$ is chosen explicitly and is not claimed to equal the original physical spin connection.

No independent magnetic plaquette action, phenomenological friction, or geometric curvature penalty has been inserted into this Hamiltonian.

### Dynamics and stability — FM.20–FM.22

**FM.20 — Unitary evolution**

```math
i\hbar\dot\psi=H_{\mathrm{phys}}\psi,
\qquad
\psi(t)=e^{-itH_{\mathrm{phys}}/\hbar}\psi(0).
```

**FM.21 — Shifted positive Hamiltonian**

```math
E_0=\min\operatorname{spec}(H_{\mathrm{phys}}),\qquad
K=H_{\mathrm{phys}}-E_0 I\succeq0,\qquad P_0=\mathbf 1_{\{0\}}(K).
```

**FM.22 — Variational dynamics**

```math
\delta\int dt\left[
\frac{i\hbar}{2}
(\langle\psi,\dot\psi\rangle-\langle\dot\psi,\psi\rangle)
-\langle\psi,H_{\mathrm{phys}}\psi\rangle
\right]=0.
```

The entire ground eigenspace is retained by $P_0$; a unique vacuum is not presumed.

The physical state and observable spaces are dynamically closed (B.7–B.8), provided the specified observable algebra is a unital finite-dimensional operator algebra containing the invariant Hamiltonian:

```math
\begin{aligned}
\Pi e^{-itH/\hbar}&=e^{-itH/\hbar}\Pi,\\
\mathcal A_{\mathrm{phys}}
&=(\mathcal A\cap\mathcal U(\mathcal G_{\mathrm{gauge}})')|_{\mathcal H_{\mathrm{phys}}},\\
e^{itH_{\mathrm{phys}}/\hbar}\mathcal A_{\mathrm{phys}}
e^{-itH_{\mathrm{phys}}/\hbar}&=\mathcal A_{\mathrm{phys}}.
\end{aligned}
```

### Spectral invariants — FM.23–FM.26

**FM.23 — Positive spectral measure and Euclidean correlation**

```math
\nu_f=\sum_{E>0}\|P_Ef\|^2\delta_E,
\qquad C_f(s)=\langle f,e^{-sK}f\rangle.
```

**FM.24 — Inverse moments and the observable edge**

```math
m_j=\int_{(0,\infty)}E^{-j}\,d\nu_f(E),\qquad
m_{j+1}^2\leq m_jm_{j+2},\qquad
\Delta_f=\lim_{j\to\infty}\frac{m_j}{m_{j+1}}.
```

Here $f\neq0$ and $f\perp\operatorname{im}P_0$. The limit is in moment order, not spatial system size.

**FM.25 — Neutral pure-electric gap**

```math
\boxed{\Delta_{E,0}=5\kappa,\qquad
\operatorname{mult}(5\kappa)=C_5.}
```

Nonzero twisted neutral support contains a cycle, so at least five links are needed in the tested graphs. Each pentagonal projectivity fixes exactly one nonzero character. This is not the full interacting gauge–matter gap.

**FM.26 — Exact two-energy benchmark**

```math
\begin{aligned}
m_j&=\tfrac12\bigl[(5\kappa)^{-j}+(10\kappa)^{-j}\bigr],\\
v&=\frac{m_1m_5}{m_3^2}-1=\frac29,\qquad D(1)=\frac{2}{35}.
\end{aligned}
```

The best affine three-point reciprocal-response approximation has error $1/35$ for this particular normalized probe.

### Atomic thermodynamics — FM.27–FM.30

**FM.27 — Gibbs ensemble**

```math
Z(\beta,a)=\operatorname{Tr}_{\mathrm{phys}}e^{-\beta H(a)},\qquad
\rho_\beta=Z^{-1}e^{-\beta H_{\mathrm{phys}}},\qquad
\beta=(k_BT)^{-1}.
```

**FM.28 — Exact local character traces at zero hopping and chemical potential**

```math
\begin{aligned}
u&=e^{-\beta U/2},\\
A_0&=(2+2u)^{24},& B_0&=[2(1-u^2)]^{12},\\
d_0&=(A_0+3B_0)/4,& d_\chi&=(A_0-B_0)/4\quad(\chi\neq0).
\end{aligned}
```

**FM.29 — Gauge-projected atomic partition function (CAL.465–CAL.486)**

```math
\begin{aligned}
b&=\frac{B_0}{A_0}=2^{-12}\tanh^{12}(\beta U/4),\\
r&=\frac{1-b}{1+3b},\qquad z=e^{-\beta\kappa},\\
Z(\beta,0)&=d_0^N\sum_{\lambda\in(V_4^*)^E}
z^{|\operatorname{supp}\lambda|}
r^{|\operatorname{supp}(\delta^{\mathsf T}\lambda)|}.
\end{aligned}
```

**FM.30 — Dual character form**

```math
\begin{aligned}
Z(\beta,0)&=d_0^N\left(\frac{1+3r}{4}\right)^N(1+3z)^L\,S,\\
S&=\sum_{\sigma\in V_4^N}
b^{|\operatorname{supp}\sigma|}
q^{|\{xy:\sigma_y\neq A_{xy}\sigma_x\}|},\\
q&=\frac{1-z}{1+3z}.
\end{aligned}
```

At $U=0$ one obtains $r=1$ and factorization, so the geometry-sensitive matter–electric response disappears. The twisted connection is required in the comparison; an ordinary untwisted Potts equality test is insufficient.

### Atomic band, effective reduction, and observables — FM.31–FM.36

**FM.31 — Half-filled atomic ground band**

```math
\begin{aligned}
n&=24N,\\
D_0&=\frac{2^{24}+3\cdot2^{12}}4=4197376,\\
D_\chi&=\frac{2^{24}-2^{12}}4=4193280,\\
\dim P_{\mathrm{at}}&=D_0^N,\qquad
g_{\mathrm{at}}=\min(U,\kappa).
\end{aligned}
```

Here $\dim P_{\mathrm{at}}$ denotes the rank of its ground-band projector. The gap is measured above the complete degenerate atomic band, not above a unique interacting ground state.

**FM.32 — Selected single-fermion addition energies**

```math
E_{\mathrm{add}}(x,\chi)=\frac U2+\kappa d_x(\chi),
\qquad d_x(0)=0,\qquad d_x(\chi\neq0)\in\{5,6\}.
```

The charge costs are exact for the tested geometries and the specified polarized reference-state addition modes.

**FM.33 — Sufficient band-isolation condition**

```math
B=96N,\qquad\|T\|\leq B,\qquad
g_{\mathrm{band}}(a)\geq g_{\mathrm{at}}-2|a|B>0
\quad\text{if}\quad \frac{|a|}{g_{\mathrm{at}}}<\frac1{192N}.
```

**FM.34 — Exact second-order virtual exchange (B.9)**

```math
\boxed{
H_{\mathrm{eff}}^{(2)}
=-a^2\sum_{e\in E}PT_e
\left(\frac{Q_0}{U}+\frac{Q_1}{U+\kappa}\right)T_eP.
}
```

Here $P=P_{\mathrm{at}}$, $Q=I-P$, and $Q_j$ are the projections onto accessible virtual hole–doublon sectors with $j$ excited electric links. The first hop creates virtual defects; $PTP=0$.

**FM.35 — Feshbach reduction and controlled remainder (B.11)**

```math
\begin{aligned}
F(E)&=PHP-PHQ(QHQ-EQ)^{-1}QHP,\\
d&=|E|+|a|B<g_{\mathrm{at}},\\
\|F(E)-H_{\mathrm{eff}}^{(2)}\|
&\leq\frac{|a|^2B^2d}{g_{\mathrm{at}}(g_{\mathrm{at}}-d)}.
\end{aligned}
```

The inverse is taken on the range of $Q$. This is a finite-dimensional bound under the stated small-hopping condition; the extensive bound is not uniform in system size.

**FM.36 — Operational observables**

```math
\langle O\rangle_\rho=\operatorname{Tr}(\rho O),\qquad
O(t)=e^{itH/\hbar}Oe^{-itH/\hbar},\qquad
\ell(x,y)=a_{\mathrm{geom}}d_{\mathcal G}(x,y).
```

The graph-distance conversion is a proposed calibration, not a derived physical metric. The hopping energy $a$ and geometric length scale $a_{\mathrm{geom}}$ have different units.

## Microscopic exchange and dynamical selection

The constructive exchange manuscript extends FM.34 by evaluating the link Fourier channels. The bridge registry describes this as FM.37–FM.39; the available exchange manuscript uses the EX identifiers. The three central exchange results are reproduced below with their verified EX labels rather than assigning unconfirmed individual FM labels.

For the half-filled identity-spin-transporter benchmark, the microscopic exchange coefficient is (EX.03; B.10)

```math
\boxed{
J_{\mathrm{ex}}=\frac{a^2}{4}\left(\frac1U+\frac3{U+\kappa}\right)
=\frac{a^2(4U+\kappa)}{4U(U+\kappa)}>0
}
```

for $a\neq0$, $U,\kappa>0$. The coefficient has units of energy, and the denominators arise from the virtual electric and occupation sectors.

Four spin-half flags form one collective spin in each of the six local flag orbits (EX.05):

```math
\mathbf S_{x,\alpha}=\sum_{f\in\alpha}\mathbf s_{x,f},
\qquad
V(\widetilde{\mathcal G})=\{(x,\alpha):\alpha\in V_4\backslash S_4\}.
```

The induced six-sheet cover carries the exact second-order operator (EX.06):

```math
\boxed{
H_2=J_{\mathrm{ex}}\sum_{ij\in E(\widetilde{\mathcal G})}
(\mathbf S_i\cdot\mathbf S_j-4).
}
```

On the tested connected balanced bipartite covers, the finite antiferromagnetic sign argument establishes a unique physical singlet ground state of the second-order Hamiltonian, with each collective spin maximal ($j=2$). At each fixed size the result transfers to sufficiently small nonzero hopping by the Feshbach error estimate.

If $\gamma_{\widetilde{\mathcal G}}>0$ is the dimensionless second-order singlet gap, the conditional full-model bound is (EX.13–EX.14)

```math
\begin{aligned}
\epsilon(a)&=\frac{|a|^2 B^2(2|a|B)}{g(g-2|a|B)},\qquad g=\min(U,\kappa),\\
\Delta_{\mathrm{full}}(a)&\geq J_{\mathrm{ex}}\gamma_{\widetilde{\mathcal G}}-2\epsilon(a),
\qquad 2|a|B<g.
\end{aligned}
```

No large-system numerical value of the true singlet gap is claimed. A collective spin-two representation is not, by itself, a graviton.

### Exact finite benchmark inventory

| 600-cell blocks | Dual sites | Neutral pentagonal fluxes | Site–character pairs costing 5κ | Site–character pairs costing 6κ |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 600 | 720 | 1,800 | 0 |
| 2 | 1,198 | 1,428 | 3,594 | 0 |
| 4 | 2,394 | 2,844 | 7,180 | 2 |
| 8 | 4,786 | 5,676 | 14,352 | 6 |
| 16 | 9,570 | 11,340 | 28,696 | 14 |

The largest benchmark has 19,140 dual links, 459,360 fermionic modes, and 57,420 collective-spin cover vertices.

```math
\dim\mathcal H_{E,0}=4^{9570},\qquad
\dim\mathcal H_{\mathrm{phys}}=2^{478500}.
```

These are exact dimension counts, not claims that matrices of those dimensions have been diagonalized.

## Spectral reconstruction and unity without degeneracy

### Observable-accessible spectral edge (B.12–B.13)

For a ground vector $\Omega$ and a Hermitian physical observable $O$, remove the entire ground-space component:

```math
\begin{aligned}
f_O&=(I-P_0)O\Omega,\\
\nu_O(B)&=\langle f_O,P_K(B)f_O\rangle,\\
m_n(O)&=\int_{(0,\infty)}E^{-n}\,d\nu_O(E),\\
\boxed{\Delta_O=\lim_{n\to\infty}\frac{m_n(O)}{m_{n+1}(O)}}.
\end{aligned}
```

A single observable can miss a lower excitation. Recovering the global positive edge requires a spanning family of vacuum-orthogonal probes (or a sufficiently dense family in an appropriate infinite-dimensional generalization). For a nonzero finite spectral measure, large Euclidean times give the same accessible edge:

```math
C_O(s)=\int e^{-sE}\,d\nu_O(E),\qquad
\Delta_O=-\lim_{s\to\infty}\frac1s\log C_O(s).
```

### Irreducible spectral distinction (B.14–B.16)

The Euclidean susceptibility is determined by the positive spectral measure:

```math
\chi(i\xi)=2\int_{(0,\infty)}
\frac{E}{E^2+\hbar^2\xi^2}\,d\nu_O(E).
```

For a nonzero measure with finite inverse moments, normalize the inverse-energy weights and frequency scale:

```math
d\pi=\frac{E^{-1}d\nu_O}{m_1},\qquad
X=\frac{E^{-2}}{m_3/m_1},\qquad
t=\frac{m_3}{m_1}\hbar^2\xi^2,
\qquad \mathbb E_\pi[X]=1.
```

```math
\boxed{
v_O=\operatorname{Var}_\pi(X)=\frac{m_1m_5}{m_3^2}-1\geq0.
}
```

Equality holds precisely when the measure is concentrated at one positive energy. Define

```math
Q_O(t)=\left[\int\frac{d\pi(X)}{1+tX}\right]^{-1},\qquad
D_O(t)=Q_O(t)-\frac{Q_O(0)+Q_O(2t)}2.
```

The irreducible spectral distinction theorem gives

```math
\boxed{v_O>0\implies D_O(t)>0\quad(t>0).}
```

The best unrestricted affine fit on the three points $0,t,2t$ has exact minimax error

```math
\boxed{
\inf_{A,B\in\mathbb R}\max_{j\in\{0,1,2\}}
|Q_O(jt)-(A+Bjt)|=\frac{D_O(t)}2.
}
```

Thus even freely adjusted single-pole reciprocal responses cannot reproduce a genuinely multienergy response at all three points. This is a scale-invariant mathematical obstruction to degeneracy, not a prediction of any particular particle spectrum.

### One-loop coupling separation

With the standard grand-unified normalization for hypercharge, the one-loop Standard Model inverse couplings evolve as

```math
\mathbf a(t)=\mathbf a_0+\mathbf b\,t,\qquad
b_i=-\frac{\beta_i^{(1)}}{2\pi},\qquad
t=\log(\mu/M_Z),
\qquad \beta^{(1)}=(41/10,-19/6,-7).
```

Projecting perpendicular to the all-equal direction with $P=I-\mathbf 1\mathbf 1^{\mathsf T}/3$ gives the coupling dispersion

```math
\begin{aligned}
R(t)&=\|P\mathbf a(t)\|^2=A+2Bt+Ct^2,\\
A&=\|P\mathbf a_0\|^2,\quad B=(P\mathbf a_0)\cdot(P\mathbf b),\quad C=\|P\mathbf b\|^2,\\
R(t)&=C(t+B/C)^2+A-B^2/C\quad(C>0).
\end{aligned}
```

A strictly positive minimum obstructs exact one-loop meeting under the stated fixed particle content and boundary data. This is separate from the finite microscopic construction; it uses calibrated electroweak and strong-coupling inputs. Thresholds, extra degrees of freedom, and higher-loop corrections are not covered by that obstruction.

## Real-time and thermodynamic reconstruction

### Exact closed-time-path dynamics (B.17–B.18; Sections 8–9)

For physical Hermitian source observables $O_\alpha$,

```math
H_J(t)=H_{\mathrm{phys}}-\sum_\alpha J_\alpha(t)O_\alpha.
```

```math
\boxed{
Z_{\mathrm{SK}}[J_+,J_-]
=\operatorname{Tr}(U_{J_+}\rho_{0,\mathrm{phys}}U_{J_-}^\dagger).
}
```

Real sources and normalized density operators imply

```math
Z_{\mathrm{SK}}[J,J]=1,\qquad |Z_{\mathrm{SK}}[J_+,J_-]|\leq1.
```

### Connected response, fluctuations, and passivity (B.19–B.21)

```math
\begin{aligned}
\chi_R(t,t')&=\frac{i}{\hbar}\Theta(t-t')
\operatorname{Tr}(\rho_0[O(t),O(t')]),\\
N(t,t')&=\frac12\operatorname{Tr}(\rho_0\{\delta O(t),\delta O(t')\}).
\end{aligned}
```

For a real test function $f$, positivity of the physical state gives

```math
\iint f(t)N(t,t')f(t')\,dt\,dt'
=\operatorname{Tr}(\rho_0 A_f^2)\geq0,\qquad
A_f=\int f(t)\delta O(t)\,dt.
```

Therefore $N\succeq0$.

Under the additional Gibbs equilibrium hypothesis, write

```math
p_n=\frac{e^{-\beta E_n}}{Z},\qquad
\omega_{mn}=\frac{E_m-E_n}{\hbar}.
```

The finite thermal correlation spectra are exact:

```math
\begin{aligned}
C^>(t)&=\sum_{n,m}p_n|\delta O_{nm}|^2e^{-i\omega_{mn}t},\\
C^<(t)&=\sum_{n,m}p_m|\delta O_{nm}|^2e^{-i\omega_{mn}t},\\
\chi_R''(\omega)&=\frac\pi\hbar\sum_{n,m}
(p_n-p_m)|O_{nm}|^2\delta(\omega-\omega_{mn}),\\
\widetilde N(\omega)&=\pi\sum_{n,m}
(p_n+p_m)|\delta O_{nm}|^2\delta(\omega-\omega_{mn}).
\end{aligned}
```

With Fourier convention $\widetilde f(\omega)=\int e^{i\omega t}f(t)\,dt$, the absorptive response is a nonnegative measure at positive frequency.

### Fluctuation–dissipation (B.22)

Detailed balance gives $p_m=p_ne^{-\beta\hbar\omega_{mn}}$ and therefore

```math
\boxed{
\widetilde N(\omega)=\hbar\coth\left(\frac{\beta\hbar\omega}{2}\right)
\chi_R''(\omega),\qquad \omega\neq0.
}
```

The static zero-frequency component must be handled separately: exactly degenerate transitions can contribute to static fluctuations without producing absorptive commutator response.

### Quadratic influence action and effective dynamics

Introduce average and difference sources:

```math
J_r=\frac{J_++J_-}{2},\qquad J_a=J_+-J_-,
\qquad W_{\mathrm{SK}}=-i\hbar\log Z_{\mathrm{SK}}.
```

Near zero sources the connected generating functional is

```math
\begin{aligned}
W_{\mathrm{SK}}[J_r,J_a]
={}&\int dt\,J_a(t)\langle O\rangle_\beta\\
&+\iint dt\,dt'\,J_a(t)\chi_R(t-t')J_r(t')\\
&+\frac{i}{2\hbar}\iint dt\,dt'\,J_a(t)N(t-t')J_a(t')\\
&+O(J^3).
\end{aligned}
```

For a separately specified retained variable $q$ coupled by $H_{\mathrm{int}}=-g_q qO$, one obtains the quadratic influence action

```math
\begin{aligned}
S_{\mathrm{TD}}^{\mathrm{SK},(2)}
={}&S_0[q_+]-S_0[q_-]\\
&+g_q\int dt\,q_a(t)\langle O\rangle_\beta\\
&+g_q^2\iint dt\,dt'\,q_a(t)\chi_R(t-t')q_r(t')\\
&+\frac{ig_q^2}{2\hbar}\iint dt\,dt'\,q_a(t)N(t-t')q_a(t').
\end{aligned}
```

The normalization, causality, and quadratic positivity conditions follow from microscopic unitarity and state positivity:

```math
S_{\mathrm{TD}}^{\mathrm{SK},(2)}[q_r,0]=0,\qquad
\operatorname{Im}S_{\mathrm{TD}}^{\mathrm{SK},(2)}\geq0,\qquad
\chi_R(t)=0\quad(t<0).
```

Under quadratic influence and semiclassical saddle-point assumptions, the generalized Langevin equation is

```math
\begin{aligned}
M\ddot q(t)+V'(q(t))={}&g_q\langle O\rangle_\beta\\
&+g_q^2\int_{t_i}^t\chi_R(t-t')q(t')\,dt'+\xi(t),\\
\mathbb E[\xi(t)]&=0,\qquad
\mathbb E[\xi(t)\xi(t')]=g_q^2N(t-t').
\end{aligned}
```

A local friction coefficient is conditional on controlled low-frequency regularity:

```math
\eta=g_q^2\lim_{\omega\downarrow0}
\frac{\chi_R''(\omega)}{\omega}\geq0.
```

If this limit exists as an ordinary coefficient and a white-noise, Markovian approximation is valid, one obtains

```math
M\ddot q+\eta\dot q+V_{\mathrm{eff}}'(q)=\xi,\qquad
\mathbb E[\xi(t)\xi(t')]=2\eta k_BT\delta(t-t').
```

These effective equations are not exact generic consequences of a finite Hamiltonian. Higher connected cumulants, memory, and low-frequency spectral structure must be controlled.

### Finite irreversibility obstruction

A nonzero finite closed-system correlation cannot permanently decay to zero. Grouping identical frequencies gives

```math
C(t)=\sum_{j=1}^r c_je^{-i\omega_jt},\qquad
\lim_{\mathcal T\to\infty}\frac1{\mathcal T}\int_0^{\mathcal T}|C(t)|^2dt
=\sum_j|c_j|^2.
```

The right-hand side is positive if the correlation is nonzero. This remains true even when the finite Hilbert space is extraordinarily large.

## Finite-resolution quantum dynamics

### Gaussian suppression and observational tolerance (B.23–B.27)

A normalized Gaussian of temporal width $\sigma>0$ defines a finite-resolution observation:

```math
W_\sigma(t)=\frac1{\sqrt{2\pi}\sigma}e^{-t^2/(2\sigma^2)},
\qquad C_\sigma=W_\sigma*C.
```

The exact Fourier transform yields

```math
\boxed{
C_\sigma(t)=\sum_j c_j e^{-\sigma^2\omega_j^2/2}e^{-i\omega_jt}.
}
```

For a nonempty set of represented nonzero frequencies, put

```math
C_{\mathrm{static}}=\sum_{\omega_j=0}c_j,\qquad
\omega_*=\min_{\omega_j\neq0,\,c_j\neq0}|\omega_j|,
\qquad A_{\mathrm{osc}}=\sum_{\omega_j\neq0}|c_j|.
```

Then (B.24)

```math
\boxed{
\sup_t|C_\sigma(t)-C_{\mathrm{static}}|
\leq A_{\mathrm{osc}}e^{-\sigma^2\omega_*^2/2}.
}
```

For $0<\varepsilon<A_{\mathrm{osc}}$, the sufficient resolution is (B.25)

```math
\boxed{\sigma\geq\frac{\sqrt{2\log(A_{\mathrm{osc}}/\varepsilon)}}{\omega_*}.}
```

After combining equal frequencies, the surviving long-time mean square is (B.26)

```math
\lim_{\mathcal T\to\infty}\frac1{\mathcal T}
\int_0^{\mathcal T}|C_\sigma(t)-C_{\mathrm{static}}|^2dt
=\sum_{\omega_j\neq0}|c_j|^2e^{-\sigma^2\omega_j^2}.
```

The multiplier is strictly positive at every finite resolution. Consequently (B.27),

```math
\boxed{\text{Finite-resolution suppression}\not\Rightarrow\text{exact irreversible decay}.}
```

### Completely positive trace-preserving quantum channel (B.28–B.30)

For finite self-adjoint $H$, define the Gaussian average of unitary channels:

```math
\boxed{
\Phi_\sigma(\rho)=\int_{\mathbb R}W_\sigma(t)
e^{-itH/\hbar}\rho e^{itH/\hbar}\,dt.
}
```

This map is completely positive, trace preserving, and unital because it is a probability mixture of unitary conjugations. In an energy eigenbasis,

```math
\langle n|\Phi_\sigma(\rho)|m\rangle
=e^{-\sigma^2(E_n-E_m)^2/(2\hbar^2)}\rho_{nm}.
```

Distinct-energy coherences are damped; energy populations and coherence inside degenerate blocks remain invariant. If $[H,\Pi]=0$, physical projection is preserved exactly:

```math
\boxed{\Phi_\sigma(\Pi\rho\Pi)=\Pi\Phi_\sigma(\rho)\Pi.}
```

### Semigroup and double-commutator generator (B.31–B.33)

Gaussian convolution adds variances:

```math
\Phi_{\sigma_1}\circ\Phi_{\sigma_2}
=\Phi_{\sqrt{\sigma_1^2+\sigma_2^2}}.
```

With $s=\sigma^2$, define $\mathcal E_s=\Phi_{\sqrt{s}}$ for $s>0$ and $\mathcal E_0=\operatorname{id}$. Then

```math
\boxed{
\mathcal E_{s_1}\circ\mathcal E_{s_2}=\mathcal E_{s_1+s_2},
\qquad s_1,s_2\geq0.
}
```

Differentiating the energy-basis formula yields the exact dephasing generator:

```math
\boxed{
\frac{d\rho}{ds}=-\frac1{2\hbar^2}[H,[H,\rho]].
}
```

The evolution variable $s$ is squared temporal resolution, not microscopic physical time. A physical-time master equation needs an independently justified relation $s=s(t)$.

### Entropy and energy conservation (B.34–B.36)

Concavity and unitary invariance of von Neumann entropy imply

```math
S_{\mathrm{vN}}(\rho)=-\operatorname{Tr}(\rho\log\rho),
\qquad S_{\mathrm{vN}}(\mathcal E_s(\rho))\geq S_{\mathrm{vN}}(\rho).
```

The semigroup property gives monotonicity in resolution:

```math
S_{\mathrm{vN}}(\mathcal E_{s_2}(\rho))
\geq S_{\mathrm{vN}}(\mathcal E_{s_1}(\rho)),
\qquad s_2\geq s_1\geq0.
```

At the same time,

```math
\boxed{\operatorname{Tr}(H\mathcal E_s(\rho))=\operatorname{Tr}(H\rho).}
```

This is a mechanism for coarse-grained entropy increase without energy relaxation. It does not imply thermalization to a Gibbs state.

### Quantitative convergence (B.37)

The asymptotic energy-block projection is

```math
\mathcal D_H(\rho)=\sum_E P_E\rho P_E,\qquad
\omega_{\min}=\min_{E\neq E'}\frac{|E-E'|}{\hbar}.
```

For at least two distinct energies, orthogonality in Hilbert–Schmidt norm gives

```math
\boxed{
\|\mathcal E_s(\rho)-\mathcal D_H(\rho)\|_2
\leq e^{-s\omega_{\min}^2/2}\|\rho-\mathcal D_H(\rho)\|_2.
}
```

When there is only one distinct energy, the channel and energy-block projection are both the identity. The rate depends on the smallest nonzero Bohr frequency, not merely the vacuum gap.

## Observational equivalence and nonselection

### Observational equivalence classes (B.38–B.39)

On admissible microscopic models with a common identified source space and preparation protocol, define

```math
\mathfrak M_1\sim_{\mathrm{obs}}\mathfrak M_2
\iff Z_{\mathrm{SK}}^{(1)}[J_+,J_-]=Z_{\mathrm{SK}}^{(2)}[J_+,J_-]
\quad\text{for all admissible sources}.
```

This defines an equivalence relation, hence the quotient

```math
\mathfrak P=\mathfrak M_{\mathrm{admissible}}/{\sim_{\mathrm{obs}}}.
```

### Constructive observational nonselection (B.40–B.41)

An auxiliary finite Hilbert space $\mathcal K$, normalized density operator $\sigma$, and arbitrary auxiliary self-adjoint Hamiltonian $B$ produce the extended model

```math
\begin{aligned}
\mathcal H'&=\mathcal H\otimes\mathcal K,\\
H'&=H\otimes I+I\otimes B,\\
\rho'&=\rho\otimes\sigma,\\
O_\alpha'&=O_\alpha\otimes I.
\end{aligned}
```

For the specified restricted observables, the source-dependent evolution factorizes and the extra trace equals one:

```math
Z'_{\mathrm{SK}}=Z_{\mathrm{SK}}\operatorname{Tr}(U_B\sigma U_B^\dagger)
=Z_{\mathrm{SK}},\qquad
\dim\mathcal H'=\dim\mathcal H\dim\mathcal K.
```

Thus

```math
\boxed{\mathfrak M'\sim_{\mathrm{obs}}\mathfrak M.}
```

Complete source-response information for a restricted observable algebra need not uniquely determine the microscopic Hilbert-space dimension or Hamiltonian. An observable minimality or additional identifiability condition is required to argue for a unique microscopic realization.

## Geometry and electromagnetic alignment

The CAL research series investigates geometry selection, residual-gauge electric dressing, spin transport, and the coefficient controlling relative scalar-doublet alignment. These results constrain hypotheses; they do not identify the finite residual gauge group with the Standard Model gauge group.

### Geometry selection and incidence

The conditional geometric reconstruction in CAL.464 takes the form

```math
\begin{gathered}
\mathcal V_{\mathrm{inc}}=0,\qquad
\operatorname{girth}(\mathcal G)\geq5,\\
(6-r)V_v=12,\qquad r=5.
\end{gathered}
```

Under the original additional spherical complex regularity and reconstruction hypotheses, this selects the regular 600-cell. It is not a derivation of those hypotheses from the canonical action.

The atomic thermal trace distinguishes a connected-sum seam with six nonuniform-incidence edges from the regular 600-cell and supplies a positive bulk-subtracted seam free-energy cost at sufficiently low nonzero temperature. It also favors shorter triangular cycles in the 5-cell comparison, so it does not independently enforce girth five.

Free hopping provides a competing sixth-order contribution favoring the 600-cell over the 5-cell, but the leading square-cycle comparison favors the 16-cell. The separated spin connection gives a different geometric response from the archived full spin transporter.

The exact tenth-moment directional second derivative on the specified 600-cell deformation is

```math
M_{10}''(0)=-58{,}800-24{,}000\sqrt5.
```

The corresponding kinetic coefficient in the specified high-temperature expansion is

```math
\Gamma_{\mathrm{hop}}(0)=
\left(\frac{217}{1728}+\frac{155\sqrt5}{3024}\right)(\beta a)^{10}
+O((\beta a)^{12}).
```

Its positive sign and the negative second variation of the specified curvature functional obstruct matching the response with a positive scalar curvature-only coefficient along that deformation. No extra geometric penalty is added to FM.18.

### Electromagnetic alignment response

For the enlarged two-doublet model, define

```math
Q=H_qH_q^\dagger+H_\ell H_\ell^\dagger,\qquad
\tau=\operatorname{Tr}Q,\quad G=g_2^2g_Y^2,\quad
\delta=G\det Q,\quad h=\sqrt{\tau^2-4\delta/G}.
```

The shared-link construction at fixed amplitudes yields an alignment response. In the notation of the reconciled CAL manuscript,

```math
\partial_\delta[-\log Z(h)]=\frac{2}{Gh}\langle B\rangle_h>0
\qquad(h>0).
```

The aligned endpoint minimizes this finite shared-link contribution under the stated full-support and positive-weight assumptions. Independently rotated weak arrows can remain isospectral, so spectral traces alone do not select relative orientation.

The isolated gauge contribution to the renormalized coefficient has the form

```math
c_R=c(\mu)+\frac{3}{32\pi^2}\log\left(\frac{\mu^2}{m_Z^2}\right).
```

The matching datum $c(\mu)$ is not fixed by this contribution alone. A physical alignment coefficient requires microscopic normalization and controlled matching of all relevant sectors.

## Research status and proof campaign

**TFT-BRIDGE-001 — Constructive Microscopic-to-Physical Reconstruction** organizes the program into eight phases and 21 bridges, preserving B.1–B.43 as the bridge-relation registry.

| Phase | Bridges | Research objective | Status in the available December 30 records |
| --- | --- | --- | --- |
| I | B01–B04 | Topology, gauge projection, state counts, dynamical closure | Exact finite construction and certificates |
| II | B05–B06 | Microscopic exchange and controlled effective reduction | Leading order derived; fixed-size singlet selection under specified transporter; uniform bounds open |
| III | B07–B08 | Inverse moments, spectral edge and irreducible distinction | Analytical theorems; core measure-level results reported Lean-verified |
| IV | B09–B11 | Closed-time-path generating functional, response, noise, FDT | Exact finite analytical identities |
| V | B12–B14 | Gaussian finite-resolution suppression and tolerance | Analytical proofs; new formal verification to be tracked separately |
| VI | B15–B18 | CPTP channel, semigroup, generator, entropy and convergence | Analytical proofs; physical-time closure remains conditional |
| VII | B19–B20 | Observational quotient and constructive nonselection | Explicit analytical counterexample |
| VIII | B21 | Reconstruction and experimental identification | Open; quantitative acceptance criteria defined |

The finite canonical manuscript and exchange supplement contain exact computational certificates and Lean drafts for new statements; those drafts must not be represented as already kernel-verified. The earlier proof-series archive reports successful checks for its own theorem statements. Formal-verification status attaches to an exact versioned theorem and proof, not to an entire research program.

## Reproducibility

### Research artifacts

The following are the existing artifact names used in this README. They identify the source materials and reproducibility bundles; their final paths in a GitHub repository may differ.

| Artifact | Purpose |
| --- | --- |
| `TFT_Finite_Canonical_Equations.pdf` | Canonical FM.01–FM.36 specification, hypotheses and corrections |
| `TFT_Finite_Canonical_Reproducibility.zip` | Exact finite geometry, gauge, thermal and spectral certificates |
| `TFT_Constructive_Exchange.pdf` | Microscopic exchange and physical singlet selection |
| `TFT_FM34_Exchange_Reproducibility.zip` | Fourier-channel, Fock-space, cover and exchange calculations |
| `TFT_Finite_Gauge_Model_Reproducibility.zip` | Finite gauge-model certificates |
| `TFT_Proof_Series_Reproducibility.zip` | Earlier spectral, calibration and renormalized-selection proof series |
| `TFT_Reconciled_Geometry_and_Fields.pdf` | CAL-001–016 reconciliation of geometric and field results |
| `TFT_CAL_Geometry_Selection_and_Schur_Reproducibility.zip` | Geometry nonselection and Schur reduction |
| `TFT_CAL_Gauge_Dressed_Odd_Modes_Reproducibility.zip` | Residual gauge charges and projected matter benchmark |
| `TFT_CAL_Flag_Embedding_Reproducibility.zip` | Flag-carrier embedding certificates |
| `TFT_CAL_Incidence_Defect_Free_Energy_Reproducibility.zip` | Atomic incidence-defect free energy |
| `TFT_CAL_Hopping_and_Curvature_Competition_Reproducibility.zip` | Competing hopping and curvature responses |
| `TFT_CAL016_Separated_Spin_Connection_and_Response_Reproducibility.zip` | Separated spin connection and tenth-order geometric response |
| Unified bridge-proof program (TFT-BRIDGE-001) | B.1–B.43; 21 dependent mathematical bridges |

### Formal and computational verification

The established proof-series environment is **Lean 4.19.0 / Mathlib v4.19.0**. The archive includes `TFT_Core_Proofs.lean`, `TFT_Calibration.lean`, and `TFT_Renormalized_Selection.lean`.

To reproduce the results:

1. Extract the corresponding reproducibility archive and read its manifest.
2. Use its pinned Lean and Mathlib versions, Python dependencies, and documented entry points.
3. In the Lean project directory, verify the available configuration and build.

```bash
lean --version
lake env lean --version
lake build
```

4. Inspect theorem dependencies using Lean's `#print axioms` on the actual declarations. Reject proofs depending on `sorryAx`, admitted statements, or unproved project-specific axioms.
5. Execute the Python certificates and compare exact outputs and numerical tolerances with their archived logs. Distinguish exact integer/rational or algebraic checks from floating-point estimates.
6. Record the source version, toolchain, dependency assumptions, and verification outcome for every theorem being certified.

The commands are generic Lean project commands, not new evidence that the entire current repository builds. Each archive may contain a different prescribed entry point.

### Suggested repository organization

The following is a recommended structure for organizing the existing files, not a claim that these directories already exist:

```text
This-From-That/
├── README.md
├── manuscripts/          # PDF and LaTeX research volumes
├── canonical/            # Stable equation and dependency registries
├── formal/               # Lean 4 sources and kernel-check logs
├── computational/        # Python exact and numerical certificates
├── reproducibility/      # Versioned archive bundles
└── results/              # Certified outputs and numerical diagnostics
```

## Physical validation and open problems

The final physical bridge requires independent tests, not agreement by definition (B.42–B.43).

For a specified reconstruction map and observable regime,

```math
\boxed{
\sup_{x\in\mathcal D_\alpha}
|\mathcal O_\alpha^{\mathrm{micro}}(x)-\mathcal O_\alpha^{\mathrm{eff}}(x)|
\leq\varepsilon_\alpha.
}
```

Physical validation additionally requires

```math
\boxed{
|\mathcal O_\alpha^{\mathrm{eff}}-\mathcal O_\alpha^{\mathrm{experiment}}|
\leq\varepsilon_{\mathrm{model}}+\varepsilon_{\mathrm{measurement}}.
}
```

Current research priorities:

- [ ] Independently formalize the new bridge proofs, including complete positivity, entropy monotonicity, gauge preservation, and observational nonselection.
- [ ] Certify the interacting singlet excitation gap and develop locality-sensitive hopping error estimates.
- [ ] Recover the original spin transporter and determine whether geometry selection follows from the original microscopic Hamiltonian.
- [ ] Derive rather than assume the observable minimality conditions required for microscopic identification.
- [ ] Establish controlled finite-resolution or scaling estimates for local irreversible effective dynamics.
- [ ] Extract the physical alignment coefficient and other response coefficients with consistent normalization.
- [ ] Identify physical spacetime metric, relativistic propagation, gauge representations, particle sectors, and experimentally measured couplings.
- [ ] Test effective Einstein and Standard Model correspondence with explicit error bounds and independent data.

TFT does **not** currently claim a proof of the continuum Yang–Mills mass gap, a complete derivation of general relativity or the Standard Model, or unique identification of the physical microscopic universe. Finite gauge gaps, spectral nondegeneracy, and exact response identities are important mathematical results within their specified domains.

### Mathematical background

The project draws on finite-dimensional quantum mechanics, spectral theory, cellular topology, discrete gauge theory, Hubbard-model superexchange, noncommutative and spectral geometry, renormalization-group analysis, and Schwinger–Keldysh nonequilibrium theory. Reference foundations include:

- E. H. Lieb and D. C. Mattis, *Ordering Energy Levels of Interacting Spin Systems*, Journal of Mathematical Physics **3**, 749 (1962). [DOI: 10.1063/1.1724276](https://doi.org/10.1063/1.1724276).
- A. Auerbach, *Interacting Electrons and Quantum Magnetism*, Springer (1994), chapter 5.
- M. A. Nielsen and I. L. Chuang, *Quantum Computation and Quantum Information*, Cambridge University Press.
- A. Connes, *Noncommutative Geometry*, Academic Press (1994).

Standard mathematical and physical theorems are credited to their established literature; TFT's research claims concern their constructive application and additional results for its specified microscopic models.

## Citation and license

Suggested citation for this research snapshot:

```bibtex
@misc{blaze2026thisfromthat,
  author = {Blaze, Keith},
  title  = {This From That: Finite Mathematical Foundations and
            Constructive Microscopic-to-Physical Reconstruction},
  year   = {2026},
  note   = {Research manuscript and reproducibility archive,
            snapshot of December 30, 2026}
}
```

Use the repository's actual license, DOI, and release metadata when available. No software or manuscript license has been presumed here.

---

**This From That** — Establish what follows from the rules, preserve what remains distinct, and test the bridge between mathematics and physical reality.
