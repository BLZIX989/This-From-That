# TFT-SLR-610 — Mathematical statements and proof status

## Convention recovered from the original solver

Let H be the Hermitian Hamiltonian on the physical finite-N sector, E0 its
exact lowest energy, and f = O_q |0> its probe vector (an overall normalization
of O cancels below). Define A = H-E0 >= 0 and the positive spectral measure
dμ = <f, P_A(dε) f>, with M1 = <f, A f> > 0. The **energy-weighted
probability measure** is

    dν(ε) = ε dμ(ε)/M1,     ∫ dν = 1.

This is not the unweighted dynamical structure factor. Its first moment is
<f,A²f>/M1, whereas the column M1 in the 608 CSV is the **unnormalized**
first moment of μ, not the first moment of ν.

Inspection of the preserved 608 source, function response:
    u = Lambda/J
    x_sol = (A-i*u I)^(-1) f
    T608 = Re <f,x_sol> / (J² M1)
    J = alpha*N

Consequently, with F(λ) = ∫ dν(ε)/(ε²+λ²),

    T608(Lambda) = F(Lambda/J)/J²
                 = ∫ dν(ε)/(J² ε²+Lambda²).

The dimensionless (in the solver's units) scaled argument is x=J ε,
NOT ε/J. A cutoff C on x selects ε <= C/J. At fixed Lambda and C these
physical-energy scales shrink as 1/N. "Physical energy" below means the
unscaled Hamiltonian energy, not energy calibrated to SI or an experiment.
The supplied CSVs do not record alpha or C; the operator must supply the
original values (here alpha=1, C=20 as in the posted default run).

Numerical caveat throughout: these are exact mathematical inequalities
under their hypotheses, not rigorous enclosure of the true model ground
state. The source uses floating point and residuals for a candidate
ground/probe state. A small residual alone does not prove global ground
identification, uniqueness, or a certified probe error.

## SLR-610A — Exact identities

For even N, q_stag=N/2 and q_long=1 in integer momentum units.
The phase of a translation is exp(2π i q/N), so the momenta coincide at
N=2 only. The vector probes in 608 use the same local sum of Sz and same
Fourier coefficients; hence their operators coincide exactly at N=2.

The scalar operator implemented in probe is (up to the indicated Fourier
normalization) Σ_x exp(-2π i q x/N) S_x·S_(x+1), with
S_x the sum over the four local flavor spins. At N=2, q=1, it is
(S_0·S_1 - S_1·S_0)/sqrt(2) = 0, since distinct-site spin operators
commute. Gauge projection and linear momentum reduction preserve zero.
Then f=0, M1=0, so ν is undefined, not zero. The 608 skip is correct for
this exact cancellation. For N>2 the momentum labels differ (this alone
does not prove any spectral separation). Neither identity is asymptotic
evidence. The all-column N=2 tests check the actual projected source probe
in both momentum sectors, not just one approximate ground state.

## SLR-610B — Shrinking-window obstruction (proved, conditional)

Let p_N(C)=ν_N([0,C/J_N]), T_N as above. If ν_N has support at
ε>=g>0 uniformly in N, then

    T_N <= 1/(J_N² g² + Lambda²) -> 0,
    p_N(C)=0 for J_N g>C.

More generally, define
    B_N = ||f_N||²/M1_N >= ∫_(ε>0) ε^(-1) dν_N(ε).
Equality holds if f has no zero-energy component; with such a component
the RHS excludes it. By positivity,

    p_N(C) <= (C/J_N) B_N,
    T_N <= B_N/(2 J_N Lambda).

For the first bound, on 0<ε<=C/J_N, 1 <= C/(J_N ε).
For the second, re-express T as an integral against μ/M1 and use
    ε/(J² ε² + Lambda²) <= 1/(2 J Lambda)
by (J ε-Lambda)²>=0. The energy-weighted measure has no atom at zero.

Thus if B_N=o(N) at alpha>0 fixed, both weight and transform vanish.
If the vector bound holds, a positive asymptotic vector-minus-scalar
weight separation is impossible in the shrinking window, irrespective
of the scalar measure. Conversely, if p_v-p_s>=δ>0 for all large N,
then B_v,N >= δ alpha N/C. Linear or faster growth is necessary,
NOT sufficient. These conditions concern the actual microscopic model;
the archived rows omit an explicit ||f|| column but the source records
both linear residual r and conditional error e. For r>0 and e>0 its exact
formula e=||f|| r/(J Lambda M1) gives

    ||f|| = e J Lambda M1/r,
    B_N = (e J Lambda)^2 M1/r².

The archive reconstructs this *numerical* norm, and therefore B_N, from the
reported values. No reconstruction is possible from a vanishing residual;
these ratios do not establish true-ground or asymptotic error bounds.

### Near-saturation theorem for unweighted probe mass

With the exact B_N=||f||²/M1, put y=J ε/Lambda and normalize the ordinary
spectral measure to dη=dμ/||f||². The ratio

    R = 2 J Lambda T_N / B_N = E_η[2y/(1+y²)] <= 1.

Thus 1-R=E_η[(y-1)²/(1+y²)]. For any k>1, outside the interval
[1/k,k] the nonnegative integrand is at least (k-1)²/(1+k²).
Taking a lower bound R_L yields

    η([Lambda/(kJ), k Lambda/J])
        >= max(0, 1-(1-R_L)(1+k²)/(k-1)²).

This is a bound on the **unweighted** probe mass, not the energy-weighted
p used in our separation theorem. It does not establish a pole or even
an individual eigenstate's residue. For k=2 the diagnostic is
max(0,5 R_L-4). The archived norm reconstruction and response residual
supply numerical conditional versions of these bounds.

Neither of these theorems requires a uniform gap for the inverse-moment
version. They do not assert that the model satisfies the hypotheses.
A fixed physical-energy window avoids this particular shrinking-window
obstruction, but does not guarantee persistence either. If J ε
concentrates at zero, the transform instead approaches 1/Lambda² by
bounded convergence in probability. The code does not assume either regime.

## SLR-610C — Fixed-energy spectral bounds (proved, conditional)

Fix λ>0 and c>0 independently of N. Define y(ε)=1/(ε²+λ²).
On [0,c], 1/(c²+λ²)<=y<=1/λ². On (c,infinity), 0<=y<=1/(c²+λ²).
For p=ν([0,c]), splitting the integral gives

    p/(c²+λ²) <= F(λ)
      <= p/λ² + (1-p)/(c²+λ²).

With F in [L,U] the bounds are

    p >= max(0, (λ²/c²)*((c²+λ²)*L-1)),
    p <= min(1, (c²+λ²)*U).

These require no upper support cutoff on the entire spectrum.

A direct fixed-energy run calls the preserved 608 response function with
J=1 and Lambda=λ, equivalently using J=alpha*N and Lambda_N=J λ then
multiplying T608 by J². The physical cutoff c corresponds to C_N=J c.
No model Hamiltonian coefficient is changed.

### Retargeting old CSVs without recomputation

The 608 shell output gives an approximate T and conditional error e,
so F(u) lies in J²[T-e,T+e] intersected with [0,1/u²], u=Lambda/J.
Let Y=1/(ε²+u²), and h(Y)=Y/(1+(λ²-u²)Y).
Then F(λ)=E h(Y). On 0<=Y<=1/u²,
h is increasing and concave for λ>=u, convex for λ<u.
The chord through the endpoints is (u²/λ²)Y.
Jensen's inequality and the chord therefore imply (λ>=u):

    (u²/λ²)F(u) <= F(λ) <= F(u)/(1+(λ²-u²)F(u)).

Reverse the inequalities for λ<u. Both endpoint functions increase,
so substituting lower and upper bounds yields a valid retarget interval.
The code intersects fixed-cutoff bounds from retargeted F(λ) with those
from the original F(u) and fixed cutoff c. This is an inexpensive
distribution-free bound, not a reconstruction of the actual spectrum.

Linear residual error in the original solver: if r=f-(A-iλ)x_est,
||x_true-x_est||<=||r||/λ for Hermitian A. Dividing
|<f,x_true-x_est>| by M1 gives e_F<=||f|| ||r||/(λ M1).
All CSV error intervals remain conditional on the same exact A,f and
ignoring floating point rounding; they exclude true-ground error.

## SLR-610D — Uniform persistence criterion (proved implication; model open)

Fix rho, fixed physical c, even N>=N0>=4, and assume normalized
positive scalar and staggered vector probe measures exist. Write
p_a,N(c)=ν_a,N([0,c]). The target is

    liminf_(even N -> infinity) (p_v,N(c)-p_s,N(c)) > 0.

For r=1 or r=2, assume size-uniform bounds derived independently from H:

    E_v[ε^r] <= A,     E_s[1/ε] <= B,    A>0, B>0.

Then Markov's inequality yields
    p_v >= max(0, 1-A/c^r),
    p_s <= min(1, c B).
Therefore for every such N,

    p_v-p_s >= max(0,1-A/c^r)-min(1,c B)
            >= 1-A/c^r-c B.

Minimizing A/c^r+c B gives c*=(r A/B)^(1/(r+1)).
For r=1, δ*=1-2 sqrt(A B)>0 iff A B<1/4.
For r=2, δ*=1-3 (A B²/4)^(1/3)>0 iff A B²<4/27.

Hence either sufficient hypothesis produces a size-independent positive
margin at a fixed energy cutoff. A nonpositive margin does not falsify
actual spectral separation; it only makes this criterion inconclusive.

Directly computable operator quantities for investigating the hypotheses:

    E_v[ε]   = ||A_H f_v||²/M1_v,
    E_v[ε²] = <A_H f_v, A_H(A_H f_v)>/M1_v,
    E_s[1/ε] <= ||f_s||²/M1_s,

where A_H=H-E0 (distinguish it from the moment bound A). These require
only a few matrix-free actions once the ground/probe state is available.
The solver records them, along with the inverse-moment obstruction
estimates, but finitely many values do not establish uniform bounds.
The CLI uniform command evaluates the implication under externally
supplied hypotheses; it never labels the model theorem proved.

A second sufficient criterion follows directly from C: if F_v(λ)>=L_v
and F_s(λ)<=U_s uniformly, a positive difference of the corresponding
weight bounds proves persistence. Neither sufficient criterion is
necessary.

No proof of actual uniform hypotheses, N->infinity limit, relativistic
particle identification, mass determination or experimental matching
is claimed here. A finite list of responses is compatible with measures
that separate or coincide at subsequent N; a Hamiltonian-specific
argument bridging all larger N is indispensable.

## Common-scale resolvent test after the four-site calculation

At λ=5/6 and c=10/3, c²+λ²=425/36 and λ²/c²=1/16.
For lower and upper response bounds L_v and U_s, section C gives

    p_v - p_s >= ((425/36) L_v - (1700/9) U_s - 1) / 16.

Clipping the individual probabilities can improve the bound. A strictly
positive liminf of the entire numerator suffices for persistence. The
factor 1/16 applies to the entire expression. The four-site response
rows and the matching six-site archive satisfy the finite-size test
conditionally. A uniform estimate for all sufficiently large even N
remains open.
