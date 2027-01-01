"""SLR-610B/C/D: scale-aware spectral bounds.

All mathematical bounds assume an exact positive, energy-weighted probability
measure and exact parameters. Floating-point evaluations are not interval
arithmetic certificates. Numerical residuals alone do not certify the ground.
"""
from math import isfinite, sqrt


def positive(*values):
    if not all(isfinite(x) and x > 0 for x in values):
        raise ValueError("expected finite positive parameters")


def nonnegative(*values):
    if not all(isfinite(x) and x >= 0 for x in values):
        raise ValueError("expected finite nonnegative parameters")


def response_interval(t, error, lam):
    positive(lam)
    nonnegative(t, error)
    lo, hi = max(0., t-error), min(1/lam**2, t+error)
    if lo > hi:
        raise ValueError("response interval inconsistent with probability measure")
    return lo, hi


def weight_bounds(lo, hi, lam, cutoff):
    """Bounds on P(energy <= cutoff) from integral 1/(energy²+lam²)."""
    positive(lam, cutoff)
    nonnegative(lo, hi)
    if lo > hi or hi > 1/lam**2*(1+1e-12):
        raise ValueError("invalid response interval")
    k = cutoff**2 + lam**2
    return max(0., lam**2/cutoff**2*(k*lo-1)), min(1., k*hi)


def convert_608_interval(t, error, N, alpha, Lambda):
    """Actual source: u=Lambda/J, T608=F(u)/J², J=alpha*N."""
    positive(N, alpha, Lambda)
    J = alpha*N
    lo, hi = response_interval(t, error, Lambda)
    return Lambda/J, J**2*lo, J**2*hi


def retarget(lo, hi, old_lam, new_lam):
    """Sharp distribution-free envelopes from a single resolvent value.
    Jensen and secant bounds for y/(1+(new_lam²-old_lam²)y).
    Inputs and outputs are physical-energy response F, not T608.
    """
    positive(old_lam, new_lam)
    nonnegative(lo, hi)
    if lo > hi or hi > 1/old_lam**2*(1+1e-12):
        raise ValueError("invalid response interval")
    k = new_lam**2 - old_lam**2
    def f(y):
        return y/(1+k*y)
    ratio = (old_lam/new_lam)**2
    # Endpoints of the feasible expectation interval; both maps increasing.
    a, b = ((ratio*lo, f(hi)) if k >= 0 else (f(lo), ratio*hi))
    return max(0., a), min(1/new_lam**2, b)


def shrinking_window_bounds(N, alpha, Lambda, cutoff, gap):
    """If the normalized spectral support is above a uniform physical gap.
    Return response upper bound and weight upper bound (zero only once
    the actual physical cutoff is strictly below the gap).
    """
    positive(N, alpha, Lambda, cutoff, gap)
    J = alpha*N
    return 1/((J*gap)**2+Lambda**2), (0. if J*gap > cutoff else 1.)


def moment_bounds(cutoff, *, vector_moment=None, order=2, scalar_inverse1=None):
    """p_v >= 1-E_v[energy^r]/c^r, p_s <= c E_s[1/energy].
    A provided bound on norm(f_s)^2/M1 is also a valid inverse1 upper bound,
    even if f_s has ground-space components. No assumptions about poles.
    """
    positive(cutoff)
    if order not in (1, 2):
        raise ValueError("supported moment orders: 1, 2")
    lv, us = 0., 1.
    if vector_moment is not None:
        nonnegative(vector_moment)
        lv = max(0., 1-vector_moment/cutoff**order)
    if scalar_inverse1 is not None:
        nonnegative(scalar_inverse1)
        us = min(1., cutoff*scalar_inverse1)
    return lv, us


def uniform_moment_criterion(A, B, order=2, cutoff=None):
    """Sufficient certificate IF A,B are rigorous uniform upper bounds
    for E_v[energy^r] and E_s[1/energy] across every even N >= N0.
    The software cannot establish this quantifier from a finite dataset.
    """
    positive(A, B)
    if order not in (1, 2):
        raise ValueError("supported moment orders: 1, 2")
    if cutoff is None:
        cutoff = (order*A/B)**(1/(order+1))
    positive(cutoff)
    lv, us = moment_bounds(cutoff, vector_moment=A, order=order,
                           scalar_inverse1=B)
    return dict(order=order, A=A, B=B, cutoff=cutoff,
                vector_lower=lv, scalar_upper=us, delta=lv-us,
                raw_margin=1-A/cutoff**order-B*cutoff,
                positive_under_hypotheses=lv>us,
                unconditional_model_theorem=False)


def inverse_moment_obstruction(N, alpha, Lambda, cutoff, B):
    """610B: B >= ||f||²/M1 (or true inverse moment).
    p(C/J) <= CB/J and T608 <= B/(2 J Lambda).
    Hence B=o(N) rules out positive persistent shrinking-window weight.
    """
    positive(N, alpha, Lambda, cutoff)
    nonnegative(B)
    J = alpha*N
    return dict(response_upper=min(1/Lambda**2, B/(2*J*Lambda)),
                weight_upper=min(1., cutoff*B/J))


def recover_608_probe_norm(M1, error, residual, J, Lambda):
    """Recover the numerical probe norm from the source's error identity.
    No certified ground/probe error is implied. A zero residual gives no
    norm information and must be treated as missing by the caller.
    """
    positive(M1, error, residual, J, Lambda)
    return error * J * Lambda * M1 / residual


def concentration_lower(t_lower, B, J, Lambda, factor=2.):
    """610B: lower bound for UNWEIGHTED normalized probe mass in
    [Lambda/(J*factor), factor*Lambda/J], given exact B=||f||²/M1.
    Uses T/(B/(2 J Lambda)) = E_mu[2y/(1+y²)], y=J ε/Lambda.
    """
    nonnegative(t_lower)
    positive(B,J,Lambda,factor)
    if factor<=1: raise ValueError("factor must exceed 1")
    saturation=t_lower*2*J*Lambda/B
    if saturation>1+1e-10:
        raise ValueError("response exceeds inverse-moment ceiling")
    deficit=(factor-1)**2/(1+factor**2)
    return max(0.,min(1.,1-(1-min(1.,saturation))/deficit))
