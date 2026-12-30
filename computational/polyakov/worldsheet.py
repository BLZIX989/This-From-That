"""Exact facewise classical Polyakov action on supplied affine charts.

All computations use rational arithmetic. Metrics requiring irrational
densities are outside this exact certificate implementation.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt

def dot(x, y):
    return sum((a*b for a, b in zip(x, y, strict=True)), Q(0))

@dataclass(frozen=True)
class Sym2:
    a: Q
    b: Q
    c: Q

    def __post_init__(self):
        for name in ("a", "b", "c"):
            value = getattr(self, name)
            if not isinstance(value, (int, Q)):
                raise TypeError("exact rational entries required")
            object.__setattr__(self, name, Q(value))

    def det(self):
        return self.a*self.c-self.b*self.b

    def scale(self, k):
        return Sym2(k*self.a, k*self.b, k*self.c)

    def inverse(self):
        return Sym2(self.c, -self.b, self.a).scale(1/self.det())

    def contract(self, other):
        return self.a*other.a+2*self.b*other.b+self.c*other.c

    def __sub__(self, other):
        return Sym2(self.a-other.a, self.b-other.b, self.c-other.c)

def density(h, signature):
    d = h.det()
    if signature == "euclidean":
        if d <= 0 or h.a <= 0:
            raise ValueError("positive definite metric required")
    elif signature == "lorentzian":
        if d >= 0:
            raise ValueError("Lorentzian metric required")
    else:
        raise ValueError("unknown signature")
    d = abs(d)
    n, m = isqrt(d.numerator), isqrt(d.denominator)
    if n*n != d.numerator or m*m != d.denominator:
        raise ValueError("irrational density outside exact rational benchmark")
    return Q(n, m)

def sign(signature):
    if signature not in ("euclidean", "lorentzian"):
        raise ValueError("unknown signature")
    return 1 if signature == "euclidean" else -1

def stress(h, gamma, tension=Q(1)):
    return (gamma-h.scale(h.inverse().contract(gamma)/2)).scale(tension)

def action(h, gamma, area=Q(1), tension=Q(1), signature="euclidean"):
    if area <= 0 or tension <= 0:
        raise ValueError("positive chart area and tension required")
    return sign(signature)*tension*area*density(h, signature)*h.inverse().contract(gamma)/2

def inverse_variation(h, gamma, delta_inverse, area=Q(1), tension=Q(1),
                      signature="euclidean"):
    return sign(signature)*area*density(h, signature)*stress(h, gamma, tension).contract(delta_inverse)/2

def covariant_variation(h, gamma, delta, area=Q(1), tension=Q(1),
                        signature="euclidean"):
    # derivative of the inverse, -h^{-1} delta h h^{-1}
    k = h.inverse()
    a,b,c = k.a,k.b,k.c
    p,q,r = delta.a,delta.b,delta.c
    dk = Sym2(-(a*a*p+2*a*b*q+b*b*r),
              -(a*b*p+(a*c+b*b)*q+b*c*r),
              -(b*b*p+2*b*c*q+c*c*r))
    return inverse_variation(h, gamma, dk, area, tension, signature)

def independent_covariant_derivative(h, gamma, delta, area=Q(1),
                                     tension=Q(1), signature="euclidean"):
    # Independently differentiate the adjugate/determinant quotient:
    # S = sign*T*A/2 * sqrt(|d|) * N/d.
    d = h.det()
    s = density(h, signature)
    dd = delta.a*h.c+h.a*delta.c-2*h.b*delta.b
    n = h.c*gamma.a-2*h.b*gamma.b+h.a*gamma.c
    dn = delta.c*gamma.a-2*delta.b*gamma.b+delta.a*gamma.c
    return sign(signature)*tension*area*s*(dn/d-n*dd/(2*d*d))/2

def independent_inverse_derivative(h, gamma, delta, area=Q(1),
                                   tension=Q(1), signature="euclidean"):
    k = h.inverse()
    # S(k)=sign*T*A/2 * tr(k gamma)/sqrt(|det k|).
    dd = delta.a*k.c+k.a*delta.c-2*k.b*delta.b
    return sign(signature)*tension*area*density(h, signature)*(
        delta.contract(gamma)-k.contract(gamma)*dd/(2*k.det()))/2

def triangle(chart, embedding, target_signs):
    """Return exact reference area and induced metric for an affine triangle."""
    if len(chart) != 3 or len(embedding) != 3 or not target_signs:
        raise ValueError("three vertices and a nonempty target required")
    if any(len(v) != 2 for v in chart) or any(len(v) != len(target_signs) for v in embedding):
        raise ValueError("incompatible chart or target dimensions")
    if any(s not in (-1, 1) for s in target_signs):
        raise ValueError("diagonal target signs must be +1 or -1")
    if any(not isinstance(x, (int,Q)) for v in (*chart,*embedding) for x in v):
        raise TypeError("exact rational vertices required")
    u,v = [tuple(Q(b)-Q(a) for a,b in zip(chart[0], point)) for point in chart[1:]]
    d = u[0]*v[1]-u[1]*v[0]
    if not d:
        raise ValueError("degenerate reference triangle")
    e,f = [tuple(Q(b)-Q(a) for a,b in zip(embedding[0],point)) for point in embedding[1:]]
    dx = tuple((a*v[1]-b*u[1])/d for a,b in zip(e,f))
    dy = tuple((-a*v[0]+b*u[0])/d for a,b in zip(e,f))
    def inner(a,b):
        return dot(a, tuple(s*x for s,x in zip(target_signs,b)))
    return abs(d)/2, Sym2(inner(dx,dx),inner(dx,dy),inner(dy,dy))

def grid(n):
    if not isinstance(n, int) or n < 1:
        raise ValueError("positive integer refinement required")
    for i in range(n):
        for j in range(n):
            a,b,c,d = ((Q(x,n),Q(y,n)) for x,y in ((i,j),(i+1,j),(i,j+1),(i+1,j+1)))
            yield (a,b,d)
            yield (a,d,c)

def experiment(n, signature, variable=True, affine=False):
    total = Q(0)
    signs = (1,1) if signature == "euclidean" else (-1,1)
    base = Sym2(signs[0],0,1)
    for i, face in enumerate(grid(n)):
        if affine:
            X = face
        elif signature == "euclidean":
            X = tuple((x*x,y*y) for x,y in face)
        else:
            X = tuple((x,y*y) for x,y in face)
        area, gamma = triangle(face,X,signs)
        h = base.scale(Q(i%7+1,3)) if variable else base
        total += action(h,gamma,area,signature=signature)
    return total

def nonconformal_experiment(n):
    """h=diag(1+x,1/(1+x)), sampled at strip midpoints.
    X=(x+x^2/2,y^2); exact continuum action is 7/4.
    """
    total=Q(0)
    for face in grid(n):
        xmid=(min(x for x,y in face)+max(x for x,y in face))/2
        k=1+xmid
        h=Sym2(k,0,1/k)
        X=tuple((x+x*x/2,y*y) for x,y in face)
        A,gamma=triangle(face,X,(1,1))
        total+=action(h,gamma,A)
    return total

def quadrilateral_directions(vertices, eps_left, eps_right):
    """Historical centered chart stencil, Eq. (278)-(279), order 00,10,01,11."""
    if eps_left <= 0 or eps_right <= 0:
        raise ValueError("positive chart spacings required")
    a,b,c,d=vertices
    return (tuple((Q(y)-Q(x)+Q(w)-Q(z))/(2*eps_left)
                  for x,y,z,w in zip(a,b,c,d,strict=True)),
            tuple((Q(z)-Q(x)+Q(w)-Q(y))/(2*eps_right)
                  for x,y,z,w in zip(a,b,c,d,strict=True)))

def switch_delta(vertices, tension=Q(1), spacing=Q(1)):
    """WP.172: switch ab,bc,cd -> ac,bc,bd; supplied embedding."""
    if tension <= 0 or spacing <= 0:
        raise ValueError("positive tension and spacing required")
    a,b,c,d=vertices
    return Q(tension)/Q(spacing)*dot(tuple(Q(x)-Q(y) for x,y in zip(a,d,strict=True)),
                               tuple(Q(x)-Q(y) for x,y in zip(b,c,strict=True)))
