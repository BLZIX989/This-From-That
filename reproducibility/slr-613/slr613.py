"""Projected resolvents and paired variational bounds for TFT-SLR-613."""
from pathlib import Path
import argparse
import csv
import json
import sys
import numpy as np
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import eigsh, cg, LinearOperator
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(HERE.parent), str(ROOT/'computational/slr-611')]
Z = 5/6
C = 10/3


def response(H, Q, z, E0, omega):
    """Galerkin trial in the orthogonal complement of a simple ground candidate."""
    f = Q @ omega
    f -= omega*(omega @ f)
    K = H-E0*eye(H.shape[0], format='csr')
    m = f @ (K @ f)
    if m <= 1e-12 or z <= 0:
        raise ValueError('require positive first moment and frequency')
    def project(x):
        return x-omega*(omega @ x)
    def matvec(x):
        return project(K @ (K @ project(x)))+z*z*x
    A = LinearOperator(H.shape, matvec=matvec, dtype=float)
    x, info = cg(A, f, rtol=2e-11, maxiter=5000)
    if info:
        raise RuntimeError(info)
    x = project(x)
    r = f-K@(K@x)-z*z*x
    value = f@(K@x)/m
    lower = value + r@(K@x)/m
    width = (r@r)/(2*z*m)
    # Roundoff is not enclosed, so retain diagnostics separately.
    return dict(M1=m, F=value, lower=lower, residual=np.linalg.norm(r),
                width=width, upper=lower+width)


def pair(v, u):
    excess = v-16*u-36/425
    return dict(v_lower=v, s_upper=u, excess=excess, separation=425/576*excess)


def probes(states):
    # Original four-site, all-flag scalar bond and staggered total spin.
    idx = {state:i for i, state in enumerate(states)}
    can, sizes = {}, {}
    for b, h in states:
        orbit = {sum(((b >> (4*x+f)) & 1) << (4*x+(f^g))
                     for x in range(4) for f in range(4)) for g in range(4)}
        sizes[b] = len(orbit)
        can.update({a:b for a in orbit})
    r, c, v = [], [], []
    vector = np.zeros(len(states))
    for i, (b,h) in enumerate(states):
        diagonal = 0.
        for x in range(4):
            phase = (-1)**x/2
            vector[i] += phase*(2-((b >> (4*x)) & 15).bit_count())
            for f in range(4):
                for g in range(4):
                    a, j = 4*x+f, 4*((x+1)%4)+g
                    flip = ((b >> a) ^ (b >> j)) & 1
                    diagonal += phase*(.25-.5*flip)
                    if flip:
                        q = can[b ^ (1 << a) ^ (1 << j)]
                        r.append(idx[q,h])
                        c.append(i)
                        v.append(phase*.5*np.sqrt(sizes[b]/sizes[q]))
        r.append(i)
        c.append(i)
        v.append(diagonal)
    scalar = coo_matrix((v,(r,c)),shape=(len(states),)*2).tocsr()
    if np.linalg.norm((scalar-scalar.T).data)>1e-10:
        raise ValueError('non-Hermitian scalar')
    from scipy.sparse import diags
    return diags(vector), scalar


def ground(H):
    e, V = eigsh(H, k=2, which="SA", tol=1e-12,
                 v0=np.random.default_rng(613).normal(size=H.shape[0]))
    if e[1]-e[0]<1e-9:
        raise ValueError("ground multiplicity unresolved")
    return e[0], V[:,0], np.linalg.norm(H@V[:,0]-e[0]*V[:,0])


def trials(H, Q, e, o):
    """Fixed-depth trials. Re-evaluate true residuals for each iterate."""
    K = H-e*eye(H.shape[0],format='csr')
    f = Q@o
    f -= o*(o@f)
    m = f@(K@f)
    if m <= 0:
        raise ValueError("undefined measure")
    def A(x):
        return K@(K@x)+Z*Z*x
    x = np.zeros_like(f)
    r = f.copy()
    p = r.copy()
    for depth in range(1, 129):
        Ap = A(p)
        rr = r@r
        if rr > 1e-28:
            step = rr/(p@Ap)
            x += step*p
            r -= step*Ap
            p = r+(r@r)/rr*p
        residual = f-A(x)
        q = (f+residual)@(K@x)/m
        yield depth, q, q+residual@(K@residual)/(Z*Z*m)


def rings(history):
    from tft_solver import build
    X, states = build(4,0,8)
    H1, ref = build(4,1,8)
    if states != ref:
        raise ValueError('basis mismatch')
    vector, scalar = probes(states)
    for rho in [1, 2, 4, 6, 8, 9, 12, 16, 32, 64]:
        H = X+rho*(H1-X)
        e, o, err = ground(H)
        v, s = [response(H,q,Z,e,o) for q in (vector,scalar)]
        if rho in (9,64):
            for (d,lo,_),(_,_,hi) in zip(trials(H,vector,e,o),trials(H,scalar,e,o)):
                history.append(dict(N=4,rho=rho,steps=d,**pair(lo,hi)))
        yield dict(N=4,rho=rho,E0=e,ground_residual=err,
                   **pair(v['lower'],s['upper']),v_res=v['residual'],s_res=s['residual'],
                   v_width=v['width'],s_width=s['width'])


def electronics():
    from electronic_moments import block
    from scipy.linalg import eigh
    (hu,he,T,Q), dim = block(4)
    archive = json.loads((ROOT/'computational/slr-611/electronic_results.json').read_text())
    for row in archive['rows']:
        t = row['t']
        H = hu+he+t*T
        e,o,err = ground(H)
        if abs(e-row['ground_energy'])>1e-9:
            raise ValueError('611 ground mismatch')
        result = response(H,Q,Z,e,o)
        # Independent sum over the projected-sector spectrum, validation only.
        vals,V = eigh(H.toarray())
        E = vals[1:]-vals[0]
        w = E*(V[:,1:].T@(Q@V[:,0]))**2
        direct = (w@(1/(E**2+Z**2)))/w.sum()
        yield dict(t=t,dimension=dim,ground_residual=err,**result,spectral_F=direct,
                   p_lower=max(0,((C*C+Z*Z)*result['lower']-1)/16),
                   p_direct=w[E<=C].sum()/w.sum())


def archive():
    with (HERE/'../slr-611/results/comparison.csv').open() as src:
        for r in csv.DictReader(src):
            yield dict(N=int(r['N']),rho=int(r['rho']),
                       **pair(float(r['vector_F_lower']),float(r['scalar_F_upper'])))


def save(path, rows):
    rows = list(rows)
    with path.open('w',newline='') as f:
        out = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=Path('replay'))
    parser.add_argument('--solve',action='store_true')
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    save(args.out/'paired.csv',archive())
    if args.solve:
        save(args.out/'electronic.csv',electronics())
        history = []
        save(args.out/'ring.csv',rings(history))
        save(args.out/'trials.csv',history)
