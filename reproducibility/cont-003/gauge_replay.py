#!/usr/bin/env python3
"""Exact rational quaternion models of arbitrary overlap unitaries.
These are gauge-covariance/Gram regression cases, not calculated physical spectra.
"""
import sys,json,random
from fractions import Fraction as F
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'computational/exact-certificates'))
from exact import psd

def transpose(a):return list(map(list,zip(*a)))
def mul(a,b):
    bt=transpose(b)
    return [[sum(x*y for x,y in zip(r,c)) for c in bt] for r in a]
def sub(a,b):return [[x-y for x,y in zip(r,s)] for r,s in zip(a,b)]
def scale(a,v):return [[x*v for x in r] for r in a]
def eye(n):return [[F(i==j) for j in range(n)] for i in range(n)]
def qmat(q):
    a,b,c,d=q
    return [[a,-b,-c,-d],[b,a,-d,c],[c,d,a,-b],[d,-c,b,a]]
def quat(rng):
    a,b,c=(F(rng.randint(-2,2)) for _ in range(3));r=a*a+b*b+c*c
    return qmat(((1-r)/(1+r),2*a/(1+r),2*b/(1+r),2*c/(1+r)))
def block(rows):
    return [[x for b in r for x in b[k]] for r in rows for k in range(4)]
def inverse(a):
    n=len(a);A=[list(r)+s for r,s in zip(a,eye(n))]
    for j in range(n):
        k=next(i for i in range(j,n) if A[i][j]);A[j],A[k]=A[k],A[j]
        a=A[j][j];A[j]=[x/a for x in A[j]]
        for i in range(n):
            if i!=j and A[i][j]:
                c=A[i][j];A[i]=[x-c*y for x,y in zip(A[i],A[j])]
    return [r[n:] for r in A]
def blockdiag(G):
    return block([[g if i==j else scale(eye(4),0) for j in range(len(G))] for i,g in enumerate(G)])
def main():
    root=Path(__file__).resolve().parents[2]
    P=[[F(v) for v in r] for r in json.loads((root/'research/CONT/002/overlap-results.json').read_text())['overlap_fraction_rows']]
    rng=random.Random(3003);I=eye(16);pure=[a for a,r in enumerate(P) if max(r)==1]
    counts=0
    for trial in range(8):
        U=[[eye(4) if trial==0 else quat(rng) for _ in range(4)] for _ in P]
        assert all(mul(transpose(U[a][i]),U[a][i])==eye(4) for a,r in enumerate(P) for i,p in enumerate(r) if p)
        M=block([[scale(U[a][i],p) for i,p in enumerate(r)] for a,r in enumerate(P)])
        G=scale(mul(transpose(M),M),F(1,8))
        R=[M[4*a+k] for a in pure for k in range(4)]
        assert scale(mul(transpose(R),R),F(1,8))==scale(I,F(1,2))
        assert all(G[i][i]==F(43,60) for i in range(16))
        inv=inverse(G);assert mul(G,inv)==I
        mixed=sub(I,scale(inv,F(1,2)))
        # Verify all three matrix inequalities exactly, via rational PSD.
        for A in (sub(G,scale(I,F(1,2))),sub(I,G),sub(mixed,sub(G,scale(I,F(1,2))))):
            out=psd(A);assert out['psd'];counts+=1
        assert all(mixed[i][i]>=F(13,60) for i in range(16))
        # Independently change each fine and coarse local frame.
        cf=[quat(rng) for _ in range(4)];ff=[quat(rng) for _ in P]
        gp=blockdiag(cf)
        Mg=block([[scale(mul(ff[a],mul(U[a][i],transpose(cf[i]))),p) for i,p in enumerate(r)] for a,r in enumerate(P)])
        Gg=scale(mul(transpose(Mg),Mg),F(1,8))
        assert Gg==mul(gp,mul(G,transpose(gp)))
    print(json.dumps({'scope':'eight exact rational quaternion regression cases; arbitrary-frame Gram covariance; not actual CAL mixed spectrum','cases':8,'gram_psd_checks':counts,'constant_pure_gram':'1/2','mixed_diagonal_floor':'13/60'},indent=2,sort_keys=True))
if __name__=='__main__':main()
