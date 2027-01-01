#!/usr/bin/env python3
"""SLR-611: finite original-Fock two-cell benchmark, not the full FM geometry.
Uses exactly the archived BRIDGE-005 signed-Fock construction and its one-orbit,
one-link tree gauge fixing. All half-filled magnetization sectors are considered;
spin flip relates negative sectors. No exchange-only replacement of H.
"""
import argparse, importlib.util, itertools, math, json, platform
from collections import Counter
from pathlib import Path
import numpy as np
import scipy
import scipy.sparse as sp
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh
ROOT=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location("electronic",ROOT/"computational/bridge-005/electronic_certificate.py")
e=importlib.util.module_from_spec(spec); spec.loader.exec_module(e)
def block(nup):
    B=[sum(1<<(2*i) for i in up)+sum(1<<(2*i+1) for i in dn)
       for up,dn in itertools.product(itertools.combinations(range(8),nup),itertools.combinations(range(8),8-nup))]
    ix={b:i for i,b in enumerate(B)}
    seen=set(); rows=[]; cols=[]; vals=[]; d=0
    for b in B:
        if b in seen: continue
        orbit=Counter()
        for g in range(4):
            t,sg=e.permute(b,e.perm(g,g)); orbit[t]+=sg
        seen.update(orbit)
        norm=math.sqrt(sum(v*v for v in orbit.values()))
        if norm:
            for t,v in orbit.items():
                if v: rows.append(ix[t]); cols.append(d); vals.append(v/norm)
            d+=1
    P=sp.coo_matrix((vals,(rows,cols)),shape=(len(B),d)).tocsr()
    I=sp.eye(len(B),format="csr")
    U=e.diag(B,lambda b:e.bad(b,8))/2
    E=I-sum((e.mat(B,lambda b,g=g:[e.permute(b,e.perm(0,g))]) for g in range(4)),start=0)/4
    T=e.mat(B,lambda b:[t for i in range(8) for src,dst in ((i,i+8),(i+8,i)) if (t:=e.hop(b,src,dst)) is not None])
    # gauge-invariant spin density difference, spin z=sum(up-down)/2 per cell
    def q(b):
        l=b&255; r=b>>8
        return ((l&85).bit_count()-(l&170).bit_count()-(r&85).bit_count()+(r&170).bit_count())/(2*math.sqrt(2))
    Q=sp.diags([q(b) for b in B],format="csr")
    assert e.maxabs(P.T@P-sp.eye(d))<1e-12
    ops=[U,E,T,Q]; reduced=[(P.T@x@P).tocsr() for x in ops]
    assert all(e.maxabs(x@P-P@y)<1e-12 for x,y in zip(ops,reduced))
    return reduced,d

def main():
    a=argparse.ArgumentParser();a.add_argument("--out",type=Path,default=Path(__file__).with_name("electronic_results.json"));args=a.parse_args()
    blocks={i-4:block(i) for i in range(4,9)}
    assert blocks[0][1]+2*sum(v[1] for m,v in blocks.items() if m)==3270
    out=dict(scope="BRIDGE-005 identity-spin one-orbit two-cell electronic benchmark; not full FM geometry; numerical, not interval enclosure",versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),rows=[])
    for t in [.05,.1,.3]:
        U=kappa=1.; J=t*t/U
        energies={}; eigs={}
        for m,(ops,d) in blocks.items():
            hu,he,T,Q=ops
            H=U*hu+kappa*he+t*T
            assert e.maxabs(H-H.T)<1e-12
            if m==0:
                vals,V=eigh(H.toarray()); eigs[m]=(H,Q,vals,V)
                energies[m]=float(vals[0])
            else:
                energies[m]=float(eigsh(H,k=1,which="SA",return_eigenvectors=False,tol=1e-12,v0=np.cos(np.arange(d)+.1))[0]) if d>2 else float(np.linalg.eigvalsh(H.toarray())[0])
        H,Q,vals,V=eigs[0]; E0=vals[0]
        assert abs(E0-min(energies.values()))<1e-9
        # Full ground space within the preserved Sz=0 sector; source preserves Sz.
        gap=vals-E0; pos=gap>1e-9; g=V[:,0]
        f=Q@g; overlaps=V.T@f
        weights=overlaps[pos]**2; Es=gap[pos]; f=V[:,pos]@overlaps[pos]
        M0=float(weights.sum()); M1=float(weights@Es); Mm=float(weights@(1/Es))
        m3=float(weights@(Es**3))
        assert np.isclose(M0,np.vdot(f,f).real,rtol=1e-10)
        assert np.isclose(M1,np.vdot(f,H@f-E0*f).real,rtol=1e-9)
        assert M0*M0<=Mm*M1+1e-10
        p=[]
        for r in [1,2,5,10,20,100]:
            R=r*J
            actual=float((weights[Es<=R]@Es[Es<=R])/M1)
            lower=max(0,M0-M1/R)**2/(Mm*M1)
            assert actual>=lower-1e-10
            p.append(dict(R_over_J=r,R=R,actual=actual,lower=lower))
        # Independently reconstruct inverse by evaluating projected solve via eigensystem.
        sol=V[:,pos]@(overlaps[pos]/Es)
        assert np.linalg.norm(H@sol-E0*sol-f)<1e-8
        row=dict(t=t,U=U,kappa=kappa,J=J,ground_energy=float(E0),ground_sector_minima=energies,
                 ground_dim_Sz0=int((~pos).sum()),gap_Sz0=float(Es[0]),ground_residual=float(np.linalg.norm(H@g-E0*g)),
                 M0=M0,M1=M1,Mminus1=Mm,M3=m3,mean_energy=M1/M0,mean_energy_over_J=M1/(M0*J),
                 coherence=M0*M0/(Mm*M1),M3_over_M1=m3/M1,solve_residual=float(np.linalg.norm(H@sol-E0*sol-f)),spectral_fractions=p)
        out["rows"].append(row)
        print("t",t,"mean/J",row["mean_energy_over_J"],"coherence",row["coherence"],"p@20J",p[-2],flush=True)
    args.out.write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
if __name__=="__main__":main()
