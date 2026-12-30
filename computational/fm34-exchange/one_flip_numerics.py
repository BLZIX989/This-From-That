"""Numerical Ritz diagnostics for one spin flip around the polarized state.
These are not ground-state excitations and residuals do not certify eigenvalue order.
"""
import json
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
from exchange_certificate import lift_graph
from geometry_base import regular, chain
base=regular();results=[]
for k in (1,2,4,8,16):
    adj,meta=lift_graph(chain(base,k));n=len(adj)
    ind=np.array([v for nb in adj for v in sorted(nb)],dtype=np.int32)
    A=csr_matrix((np.ones(4*n),ind,np.arange(0,4*n+1,4,dtype=np.int32)),shape=(n,n))
    # Shift-invariant eigsh LA on adjacency, fixed random initial vector.
    e,V=eigsh(A,k=4,which='LA',tol=1e-10,ncv=32,maxiter=100000,v0=np.random.default_rng(34).normal(size=n))
    ix=np.argsort(e)[::-1];e=e[ix];V=V[:,ix]
    res=np.linalg.norm(A@V-V*e,axis=0)
    assert abs(e[0]-4)<1e-8 and max(res)<1e-7
    lap=4-e
    row=dict(blocks=k,lift_sites=n,laplacian_estimates=lap.tolist(),residual_norms=res.tolist(),energy_spacing_from_polarized_top_over_J=float(2*lap[1]))
    print(json.dumps(row),flush=True);results.append(row)
    Path(__file__).with_name("one_flip_results.json").write_text(json.dumps(results,indent=2)+"\n")
