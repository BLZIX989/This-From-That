#!/usr/bin/env python3
"""Controlled independent float16 vs float64 Hamiltonian replay, same sector and seed.
Read exact integer radicands; cast explicitly before sqrt. The source archive
used sqrt(int8), which NumPy promotes to float16 on the tested runtime."""
import json, numpy as np
from pathlib import Path
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from soft_modes import build

def run():
    H,c,m,ix,pw=build(10,0)
    q=H.tocsr(copy=True)
    rows=np.repeat(np.arange(H.shape[0],dtype=np.int32),np.diff(H.indptr))
    off=rows!=H.indices
    # Every nonzero off-diagonal is sign * sqrt(integer)/2.
    rad=np.rint(4*H.data[off]**2).astype(np.int8)
    assert np.max(np.abs(4*H.data[off]**2-rad)) < 1e-12
    q.data[off]=np.sign(H.data[off])*np.sqrt(rad)/2
    assert (q-q.T).nnz==0
    result={}
    for name,A in [('float64',H),('archive_style_float16',q)]:
        E,V=eigsh(A,k=2,which='SA',tol=2e-11,ncv=24,v0=np.random.default_rng(777).normal(size=A.shape[0]))
        order=np.argsort(E); E=E[order]; V=V[:,order]
        result[name]={'E':E.tolist(),'gap':float(E[1]-E[0]),'residuals':[float(np.linalg.norm(A@V[:,i]-E[i]*V[:,i])) for i in range(2)],'true_float64_residuals':[float(np.linalg.norm(H@V[:,i]-E[i]*V[:,i])) for i in range(2)]}
    result['sqrt_int8_dtype']=str(np.sqrt(np.array([24],dtype=np.int8)).dtype)
    result['maximum_matrix_element_error']=float(np.max(abs(H.data-q.data)))
    result['reference_gap_from_repo_readme']=0.0757841496301
    print(json.dumps(result,indent=2));Path(__file__).with_name('precision_check.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__': run()
