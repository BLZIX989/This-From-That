"""Exact finite checks of two-sided residual and singular variational certificates."""
import json
from itertools import product
from schur import *
def main():
    # all 343 diagonal/off-diagonal integer matrices, independent determinant/trace inertia.
    counts={}
    for a,b,c in product(range(-3,4),repeat=3):
        det=a*c-b*b;tr=a+c
        expected=(1,0,1) if det<0 else ((0,0,2) if tr>0 else (2,0,0)) if det>0 else ((0,1,1) if tr>0 else (1,1,0) if tr<0 else (0,2,0))
        r=inertia([[a,b],[b,c]]);assert r==expected
        counts[str(r)]=counts.get(str(r),0)+1
    # SPD C with inverse independently solved; approximate columns deliberately rough.
    a=[[1,0],[0,2]];b=[[2,0],[1,1]];c=[[4,1],[1,3]];z=[[Q(1,2),Q(1,4)],[0,Q(1,4)]]
    res=schur_bounds(a,b,c,z,2,5)
    true=sub(matrix(a),mm(matrix(b),solve(c,transpose(matrix(b)))))
    assert psd(sub(true,res['lo']))['psd'] and psd(sub(res['hi'],true))['psd']
    k=inertia(true)[0];assert res['negative_count_interval'][0]<=k<=res['negative_count_interval'][1]
    h=[r+s for r,s in zip(matrix(a),matrix(b))]+[r+s for r,s in zip(transpose(matrix(b)),matrix(c))]
    assert inertia(h)[0]==k
    # Gauge-null example with retained x=(x1,x2), eliminated y=(y1,y2,y3); y3 null.
    a=[[3,1],[1,1]];b=[[2,0,0],[1,0,0]];c=[[2,0,0],[0,4,0],[0,0,0]]
    u=[[1,0],[0,1],[0,0]];n=[[0],[0],[1]]
    good=singular_reduce(a,b,c,u,n)
    assert good['status']=='reduced' and good['hessian']==matrix([[1,0],[0,Q(1,2)]])
    # Ward null survives reduction: alter retained block so S has a kernel.
    ward=singular_reduce([[2,1],[1,Q(1,2)]],b,c,u,n)
    assert ward['hessian']==matrix([[0,0],[0,0]]) and ward['inertia']==(0,2,0)
    bad=singular_reduce(a,[[2,0,1],[1,0,0]],c,u,n)
    assert bad['status']=='unbounded' and bad['linear_coefficient']<0
    # Reject omitted complementary direction or invalid claimed spectral enclosure.
    for func,args in [(schur_bounds,(a,[[1,0],[0,1]],[[2,0],[0,3]],[[0,0],[0,0]],3,4)),
                      (singular_reduce,(a,b,c,[[1],[0],[0]],n))]:
        try:func(*args)
        except ValueError:pass
        else:raise AssertionError('invalid certificate accepted')
    print(json.dumps({'inertia_343':counts,'schur':{'bounds':res,'exact_schur':true,'true_negative_count':k},'gauge_quotient':good,'ward_null':ward,'unbounded_witness':bad},default=str,indent=2,sort_keys=True))
if __name__=='__main__':main()
