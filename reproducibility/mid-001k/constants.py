"""Exact constants for the finite-mesh strip, sine-patch witness and soft modes."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'mid-001e'))
import replay as e
def main():
    _,edges=e.periodic_edges()
    shifts=Counter(sum(abs(x) for x in d) for _,_,d,_ in edges)
    deg=Counter(x for u,v,d,_ in edges if any(d) for x in (u,v))
    assert shifts=={0:42,1:6} and max(deg.values())==1
    assert F(e.standard_lower()['standard_bloch_lower'])==F(34421,10000)
    b=F(34421,10000);u=F(344205,100000);eta=(b-u)/4
    delta=F(1,10240000);gamma=2*eta;c=6;L=900
    m0=200*L*160000;step=2400+c
    assert F(5,(L+1)**2)<=eta/2
    assert F(200*L,m0)<=eta/2 and m0>=32*L
    assert 64*delta+F(784,m0)<=eta
    assert F(c,m0)<delta
    assert F(2*c*c,2400**2)/gamma==F(1,2)
    D=step/delta;assert D.denominator==1 and m0>=D
    source=delta/(8*(1+delta*delta))
    out={'bloch_zero_shift_edges':shifts[0],'bloch_unit_shift_edges':shifts[1],'shifted_degree_max':max(deg.values()),
         'bloch_patch_side':L,'eta':str(eta),'delta':str(delta),'gamma':str(gamma),'onset_m':m0,
         'edge_margin_lipschitz':c,'layer_width_numerator':2400,'exponent_denominator':int(D),
         'cluster_prefactor':str(F(32*c*c,1)/(delta*delta)),'linear_source_soft_floor':str(source)}
    print(json.dumps(out,sort_keys=True,indent=2))
if __name__=='__main__':main()
