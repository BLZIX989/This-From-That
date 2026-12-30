"""Diagnostic extrapolation sensitivity; no extrapolation certified."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
def main():
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,default=Path('results'));args=p.parse_args()
    rows=json.loads((args.output/'spin_two.json').read_text());N=np.array([r['N'] for r in rows],float);g=np.array([r['gap_J'] for r in rows])
    # N=4: spin-2 tensor product on each sublattice yields A,B=0..4 once.
    levels=[(j*(j+1)-a*(a+1)-b*(b+1))//2 for a in range(5) for b in range(5) for j in range(abs(a-b),a+b+1) for _ in range(2*j+1)]
    levels.sort();assert len(levels)==625 and levels[:4]==[-20,-19,-19,-19]
    report={'exact_N4':{'dimension':len(levels),'ground':levels[0],'first_excitation':levels[1],'ground_multiplicity':levels.count(-20),'triplet_multiplicity':levels.count(-19)},'fits':[]}
    if len(N)>=4:
        for powers in [(1,),(2,),(1,2)]:
            X=np.column_stack([np.ones_like(N)]+[N**(-k) for k in powers])
            beta=np.linalg.lstsq(X,g,rcond=None)[0]; train=np.linalg.lstsq(X[:-1],g[:-1],rcond=None)[0]
            report['fits'].append(dict(model='constant+'+'+'.join('N^-'+str(k) for k in powers),intercept_J=float(beta[0]),rms_J=float(np.sqrt(np.mean((X@beta-g)**2))),N10_holdout_J=float(X[-1]@train),N10_holdout_error_J=float(X[-1]@train-g[-1])))
        def model(p,n):return np.sqrt(p[0]**2+p[1]/n**2)
        fit=least_squares(lambda p:model(p,N)-g,[.1,16],bounds=(0,np.inf))
        train=least_squares(lambda p:model(p,N[:-1])-g[:-1],[.1,16],bounds=(0,np.inf))
        report['fits'].append(dict(model='sqrt(gap_inf^2+A/N^2)',intercept_J=float(fit.x[0]),rms_J=float(np.sqrt(np.mean((model(fit.x,N)-g)**2))),N10_holdout_J=float(model(train.x,N[-1])),N10_holdout_error_J=float(model(train.x,N[-1])-g[-1])))
        report['largest_N_over_published_xi']=float(N[-1]/49);report['largest_gap_over_reference']=float(g[-1]/.0891623)
    report['interpretation']='Small N diagnostics; unconstrained negative intercepts are not physical estimates; no fit is a certified thermodynamic limit.'
    (args.output/'scaling.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
if __name__=='__main__':main()
