"""Fixed physical length, independently specified T and mu. No measured data."""
import argparse,csv,json,math
from pathlib import Path
import numpy as np
from scipy.linalg import eigh_tridiagonal

def solve(N,L,T,mu,modes=(1,2,3)):
    a=L/N; c=math.sqrt(T/mu)
    # M=mu*a I, K=T/a times path Dirichlet Laplacian.
    # Diagonalize M^-1/2 K M^-1/2 with neither frequency nor sine input.
    d=np.full(N-1,2*T/(mu*a*a)); off=np.full(N-2,-T/(mu*a*a))
    e,U=eigh_tridiagonal(d,off,select='i',select_range=(0,max(modes)-1))
    results=[]
    for m in modes:
        i=m-1; v=U[:,i]; Av=d*v; Av[:-1]+=off*v[1:]; Av[1:]+=off*v[:-1]
        f_num=math.sqrt(e[i])/(2*math.pi)
        f_lattice=c/(math.pi*a)*math.sin(m*math.pi/(2*N))
        f_limit=m*c/(2*L)
        error=(f_limit-f_num)/f_limit
        x=m*math.pi/(2*N); bound=x*x/6
        assert abs(f_num-f_lattice)/f_lattice<3e-9
        # Mathematically exact inequalities apply to analytic error; check via computed matrix with tolerance.
        assert -1e-11<=error<=bound+1e-10
        assert abs(error-(x*x/6-x**4/120))<=x**6/5040+1e-10
        results.append(dict(N=N,mode=m,a_m=a,frequency_Hz=f_num,analytic_lattice_Hz=f_lattice,continuum_Hz=f_limit,relative_error=error,relative_error_upper=bound,scaled_error=N*N*error,relative_residual=float(np.linalg.norm(Av-e[i]*v)/np.linalg.norm(d))))
    return results

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,default=Path('results'));args=ap.parse_args()
    params=json.loads(Path(__file__).with_name('benchmark.json').read_text())['string']
    rows=[]
    for n in params['intervals']:
        rows+=solve(n,params['L_m'],params['T_N'],params['mu_kg_m'],params['modes'])
    for m in params['modes']:
        last=[r for r in rows if r['mode']==m][-2:]
        rate=math.log(last[0]['relative_error']/last[1]['relative_error'],2)
        assert abs(rate-2)<0.005
        last[-1]['final_observed_order']=rate
    out=args.output;out.mkdir(parents=True,exist_ok=True)
    (out/'string.json').write_text(json.dumps(rows,indent=2)+'\n')
    with (out/'string.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])+['final_observed_order']);w.writeheader();w.writerows(rows)
    print(json.dumps([r for r in rows if r['mode']==1],indent=2))
if __name__=='__main__':main()
