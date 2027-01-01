#!/usr/bin/env python3
"""Finite-size diagnostics for SLR-608. No Hamiltonian modifications.
Fits are exploratory, not thermodynamic-limit certificates.
Input files must share alpha, cutoff, Hamiltonian and probe conventions.
"""
import argparse, csv, math
from collections import defaultdict
from pathlib import Path
import numpy as np

CHANNELS=('scalar','vector_staggered','vector_long')

def load(paths):
    rows={}
    for path in paths:
        with open(path,newline='') as f:
            for r in csv.DictReader(f):
                n=int(r['N']); rho=float(r['rho']); L=float(r['Lambda']); c=r['channel']
                if c not in CHANNELS or n<2 or n%2 or L<=0: raise ValueError(f'Invalid row: {r}')
                q=int(r['q']); expected=1 if c=='vector_long' else n//2
                if q!=expected: raise ValueError(f'Unexpected momentum: {r}')
                vals={k:float(r[k]) for k in ('T','conditional_error','E0','ground_residual','M1','p_lower','p_upper')}
                if not all(map(math.isfinite,[rho,L,*vals.values()])) or vals['conditional_error']<0 or vals['ground_residual']<0 or vals['M1']<=0: raise ValueError(f'Invalid numeric row: {r}')
                if not 0<=vals['p_lower']<=vals['p_upper']<=1: raise ValueError(f'Invalid probability bounds: {r}')
                vals['ground_m']=int(r['ground_m']); key=(rho,L,n,c)
                if key in rows and rows[key]!=vals: raise ValueError(f'Conflicting duplicate {key}')
                rows[key]=vals
    return rows

def ratio(a,b):
    x,y=a['T'],b['T']; ex,ey=a['conditional_error'],b['conditional_error']
    if y-ey<=0: return (math.nan,math.nan,math.nan)
    return x/y,max(0,x-ex)/(y+ey),(x+ex)/(y-ey)

def fits(ns,ys):
    ns=np.asarray(ns,float); ys=np.asarray(ys,float)
    # At least one residual degree of freedom for two-parameter models.
    if len(ns)<3: return []
    out=[]
    for p in (1.,2.):
        X=np.column_stack([np.ones(len(ns)),ns**(-p)])
        b=np.linalg.lstsq(X,ys,rcond=None)[0]; rms=np.sqrt(np.mean((X@b-ys)**2))
        loo=[]
        for i in range(len(ns)):
            mask=np.arange(len(ns))!=i
            loo.append(np.linalg.lstsq(X[mask],ys[mask],rcond=None)[0][0])
        out.append((f'offset_1/N^{p:g}',b[0],b[1],rms,min(loo),max(loo)))
    if np.all(ys>0):
        X=np.column_stack([np.ones(len(ns)),np.log(ns)])
        b=np.linalg.lstsq(X,np.log(ys),rcond=None)[0]
        pred=np.exp(X@b); out.append(('power_law',0. if b[1]<0 else (math.inf if b[1]>0 else math.exp(b[0])),b[1],np.sqrt(np.mean((pred-ys)**2)),math.nan,math.nan))
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('csv',nargs='+'); p.add_argument('--out',default='SLR609'); p.add_argument('--alpha',type=float,default=1.); p.add_argument('--cutoff',type=float,default=20.); p.add_argument('--no-plot',action='store_true'); a=p.parse_args()
    if a.alpha<=0 or a.cutoff<=0: p.error('positive alpha and cutoff required')
    rows=load(a.csv); groups=defaultdict(dict)
    for (rho,L,n,c),v in rows.items(): groups[rho,L,n][c]=v
    series=defaultdict(list); summary=[]
    for (rho,L,n),g in sorted(groups.items()):
        if len({v['ground_m'] for v in g.values()})!=1 or max(v['E0'] for v in g.values())-min(v['E0'] for v in g.values())>1e-8: raise ValueError('Inconsistent ground state within group')
        for c,v in g.items():
            T=v['T']; e=v['conditional_error']; C=a.cutoff
            lo=max(0,L*L/(C*C)*((C*C+L*L)*(T-e)-1)); hi=min(1,(C*C+L*L)*(T+e))
            if max(abs(lo-v['p_lower']),abs(hi-v['p_upper']))>1e-8: raise ValueError('Cutoff inconsistent with saved bounds')
            series[rho,L,c].append((n,T)); series[rho,L,c+'_p_lower'].append((n,lo)); series[rho,L,c+'_M1'].append((n,v['M1']))
            summary.append([rho,L,n,c,T,T-e,T+e])
        for c in ('scalar','vector_long'):
            if c in g and 'vector_staggered' in g:
                name='vector_staggered/'+c; r,lo,hi=ratio(g['vector_staggered'],g[c]); summary.append([rho,L,n,name,r,lo,hi]);
                if math.isfinite(r): series[rho,L,name].append((n,r))
        if 'vector_staggered' in g and 'scalar' in g:
            d=g['vector_staggered']['p_lower']-g['scalar']['p_upper']; series[rho,L,'certified_weight_separation'].append((n,d)); print(f'rho={rho:g} N={n}: conditional spectral-weight separation >= {d:.9g}')
    prefix=Path(a.out); prefix.parent.mkdir(parents=True,exist_ok=True)
    with open(str(prefix)+'_summary.csv','w',newline='') as f:
        w=csv.writer(f); w.writerow(['rho','Lambda','N','observable','value','conditional_lower','conditional_upper']); w.writerows(summary)
    with open(str(prefix)+'_fits.csv','w',newline='') as f:
        w=csv.writer(f); w.writerow(['rho','Lambda','observable','n_sizes','model','limit','coefficient_or_exponent','rms','loo_limit_min','loo_limit_max'])
        for (rho,L,c),pairs in sorted(series.items()):
            ns,ys=zip(*sorted(pairs)); print(f'rho={rho:g} Lambda={L:g} {c}: {list(zip(ns,ys))}')
            if len(ns)<3: print('  insufficient sizes for fit'); continue
            for fit in fits(ns,ys): w.writerow([rho,L,c,len(ns),*fit])
    if not a.no_plot:
        import matplotlib.pyplot as plt
        for rho,L in sorted({(k[0],k[1]) for k in series}):
            for tag,names in [('response',CHANNELS),('ratios',('vector_staggered/scalar','vector_staggered/vector_long')),('weight',tuple(c+'_p_lower' for c in CHANNELS)+('certified_weight_separation',))]:
                fig,ax=plt.subplots()
                for c in names:
                    pairs=series.get((rho,L,c),[])
                    if pairs:
                        ns,ys=zip(*sorted(pairs)); ax.plot(1/np.array(ns),ys,'o-',label=c)
                if tag=='weight': ax.axhline(0,color='gray',linewidth=.8)
                ax.set(xlabel='1/N (thermodynamic limit at 0)',ylabel=tag,title=f'rho={rho:g}, Lambda={L:g}'); ax.legend(); fig.tight_layout(); fig.savefig(f'{prefix}_{rho:g}_{L:g}_{tag}.png',dpi=160); plt.close(fig)
    print('Conditional errors exclude ground-state identification and finite-size model error.')
    print('J=alpha*N; fixed Lambda and cutoff select shrinking energy scales Lambda/J and C/J. See slr-610/PROOFS.md.')
    print('No extrapolation is a proof of persistence. Input alpha is user-declared, not recoverable from CSV.')
if __name__=='__main__': main()
