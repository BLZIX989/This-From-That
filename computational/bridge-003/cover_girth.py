"""Reconstruct five flag-orbit covers and certify short-cycle exclusions.
BFS from every vertex processes depth 0 through 4 (or less when a shorter cycle is found). This rules out shorter cycles.
The archived pentagon double lift supplies a length-10 cycle; covers bipartite.
"""
from geometry_base import regular,chain
from exchange_certificate import lift_graph
from pathlib import Path
import json
def girth_at_most_10(adj):
    best=10
    witness=None
    for s in range(len(adj)):
        # Search to depth floor((best-1)/2). Cross edge detects a closed walk;
        # for same tree branches it might overestimate, never underestimate.
        depth={s:0}; par={s:-1}; queue=[s]
        for u in queue:
            if depth[u]>=best//2:continue
            for v in adj[u]:
                if v not in depth:
                    depth[v]=depth[u]+1;par[v]=u;queue.append(v)
                elif par[u]!=v and par[v]!=u:
                    k=depth[u]+depth[v]+1
                    if k<best or (k==best and witness is None):
                        p=[u];q=[v]
                        while par[p[-1]]!=-1:p.append(par[p[-1]])
                        while par[q[-1]]!=-1:q.append(par[q[-1]])
                        while len(p)>1 and len(q)>1 and p[-2]==q[-2]:p.pop();q.pop()
                        assert p[-1]==q[-1]
                        cyc=p+q[-2::-1]
                        assert len(cyc)==len(set(cyc)) and all(y in adj[x] for x,y in zip(cyc,cyc[1:]+cyc[:1]))
                        if len(cyc)<=best:best=len(cyc);witness=cyc
        if best==4:break
    return best,witness
def witness_valid(w,g):return w is not None and len(w)==g
if __name__=='__main__':
    base=regular(); out=[]
    for k in (1,2,4,8,16):
        adj,meta=lift_graph(chain(base,k));g,w=girth_at_most_10(adj)
        assert g in (4,6,8,10) and witness_valid(w,g)
        row=dict(k=k,N=meta['sites'],M=len(adj),girth=g,witness=w)
        out.append(row); print(row,flush=True)
    Path(__file__).with_name('cover_girth_results.json').write_text(json.dumps(out,indent=2)+'\n')
