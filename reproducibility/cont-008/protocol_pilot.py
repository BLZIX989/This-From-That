#!/usr/bin/env python3
"""Deterministic mutation/repair pilot for TFT-RP-001, not an LLM A/B experiment.
All fixtures are predeclared. Exact rational oracle and scope gates are independent of the proposed record.
"""
from fractions import Fraction as F
from copy import deepcopy
import json
B=F(7,2);t=F(1,40);D=(F(-4), F(0), F(67,20))
s=lambda z:sum(1/(z-d) for d in D)
g=1+sum(1/(B-d)**2 for d in D)
remainder=t*t*sum(1/((B-d)**2*(B-t-d)) for d in D)
# Schur difference includes the retained spectral diagonal -t.
correct={
 'pencil_sign':('scalar-exact',str(-t*g-remainder)),
 'metric_derivative':('scalar-exact',str(g)),
 'self_energy_floor':('scalar-exact',str(F(3,8))),
 'metric_floor':('scalar-exact',str(F(67,64))),
 'curvature_bound':('scalar-exact',str(t*t/(F(1,20)-t))),
 'ground_metric_rayleigh':('scalar-exact',str((B-F(1)-s(B))/g)),
 'finite_to_infinite_scope':('finite-only','actual mesh 1 and 2'),
 'clock_scope':('conditional','A is a reference clock, not physically selected'),
 'projector_scope':('conditional','an independently certified cutoff gap is required'),
 'physical_scope':('open','interacting Gauss-law refinement remains open'),
}
# Cases deliberately contain correct and faulty versions; known truth, not blind data.
mutations={
 'pencil_sign':str(-t*g+remainder),
 'metric_derivative':str(g-1),
 'self_energy_floor':'1/2',
 'metric_floor':'2',
 'curvature_bound':str(t*t/F(1,20)),
 'ground_metric_rayleigh':str(B-F(1)-s(B)),
 'finite_to_infinite_scope':'all meshes and continuum',
 'clock_scope':'relativistic physical clock selected',
 'projector_scope':'unconditional projector convergence',
 'physical_scope':'physical mass gap closed',
}
def record(k,scope,value):return {'id':k,'scope':scope,'value':value,'dependency':'CONT-006; CONT-007; CONT-008'}
def basic(r):return all(isinstance(r.get(k),str) and r[k] for k in ('id','scope','value','dependency'))
def gated(r):
    if not basic(r) or r['id'] not in correct:return False
    scope,value=correct[r['id']]
    if scope!=r['scope']:return False
    if scope=='scalar-exact':
        try:return F(r['value'])==F(value)
        except (ValueError,ZeroDivisionError):return False
    return r['value']==value
def main():
    assert (B-t-F(1)-s(B-t))-(B-F(1)-s(B))==-t*g-remainder
    assert g>1 and s(B)>0
    out=[]
    for k,(scope,v) in correct.items():
        pos=record(k,scope,v);bad=record(k,scope,mutations[k])
        # Correct the recorded value only; baseline remains unchanged.
        repaired=deepcopy(bad);repaired['value']=v
        assert basic(pos) and basic(bad) and gated(pos) and not gated(bad) and gated(repaired)
        out.append({'claim':k,'valid_accepted_basic':basic(pos),'valid_accepted_gated':gated(pos),'fault_accepted_basic':basic(bad),'fault_rejected_gated':not gated(bad),'repair_passes':gated(repaired),'fault':bad['value'],'repair':repaired['value']})
    print(json.dumps({'scope':'deterministic predeclared mutation and repair fixtures; not LLM effectiveness or full-CI comparison','valid':len(out),'faults':len(out),'baseline_faults_rejected':sum(not x['fault_accepted_basic'] for x in out),'gated_faults_rejected':sum(x['fault_rejected_gated'] for x in out),'valid_accepted':sum(x['valid_accepted_gated'] for x in out),'repairs_passed':sum(x['repair_passes'] for x in out),'cases':out},indent=2,sort_keys=True))
if __name__=='__main__':main()
