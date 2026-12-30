"""Emit deterministic exact convergence evidence for two manufactured solutions."""
import json
from fractions import Fraction as Q
from worldsheet import experiment, nonconformal_experiment

def results():
    rows=[]
    for signature,limit in (("euclidean",Q(4,3)),("lorentzian",-Q(7,6))):
        last=None
        for n in (2,4,8,16,32,64):
            s=experiment(n,signature)
            error=abs(s-limit)
            assert error == Q(1,(3 if signature=="euclidean" else 6)*n*n)
            assert last is None or last/error == 4
            rows.append(dict(signature=signature,n=n,faces=2*n*n,action=str(s),
                continuum=str(limit),absolute_error=str(error),
                previous_error_ratio=None if last is None else str(last/error)))
            last=error
    last=None
    for n in (2,4,8,16,32,64):
        s=nonconformal_experiment(n)
        limit=Q(7,4)
        error=abs(s-limit)
        assert error == Q(1,4*n*n)
        assert last is None or last/error == 4
        rows.append(dict(signature="euclidean_nonconformal",n=n,faces=2*n*n,
            action=str(s),continuum=str(limit),absolute_error=str(error),
            previous_error_ratio=None if last is None else str(last/error)))
        last=error
    return rows

if __name__=="__main__":
    print(json.dumps(results(),indent=2))
