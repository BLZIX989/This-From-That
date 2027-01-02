"""Deterministic exact finite demonstrations, separate from physical proofs."""
from exact import *
from itertools import product
import json
def main():
    counts={"psd":0,"negative":0}
    for a,b,c in product(range(-3,4),repeat=3):
        r=psd([[a,b],[b,c]])
        assert r["psd"]==(a>=0 and c>=0 and a*c>=b*b)
        counts["psd" if r["psd"] else "negative"]+=1
    h=[[0,0,0],[0,2,1],[0,1,2]]
    v=[[0,0],[1,0],[0,1]]
    lo,hi=exp_bracket(1,16)
    cases={
      "exhaustive_two_by_two":counts,
      "gap_one":complete_complement_gap(h,[[1],[0],[0]],v,1),
      "gap_above_one":complete_complement_gap(h,[[1],[0],[0]],v,Q(11,10)),
      "coordinate_only":gram_decay([[1]],[[Q(1,4)]],1,1,16),
      "with_hidden_slow_sector":gram_decay([[1,0],[0,1]],[[Q(1,4),0],[0,Q(9,10)]],1,1,16),
      "adaptive_near_threshold":gram_decay_adaptive([[1]],[[Q(9,25)]],1,1,16,256),
      "near_threshold":gram_decay([[1]],[[(lo+hi)/2]],1,1,16)
    }
    print(json.dumps(cases,default=str,indent=2,sort_keys=True))
if __name__=="__main__":main()
