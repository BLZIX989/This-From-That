"""Evaluate independently acquired data; no calibration using f_observed."""
import argparse,csv,math,json
from pathlib import Path
def evaluate(row):
    assert row['record_id'].strip() and row['provenance'].strip()
    n=int(row['mode'])
    L,T,mu,f=(float(row[x]) for x in ('L_m','T_N','mu_kg_m','f_observed_Hz'))
    uL,uT,umu,uf,umodel=(float(row[x]) for x in ('u_L_m','u_T_N','u_mu_kg_m','u_f_Hz','u_model_Hz'))
    assert n>0 and all(math.isfinite(x) and x>0 for x in (L,T,mu,f)) and all(math.isfinite(x) and x>=0 for x in (uL,uT,umu,uf,umodel))
    pred=n/(2*L)*math.sqrt(T/mu)
    up=pred*math.sqrt((uL/L)**2+(uT/(2*T))**2+(umu/(2*mu))**2)
    u=math.sqrt(up**2+uf**2+umodel**2)
    assert u>0
    return dict(record_id=row['record_id'],provenance=row['provenance'],prediction_Hz=pred,prediction_uncertainty_Hz=up,observed_Hz=f,combined_uncertainty_Hz=u,normalized_residual=(f-pred)/u)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('csv_path',type=Path);args=ap.parse_args()
    with args.csv_path.open(newline='') as f:rows=list(csv.DictReader(f))
    if not rows:raise SystemExit('No measured records supplied; empirical validation remains open.')
    print(json.dumps([evaluate(r) for r in rows],indent=2))
if __name__=='__main__':main()
