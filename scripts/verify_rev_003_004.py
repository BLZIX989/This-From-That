"""Fast independent Lean replay of REV-003/004; existing full replay remains mandatory."""
import argparse
import pathlib
import re
import subprocess
import sys
from check_repository import expected_reports, reports
root=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--logs',type=pathlib.Path,required=True)
args=p.parse_args();args.logs.mkdir(parents=True,exist_ok=True)
base=root/'formal/lean-4.19'
subprocess.run(['lake','env','lean','--version'],cwd=base,check=True)
targets=['rev-003/ElectroweakFlavor.lean','rev-004/NonlinearGravity.lean']
for name in targets:
    result=subprocess.run(['lake','env','lean',name],cwd=base,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    (args.logs/(name.replace('/','--')+'.log')).write_text(result.stdout)
    print(f'REV_LOG_BEGIN {name}',flush=True)
    print(result.stdout,end='' if result.stdout.endswith('\n') else '\n',flush=True)
    print(f'REV_LOG_END {name}',flush=True)
    if result.returncode or re.search(r"\bsorryAx\b|declaration uses ['\u2018]?sorry|\badmitted\b",result.stdout):
        raise SystemExit(f'Lean failed on {name}')
    actual=reports(result.stdout);expected=expected_reports((base/name).read_text())
    if len(actual)!=len(expected) or any(not (n==e or n.endswith('.'+e)) for n,e in zip(actual,expected)):
        raise SystemExit(f'axiom report mismatch: {name}')
    print(f'{name}: {len(actual)} kernel-checked declarations, allowed dependencies only')
