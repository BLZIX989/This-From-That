#!/usr/bin/env python3
"""Conservative row-level coverage for the new module, not a global Lean equivalence checker."""
import argparse,csv,io,re
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
LEAN=ROOT/'formal/lean-4.19/slr-611/SpectralSurvival.lean'
prefix='TFT.SLR611.'
direct={
  41:'filter_third_pointwise',43:'finite_filtered_third',87:'finite_filtered_first',
  101:'finite_response_error',225:'finite_cs',264:'finite_tail_mass',265:'finite_low_mass',
  269:'finite_probability_survival',284:'single_pole_saturation',
}
related={
  39:'filter_third_pointwise',40:'filter_third_pointwise',45:'finite_filtered_third',46:'finite_filtered_third',
  77:'finite_cs',86:'filter_monotone_nonneg',89:'finite_filtered_first',90:'finite_filtered_first',
  91:'finite_filtered_first',92:'filter_le_one',93:'finite_filtered_first',94:'finite_filtered_third',
  98:'filter_error_pointwise',99:'response_kernel_error',102:'finite_response_error',103:'finite_response_error',
  104:'finite_response_error',106:'finite_response_error',226:'finite_cs',231:'finite_cs',
  254:'fractional_overlap_from_cs',255:'fractional_overlap_from_cs',256:'fractional_overlap_from_cs',
  257:'fractional_overlap_from_cs',258:'fractional_overlap_from_cs',266:'finite_cs',
  267:'finite_direct_survival',268:'finite_direct_survival',270:'finite_probability_survival',
  271:'direct_cutoff',272:'direct_cutoff',273:'direct_cutoff',274:'finite_cs',
  275:'finite_filtered_first',276:'finite_filtered_first',277:'finite_filtered_first',278:'finite_filtered_third',
  279:'finite_response_error',280:'direct_cutoff',286:'finite_cs',287:'single_pole_saturation',
}
# Direct = finite specialization of the mathematical inequality, with explicit positive-energy conditions.
# Related = one checked algebraic or finite-sum ingredient; not a proof of the entire row.
def render():
    names=set(re.findall(r'^#print axioms TFT\.SLR611\.(\w+)',LEAN.read_text(),re.M))
    out=io.StringIO(newline='')
    writer=csv.writer(out,lineterminator='\n')
    writer.writerow(['record_id','new_module_coverage','lean_declaration','note'])
    for r in csv.DictReader((HERE/'TFT_SLR_Canonical_Equation_Registry.csv').open()):
        rid=r['record_id']; n=None; d=None; kind=None
        if rid.startswith('TFT-SLR-CHAT.E'):
            n=int(rid.rsplit('E',1)[1])
            if n in direct: d=direct[n];kind='finite version kernel checked'
            elif n in related: d=related[n];kind='related sublemma only'
        if rid.startswith('TFT-SLR-611.E'):
            n=int(rid.rsplit('E',1)[1])
            d={15:'finite_probability_survival',18:'finite_probability_survival',22:'direct_cutoff'}.get(n)
            if d:kind='finite version kernel checked' if n==15 else 'related sublemma only'
        extra={
            'TFT-SLR-610C.E01':'finite_resolvent_upper',
            'TFT-SLR-611.S02':'finite_resolvent_upper',
            'TFT-SLR-611.S03':'resolvent_survival',
            'TFT-SLR-611.S04':'uv_escape_counterexample',
        }
        if rid in extra:
            d=extra[rid];kind='related sublemma only'
        if d:
            assert d in names
            note='Scope: finite positive-energy spectral sums, or stated scalar premises; no microscopic or limiting claim.'
        elif 'Open' in r['status'] or 'Hypothesis' in r['status'] or 'Refuted' in r['status']:
            kind='open, hypothesis or refuted';note='No proof asserted for this row.'
        else:
            kind='not independently formalized in SLR-611';note='Preserved source status; older Lean modules may cover parts. No new equivalence claim.'
        writer.writerow([rid,kind,prefix+d if d else '',note])
    return out.getvalue()
if __name__=='__main__':
    arg=argparse.ArgumentParser();arg.add_argument('--check',action='store_true');a=arg.parse_args()
    p=HERE/'proof-coverage.csv'; result=render()
    if a.check: assert p.read_bytes()==result.encode()
    else:p.write_bytes(result.encode())
    print('Row-level SLR-611 coverage matches canonical registry.')
