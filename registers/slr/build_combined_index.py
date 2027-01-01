#!/usr/bin/env python3
"""Source-preserving navigation index; no canonical ID is reassigned by formula similarity."""
import argparse,csv,io
from pathlib import Path
HERE=Path(__file__).resolve().parent
COMPANION=HERE.parent/'spectral-legendre'
def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def build():
    canon=read(HERE/'registry.csv')
    local=read(HERE/'local.csv')
    companion=read(COMPANION/'TFT_SLR_Canonical_Equation_Registry.csv')
    coverage={r['record_id']:r for r in read(COMPANION/'proof-coverage.csv')}
    buf=io.StringIO(newline='')
    w=csv.writer(buf,lineterminator='\n')
    w.writerow(['record_id','record_kind','canonical_or_topic_id','source_equation_label','equation_or_source_fragment','status','scope','source','formal_scope'])
    used=set()
    populated=0
    def add(*r):
        nonlocal populated
        assert r[0] not in used,r[0];used.add(r[0])
        if r[4]:populated+=1
        w.writerow(r)
    for r in canon:
        ident=r['Registry_ID']
        add(ident,'canonical position',ident,'',r['Equation_LaTeX'],r['Mathematical_Status'],
            r['Conditions_and_Notes'],r['Provenance'],
            (('Dimensional.lean' if ident.startswith('TFT-SLR-DIM-002') else 'ScalarFloor.lean' if ident.startswith('TFT-SLR-615') else 'LocalWitness.lean' if ident.startswith('TFT-SLR-614') else 'PairedResponse.lean' if ident[:11]=='TFT-SLR-613' and ident[-1:] in 'EFGH' else 'Paired.lean' if ident.startswith('TFT-SLR-613') else 'Microscopic.lean' if ident.startswith('TFT-SLR-612') else 'SLR.lean')+' related components: '+r['Lean_components_only']) if r['Lean_components_only'] else '')
    for r in local:
        ident=f"TFT-SLR-RECOVERED.{r['Local_series']}.E{int(r['Local_tag']):03d}"
        add(ident,'recovered local source','',''.join([r['Local_series'],'.',r['Local_tag']]),
            r['Source_fragment'],'Recovered fragment, not canonically assigned',
            'Source lines '+r['Recovered_tex_lines']+'; markup preserved as recovered',
            'registers/slr/local.csv; TFT_SLR_Recovered.tex', '')
    # The 267 inherited duplicate IDs remain authoritative in the canonical position index.
    for r in companion:
        ident=r['record_id']
        if ident in used:continue
        c=coverage[ident]
        add(ident,'chat or proof companion',r['canonical_or_topic_id'],r['source_equation_label'],
            r['equation_latex'],r['status'],r['scope_and_corrections'],r['source'],
            c['new_module_coverage']+(': '+c['lean_declaration'] if c['lean_declaration'] else ''))
    return buf.getvalue(),len(used),populated
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--check',action='store_true');args=a.parse_args()
    text,n,p=build();path=HERE/'combined-source-index.csv'
    if args.check:assert path.read_bytes()==text.encode()
    else:path.write_bytes(text.encode())
    print(f'{n} source records: {p} populated, {n-p} unresolved canonical positions. Source aliases may express the same mathematical equation.')
