#!/usr/bin/env python3
"""Build a navigation index; the underlying registers remain authoritative."""
import argparse, csv, io
from pathlib import Path
from collections import Counter
ROOT=Path(__file__).resolve().parents[1]
BASE=ROOT/'docs/proof-obligations'
def read(path):
    with (ROOT/path).open(encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f)
        return [(r,reader.line_num) for r in reader]
def render(fields, rows):
    f=io.StringIO(newline='');w=csv.DictWriter(f,fieldnames=fields,lineterminator='\n')
    w.writeheader();w.writerows(rows);return f.getvalue()
def main():
    p=argparse.ArgumentParser();p.add_argument('--check',action='store_true');args=p.parse_args()
    packages=[r for r,_ in read('docs/proof-obligations/work-packages.csv')]
    ids={r['id'] for r in packages};assert len(ids)==len(packages)
    graph={r['id']:r['requires'].split(';') if r['requires'] else [] for r in packages}
    for r in packages:
        assert (ROOT/r['source']).is_file(),r
        assert all(x in ids for x in graph[r['id']]),r
    rem=set(graph);done=set();order=[]
    while rem:
        ready=sorted(x for x in rem if set(graph[x])<=done)
        assert ready,'Dependency cycle'
        for x in ready:order.append(x);done.add(x);rem.remove(x)
    edges=[dict(prerequisite=x,successor=y,edge_kind='proposed research sequencing; not theorem implication') for y in order for x in graph[y]]
    rows=[];native=[]
    def add(namespace,path,line,identifier,description,status,kind,dep='',notes=''):
        rows.append(dict(namespace=namespace,identifier=identifier,source_status=status,row_kind=kind,description=description,native_dependencies=dep,scope_or_acceptance=notes,source=path,source_line=line))
    def source(namespace,path,id,desc,status,kind,dep=None,notes=None,predicate=lambda r:True):
        for r,line in read(path):
            if predicate(r):
                add(namespace,path,line,r[id],r[desc],r[status],kind,r.get(dep,'') if dep else '',r.get(notes,'') if notes else '')
    source('GRSM','docs/gr-sm/bridge-register.csv','bridge_id','obligation','status','physical matching gate','requires','acceptance_test')
    source('COSMO','docs/cosmo/target_program.csv','stage','scope','status','candidate pipeline gate','depends_on','acceptance_test')
    source('REV','docs/reverse-reconstruction/proof-register.csv','identifier','claim','analytical status','reference proof record',notes='physical status')
    source('UG','docs/invariant-governance/proof-coverage.csv','claim_or_gate','outstanding_obligation','verification_level','named outstanding scope',notes='formal_scope')
    source('MILL','research/MILL/Master_Matrix.csv','id','obligation','source_status','inherited problem obligation',notes='assessment')
    source('MILL-execution','research/MILL/Execution_Register.csv','proposed_investigation','deliverable','current_status','execution investigation; not theorem dependency','execution_predecessor_not_logical_dependency')
    # Source may contain multiple labels or aliases; preserve all positions, including unresolved.
    source('SLR','registers/slr/registry.csv','Registry_ID','Equation_Name','Mathematical_Status','registry position; not necessarily a theorem',notes='Conditions_and_Notes')
    for name in ('foundation-roadmap.md','../..//independent-physics/ROADMAP.md'):
        path=Path('docs/reverse-reconstruction')/name
        path=path.as_posix()
        # Resolve repository-relative source locators.
        path=(ROOT/path).resolve().relative_to(ROOT).as_posix()
        for line,s in enumerate((ROOT/path).read_text().splitlines(),1):
            if not s.startswith('| '):continue
            c=[x.strip() for x in s.strip('|').split('|')]
            if path.endswith('foundation-roadmap.md') and len(c)==4 and c[0].isdigit():
                add('REV-foundation',path,line,'Order '+c[0],c[1],c[3],'reference foundation phase',notes=c[2])
            elif path.endswith('ROADMAP.md') and len(c)==4 and c[0].startswith('IPR.'):
                add('IPR',path,line,c[0],c[2],'roadmap gate; not recertified','independent reference gate',c[1],c[3])
    for tree in ('REC','MID','DYN','REV','CONT'):
        for p in sorted((ROOT/'research'/tree).glob('*/dependency-register.csv')):
            rel=p.relative_to(ROOT).as_posix()
            for r,line in read(rel):
                # Preserve each row of scoped dependency register, without promoting or demoting its status.
                vals=list(r.values())
                add(tree+'-dependency',rel,line,vals[0],vals[0],'source-scoped dependency record','dependency/evidence context',vals[1] or '',vals[2] or '' if len(vals)>2 else '')
    # Routing is deliberately coarse and nonexclusive. It is navigation, not theorem implication.
    grsm={1:'02',2:'03;25',3:'04;05;06',4:'25;26',5:'26',6:'27',7:'27',8:'33',9:'34',10:'34;41',11:'35',12:'35',13:'35',14:'35',15:'37',16:'36',17:'37',18:'38',19:'39',20:'39',21:'40',22:'25',23:'40',24:'41',25:'42',26:'38'}
    mill={'YM':'43','NS':'44','PNP':'45','RH':'46','HC':'47','BSD':'48','PC':'49'}
    for r in rows:
        ns=r['namespace']; id=r['identifier']
        if ns=='GRSM': route=grsm[int(id.split('B')[-1])]
        elif ns=='COSMO': route='22;23;24;07;33;37;40'
        elif ns=='CONT-dependency': route='02;04;05;06'
        elif ns=='REV-dependency': route='25;28;29;40'
        elif ns=='DYN-dependency': route='02;03;25'
        elif ns.startswith('REV') or ns=='IPR': route='28;29;30;31;32'
        elif ns=='UG': route='00;01;06;25;26;27;41'
        elif ns.startswith('MILL'):
            track=id.replace('TFT–','').split('.')[0].split('–')[0]
            route=mill[track]
        elif ns=='SLR':
            route='50' if r['source_status']=='Unresolved' else '19;20;21;27'
        elif ns=='REC-dependency':
            step=r['source'].split('/')[2][-1]
            route={'A':'02;05','B':'05','C':'05','D':'05;06','E':'05;06','F':'13;14','G':'14','H':'17;18','I':'17','J':'17;18','K':'14;16','L':'14','M':'15','N':'15;17','O':'17','P':'16;18','Q':'16','R':'14','S':'17;18','T':'18'}[step]
        elif ns=='MID-dependency': route='06;11;12;13' if '/001I/' in r['source'] or '/001J/' in r['source'] or '/001K/' in r['source'] else '11;12;13' if '/001F/' in r['source'] or '/001G/' in r['source'] or '/001H/' in r['source'] else '05;11;13'
        else: raise ValueError(ns)
        r['candidate_packages']=';'.join('MAP.'+x for x in route.split(';'))
        assert all(x in ids for x in r['candidate_packages'].split(';'))
    # Source native edges only where their grammar is explicit; every other dependency stays as text.
    for r in rows:
        if r['namespace'] in {'GRSM','COSMO','MILL-execution'} and r['native_dependencies']:
            for dep in r['native_dependencies'].split(';'):
                native.append(dict(namespace=r['namespace'],prerequisite=dep.strip(),successor=r['identifier'],edge_kind='native execution order' if r['namespace']=='MILL-execution' else 'native registered prerequisite',source=r['source']))
    # Per-problem native graphs preserve their own edge semantics verbatim.
    import json
    for p in sorted((ROOT/'research').glob('*/*Dependency_Graph.json')):
        j=json.loads(p.read_text())
        for e in j.get('edges',[]):
            if 'from' in e and 'to' in e:
                native.append(dict(namespace=p.parent.name,prerequisite=e['from'],successor=e['to'],edge_kind=e.get('kind',j.get('kind','source graph')),source=p.relative_to(ROOT).as_posix()))
    fields=['namespace','identifier','source_status','row_kind','description','native_dependencies','scope_or_acceptance','candidate_packages','source','source_line']
    outputs={'obligation-source-index.csv':render(fields,rows),'dependency-edges.csv':render(['prerequisite','successor','edge_kind'],edges),'native-dependency-edges.csv':render(['namespace','prerequisite','successor','edge_kind','source'],native),
             'execution-order.csv':render(['order','id','track','obligation'],[dict(order=i+1,id=x,track=next(r['track'] for r in packages if r['id']==x),obligation=next(r['obligation'] for r in packages if r['id']==x)) for i,x in enumerate(order)])}
    for path,value in outputs.items():
        p=BASE/path
        if args.check:assert p.read_bytes()==value.encode(),f'Stale {p}'
        else:p.write_bytes(value.encode())
    print('Packages:',len(packages),'strategic edges:',len(edges),'native edges:',len(native),'source rows:',len(rows))
    print('Source counts:',dict(Counter(r['namespace'] for r in rows)))
    print('SLR unresolved slots:',sum(r['namespace']=='SLR' and r['source_status']=='Unresolved' for r in rows))
if __name__=='__main__':main()
