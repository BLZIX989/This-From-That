"""Reconcile immutable historical registry rows and append GRSM proof records.
Run from the original workroot or provide --root. No external network.
Python 3.11+, pdftotext for PDF page locations. Archive is built separately.
"""
import csv, hashlib, io, json, re, subprocess, collections, pathlib, graphlib, argparse
P=pathlib.Path
parser=argparse.ArgumentParser()
parser.add_argument('--root',type=P,default=P(__file__).resolve().parent.parent)
root=parser.parse_args().root
out=root/'deliverables'; src=root/'sources'; arc=root/'archive'/'Final Drafts'
def read(p,delim=','):
    with p.open(encoding='utf-8-sig',newline='') as f:
        r=csv.DictReader(f,delimiter=delim); return r.fieldnames,list(r)
def write(p,fields,rows):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def sha(data): return hashlib.sha256(data).hexdigest()
def fa(p):return sha(p.read_bytes())
fields,nodes=read(out/'bridge_nodes.tsv','\t'); by={x['id']:x for x in nodes}
assert len(nodes)==len(by)==45
deps={x['id']:set(filter(None,x['depends_on'].split(';'))) for x in nodes}
assert all(v<=by.keys() for v in deps.values())
order=list(graphlib.TopologicalSorter(deps).static_order())
for i,k in enumerate(order):by[k]['topological_order']=i+1
af,a=read(src/'This_From_That_Equation_Register.csv')
idf,b=read(src/'Equation_Identifier_Registry.csv')
assert len(a)==2720 and len(b)==4412
assert len({x['id'] for x in a})==len(a)
assert len({x['identifier'] for x in b})==len(b)
ids={x['id'] for x in a}
assert all(x['registry_anchors'].split(';') and set(x['registry_anchors'].split(';'))<=ids for x in nodes)
cf,concord=read(arc/'URS_MASTER_003_Equation_Concordance.csv')
assert len(concord)==len(a)
assert {x['source_id'] for x in concord}==ids
cm={x['source_id']:x for x in concord}
for r in a:
    assert r['raw_tex']==cm[r['id']]['raw_tex']
    assert r['normalized_sha256']==cm[r['id']]['historical_normalized_hash']
_,canon=read(arc/'URS_MASTER_003_Canonical_Equation_Registry.csv')
assert len(canon)==2290
assert {x['canonical_id'] for x in concord}=={x['canonical_id'] for x in canon}

# Highest explicit proof anchors are direct references; all other mappings are retrieval routes only.
direct=collections.defaultdict(list)
for x in nodes:
    for ident in x['registry_anchors'].split(';'):direct[ident].append(x['id'])
family_route={'V':'F01;F07','G':'G01;G05;G09','R':'G10;G11;G12','I':'F01;F07','C':'G03;G06',
'S':'F03;G08;S13','H':'','N':'F03;F08','Q':'F03;F05;F09','F':'S02;S05;S06',
'P':'G12;S12;J03','T':'G10','D':'F08;G06','B':''}
routing=[]
for row in a:
    x=cm[row['id']]
    explicit=direct.get(row['id'],[])
    routing.append(dict(source_id=row['id'],canonical_id=x['canonical_id'],original_number=row['original_number'],source_document=row['document'],source_title=row['title'],source_heading=row['heading'],family=row['family'],source_sha256=row['full_source_sha256'],normalized_sha256=row['normalized_sha256'],bridge_nodes=';'.join(explicit) if explicit else family_route.get(row['family'],''),mapping_status='explicit manuscript/obligation anchor' if explicit else ('provisional family retrieval route; not a derivation or verification' if family_route.get(row['family']) else 'unmapped historical context; inspect original equation')))
write(out/'TFT_GRSM_Source_Routing.csv',list(routing[0]),routing)
write(out/'TFT_GRSM_Dependency_Map.csv',fields+['topological_order'],nodes)
edges=[dict(prerequisite=dep,dependent=x['id'],kind='research obligation; not completed implication') for x in nodes for dep in sorted(deps[x['id']])]
write(out/'TFT_GRSM_Dependency_Edges.csv',list(edges[0]),edges)


historical=[]
for row in b:
    stage=row['dependency_stage'].lower()
    if 'finite internal' in stage or 'standard model' in stage: route='S01;S02;S06'
    elif 'causal refinement' in stage or 'discrete adm' in stage: route='G03;G06;G07'
    elif 'connes' in stage or 'spectral action' in stage: route='F02;G09;G10;S06'
    elif 'relational geometry' in stage or 'worldcomplex' in stage: route='G01;G03'
    else: route=''
    historical.append(dict(identifier=row['identifier'],primary_source=row['primary_source'],primary_pdf_page=row['primary_pdf_page'],primary_heading=row['primary_heading'],original_disposition=row['disposition'],source_dependency_stage=row['dependency_stage'],bridge_nodes=route,mapping_status='provisional stage routing; source equation not individually verified' if route else 'historical identifier preserved; no equation-level mapping asserted'))
write(out/'TFT_GRSM_Historical_Routing.csv',list(historical[0]),historical)

# Repository checkpoint IDs: grouped as observed, not fabricated historical tag equivalences.
ranges=[
('FM',1,4,'F02;G03','Geometry; projectivity distinct from ordinary boundary'),
('FM',5,8,'F03;F10;S02','Finite carrier, state space and CAR'),
('FM',9,13,'F04;F10','Twisted gauge projection and counting'),
('FM',14,19,'F03;F04;F10','Canonical gauge-matter Hamiltonian and conserved quantities'),
('FM',20,22,'F03;F07','Unitary evolution and shifted band positivity'),
('FM',23,26,'G08;S13;F12','Spectral measure and finite observable edge; not global gap'),
('FM',27,30,'F06','Atomic thermodynamics and character weights'),
('FM',31,35,'F11;F07','Atomic band, Feshbach and exchange'),
('FM',36,36,'G06;J05','Operational observable and proposed scale calibration'),
('FM',37,39,'F11','Group reference only; EX labels confirmed, individual mapping not verified'),
('B',1,8,'F02;F03;F04;F10','Specification topology and Gauss/dynamical closure'),
('B',9,11,'F11;F07','Exchange and Feshbach'),
('B',12,16,'G08;S13','Spectral edge and irreducible distinction'),
('B',17,22,'F12;S15','SK, response, noise and fluctuation-dissipation'),
('B',23,37,'F05','Gaussian suppression/semigroup/entropy/gauge preservation'),
('B',38,41,'F12;J05','Observational equivalence and nonselection'),
('B',42,43,'J03;J05;J04','Quantitative observable correspondence and experiment'),
]
cross=[]
for f,i,j,ns,note in ranges:
    for k in range(i,j+1):
        ident=f'{f}.{k:02d}' if f=='FM' else f'{f}.{k}'
        cross.append(dict(repository_identifier=ident,bridge_nodes=ns,source='docs/canonical-equations.md',commit='5c85bb58d232643558a7e8d5c7fd826eb2dcdd65',relation='group-level cross-reference; not algebraic equivalence',scope=note))
for ident,ns,note in [('EX.03','F11','Positive exchange coefficient under benchmark assumptions'),('EX.05','F11','Collective spins on six-sheet cover'),('EX.06','F11','Second-order spin Hamiltonian'),('EX.13','F11','Fixed-size error bound'),('EX.14','F11','Conditional full-model gap'),('TFT-BRIDGE-003','S15','Dimensionless current, not electromagnetic current'),('TFT-BRIDGE-004','S15;S08','Open physical source response; see GRSM-B015')]:
 cross.append(dict(repository_identifier=ident,bridge_nodes=ns,source='docs/canonical-equations.md; docs/proof-lineage.md',commit='5c85bb58d232643558a7e8d5c7fd826eb2dcdd65',relation='checkpoint cross-reference',scope=note))
write(out/'TFT_GRSM_Canonical_Crosswalk.csv',list(cross[0]),cross)

proof_info=[
('Finite chain and Hodge geometry','PROVED_IDENTITY','T','F02','A16-0023;A16-0037','exact finite integer checks + analytic proof'),
('Covariant transport and Bianchi','PROVED_CONDITIONAL','G','S05;J01','A16-0069;A16-0071;A16-0072;A16-0073;H03-0386;H03-0388','finite link check + analytic proof'),
('Gauss projection','PROVED_CONDITIONAL','Q','F04','A16-0067;A16-0073','exact V4 check + analytic proof'),
('Gaussian finite resolution and semigroup','PROVED_CONDITIONAL','Q','F05','A16-0028;A16-0029','symbolic and rational example checks + analytic proof'),
('Physical Schur reduction','PROVED_CONDITIONAL','H','F07','A18-0040;H03-0396;H03-0400','exact rational Hessian check + analytic proof'),
('Gauge Ward identity under reduction','PROVED_CONDITIONAL','H','F07;J02','A11-0211;H03-0396','exact rational nullspace check + analytic proof'),
('Stationary continuum convergence','PROVED_CONDITIONAL','V','F08','A16-0096;A18-0057','analytic proof + symbolic C0 counterexample'),
('Permutation invariant edge-response obstruction','PROVED_OBSTRUCTION','G','G04','A18-0040;A18-0041','exact finite matrix checks n=4..8 + general proof'),
('Metric compatibility and scale minimization','PROVED_CONDITIONAL','G','G05;J03','A10-0044;A10-0045','symbolic minimization + analytic proof'),
('Spectral tensor criticality necessary condition','PROVED_OBSTRUCTION','H','G08;S13','A16-0097;A16-0075','exact rational spectral matrix check + general proof'),
('Einstein-Hilbert variation and conservation','PROVED_CONDITIONAL','R','G11','A11-0174;A11-0179;A11-0181;A11-0192;A11-0208;A11-0210','analytic derivation; no kernel check'),
('Hypercharge and odd-color nonselection','PROVED_OBSTRUCTION','S','S03;S04','A16-0079;A16-0080','symbolic anomaly check + general proof'),
('Electroweak mass equations','PROVED_CONDITIONAL','S','S07','A16-0083;H03-0383;H03-0385','symbolic mass matrix check + analytic proof'),
('Full coupled classical continuum action','PROVED_CONDITIONAL','I','S10;J01;J02','A11-0191;A16-0081;A16-0083;H03-0386','analytic derivation; no kernel check'),
('Mixed-current Kubo-Mori Hessian','PROVED_CONDITIONAL','H','S15','H03-0395;H03-0396;H03-0398','exact sign counterexample + analytic proof; physical source reconstruction open'),
('Finite shared-link alignment','PROVED_CONDITIONAL','S','S08;S15','H03-0395;H03-0396','symbolic chain derivative + analytic proof'),
('Closed time path observational nonselection','PROVED_OBSTRUCTION','Q','F12;J05','A16-0028;A16-0032','exact auxiliary trace check + factorization proof'),
('Feshbach uniformity obstruction and finite bound','PROVED_CONDITIONAL','H','F11','A18-0040;H03-0396','rational resolvent check + analytic proof')]
tex=out/'TFT_GRSM_Bridge_Map.tex'
pdf=out/'TFT_GRSM_Bridge_Map.pdf'
source_hash=fa(tex)
pages=subprocess.check_output(['pdftotext','-layout',str(pdf),'-'],text=True).split('\f')
lines=tex.read_text().splitlines()
proofs=[]; na=[]; nb=[]
for k,(title,status,fam,ns,anchors,verification) in enumerate(proof_info,1):
    ident=f'GRSM-B{k:03}'
    assert ident not in ids and not any(x['identifier']==ident for x in b)
    pos=lines.index('% '+ident)+1
    line=lines[pos]
    m=re.fullmatch(r'\\begin\{equation\}(.*)\\tag\{'+ident+r'\}\\end\{equation\}',line)
    assert m, (ident,line)
    body=m.group(1)
    pgs=[i for i,p in enumerate(pages,1) if '('+ident+')' in p]
    assert len(pgs)==1,(ident,pgs)
    page=pgs[0]
    assert set(ns.split(';'))<=by.keys() and set(anchors.split(';'))<=ids
    proofs.append(dict(proof_id=ident,title=title,status=status,dependency_nodes=ns,source_registry_anchors=anchors,tex_filename=tex.name,tex_line=pos+1,pdf_page=page,raw_tex=body,sha256_exact_raw_tex=sha(body.encode()),source_sha256=source_hash,verification=verification))
    na.append(dict(id=ident,document='GRSM',title='GR + SM Bridge Map',filename=tex.name,start_line=pos+1,end_line=pos+1,original_number=ident,number_type='explicit',heading=title+' ['+status+']',family=fam,canonical=ident,normalized_sha256=sha(body.encode()),raw_tex=body,full_source_sha256=source_hash))
    nb.append(dict(identifier=ident,family='GRSM',primary_source=pdf.name,primary_pdf_page=page,primary_heading=title,disposition=status+'; analytic with stated hypotheses; not kernel-checked',all_source_page_locations=f'{pdf.name}: {page}; {tex.name}: {pos+1}',occurrence_records=1,definitive_chapter_or_appendix=f'GRSM bridge {k:03}',dependency_stage=ns))
write(out/'TFT_GRSM_Proof_Register.csv',list(proofs[0]),proofs)
def append_exact(name,original_fields,newrows):
    orig=(src/name).read_bytes()
    buf=io.StringIO(newline='')
    w=csv.DictWriter(buf,fieldnames=original_fields);w.writerows(newrows)
    new=orig+(b'' if orig.endswith(b'\n') else b'\n')+buf.getvalue().encode('utf-8')
    p=out/name;p.write_bytes(new)
    assert p.read_bytes().startswith(orig)
    _, rows=read(p)
    assert len(rows)==len(read(src/name)[1])+len(newrows)
    assert rows[:len(read(src/name)[1])]==read(src/name)[1]
    return p
r1=append_exact('This_From_That_Equation_Register.csv',af,na)
r2=append_exact('Equation_Identifier_Registry.csv',idf,nb)
report=dict(nodes=len(nodes),edges=len(edges),status_counts=dict(collections.Counter(x['status'] for x in nodes)),acyclic=True,variational_history=len(a),historical_identifier_history=len(b),canonical_string_groups=len(canon),concordance_rows=len(concord),directly_anchored_source_ids=len(direct),non_direct_routing_rows=len(a)-len(direct),provisional_routing_rows=sum(x['mapping_status'].startswith('provisional') for x in routing),unmapped_source_rows=sum(x['mapping_status'].startswith('unmapped') for x in routing),historical_routing_rows=len(historical),historical_provisional_rows=sum(bool(x['bridge_nodes']) for x in historical),new_proof_rows=len(proofs),updated_eq_count=len(a)+len(na),updated_identifier_count=len(b)+len(nb),canonical_repo_crossrefs=len(cross),source_hashes={str(p.relative_to(root)):fa(p) for p in [src/'This_From_That_Equation_Register.csv',src/'Equation_Identifier_Registry.csv',src/'This_From_That_Master_Source_Manifest.csv',tex,pdf,r1,r2]},github_commit='5c85bb58d232643558a7e8d5c7fd826eb2dcdd65',github_access='public README, canonical-equations and proof-lineage inspected; direct git refused TLS verification; no remote edits; no fresh Lean checks',hash_convention='Previous normalized_sha256 values untouched; new GRSM rows use SHA256 of exact raw_tex UTF-8 bytes as specified in proof register.')
(out/'TFT_GRSM_Validation.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
