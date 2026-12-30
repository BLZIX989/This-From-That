from pathlib import Path
import csv,hashlib,io,json,re,zipfile,shutil
root=Path(__file__).resolve().parent
base=root/'baseline';repo=root/'repo';out=root/'outputs';out.mkdir(exist_ok=True)
sha=lambda b:hashlib.sha256(b).hexdigest()
tex=repo/'sources/latex/bridges/TFT_BRIDGE_005_Electronic_Source_Map.tex'
pdf=repo/'manuscripts/bridges/TFT_BRIDGE_005_Electronic_Source_Map.pdf'
md=base/'docs/gr-sm/conditional-reconstruction.md'
t=tex.read_text()
pages=(root/'latexbuild/current.txt').read_text().split('\f')
eq={}
for k,m in enumerate(re.finditer(r'\\begin\{equation\}\n(.*?)\\end\{equation\}',t,re.S),1):
    label=f'ES.{k:02d}'
    raw=m.group(1).strip()
    tag=re.search(r'\\tag\{(ES\.\d+)\}',raw)
    assert (tag and tag[1]==label) or (k==1 and not tag)
    raw=re.sub(r'\\tag\{[^}]+\}(?:\\label\{[^}]+\})?','',raw).strip()
    # exact raw mathematical span, without the explicit tag/label annotations
    page=next(i+1 for i,p in enumerate(pages) if f'({label})' in p)
    eq[label]=dict(raw=raw,start=t[:m.start(1)].count('\n')+1,end=t[:m.end(1)].count('\n'),page=page)
assert len(eq)==10
proofs=[
 ('GRSM.T01','Common principal-symbol factorization','REPOSITORY_CONDITIONAL','GRSM.B06;GRSM.B07','R72–99;R181–183;P0208','84','Baseline analytical linear algebra; prior exact check freshly rerun','Metric and physical propagating blocks still need derivation'),
 ('GRSM.T02','Relative hypercharges and anomaly cancellations','REPOSITORY_CONDITIONAL','GRSM.B13','P0201–02;C20;P0313','185','Baseline conditional algebra and freshly rerun exact rational rank check','Specified representations and Yukawa terms are inputs'),
 ('GRSM.T03','Maximal central representation kernel','REPOSITORY_CONDITIONAL','GRSM.B14','P0199–0202;URS correction C08','205','Baseline analytical group calculation and freshly rerun enumeration','Global physical line operators not fixed'),
 ('GRSM.T04','Joint metric/gauge stress Ward identity','REPOSITORY_CONDITIONAL','GRSM.B21','R131–153;R174–180;P0313','332','Baseline conditional continuum variation; paired gauge stress opposite','Common invariant action and no anomaly are hypotheses'),
 ('GRSM.T05','Third mixed finite Gibbs derivative','REPOSITORY_FINITE_THEOREM','GRSM.B22','SA.12–15;SA.29;B.17–22;Bridge 003','48','Baseline analytic chain rule and freshly rerun noncommuting check','Fixed physical projector, smooth finite family; source physics open'),
 ('GRSM.T06','Invariant normalized electronic probe doublets','PROVED_FINITE_IDENTITY','GRSM.B02;GRSM.B15','FM.05–08;FM.11–13;FM.16–19;EX.05–06','ES.02','Analytic CAR and projection; integer Fock certificate','Spinor probes not weak-isospin identification'),
 ('GRSM.T07','Strict common electronic spin-source alignment','PROVED_CONDITIONAL_FINITE','GRSM.B02;GRSM.B15;GRSM.B22','FM.18–19;FM.27;SA.01–09;GRSM.T06','ES.04','Analytic spin-sector trace; exact atomic and numerical checks','Identity spin, external homogeneous source, positive beta, full fixed-number physical sector'),
 ('GRSM.T08','Polarized and fixed-number atomic character trace','PROVED_FINITE_IDENTITY','GRSM.B02;GRSM.B15','FM.08;FM.11–13;FM.27–30;GRSM.T06','ES.05','Analytic signed cycle trace; independent exact rational 12870-bitstring benchmark','Zero hopping; large-volume sum not evaluated'),
 ('GRSM.T09','Scalar source nonselection and exact functional mismatch','PROVED_OBSTRUCTION','GRSM.B02;GRSM.B15','FM.15–19;B.38–43;SA.05–09;GRSM.T06–07','ES.06','Analytic independent spin rotations and analytic linear-versus-quadratic growth','Atomic split probes; exact affine matching only excluded for homogeneous dictionary'),
 ('GRSM.T10','Contact-preserving mixed response and Gibbs cycle bound','PROVED_CONDITIONAL_FINITE','GRSM.B02;GRSM.B04;GRSM.B15;GRSM.B22','FM.18–19;FM.27;EX.06;Bridge 003;GRSM.T05;GRSM.T07','ES.08','Analytic covariance/Ward and trace Holder bound; exact CAR and topology checks','Fixed finite N, homogeneous spin source, no uniform thermodynamic limit'),
 ('GRSM.T11','Full projected high-temperature leading phase coefficient','PROVED_CONDITIONAL_FINITE','GRSM.B03;GRSM.B04;GRSM.B15;GRSM.B22','FM.13;FM.17–19;FM.27;EX.06;Bridge 003;GRSM.T10','ES.09','Analytic full-rank projected trace and determinant; exact independent ring trace','Fixed finite graph, full-rank twist, even lift girth, beta tends to zero'),
 ('GRSM.T12','Opposite certified mixed signs on five geometries','PROVED_CONDITIONAL_FINITE','GRSM.B03;GRSM.B15;GRSM.B22','FM.04;FM.13;EX.06;Bridge 003;SA.15;GRSM.T11','ES.10','Exact rational coefficients and actual affine V4 loop enumeration; no numerical sign inference','Selected phase direction per graph; sufficiently high temperatures only; not c_R or G'),
]
assert len({p[0] for p in proofs})==12
pfields=['proof_id','title','status','dependency_nodes','source_registry_anchors','source_file','source_line','pdf_page','equation_labels','raw_tex','sha256_exact_raw_tex','source_sha256','verification','scope']
prows=[]
for pid,title,status,deps,anchors,loc,check,scope in proofs:
    if loc.startswith('ES.'):
        e=eq[loc];raw=e['raw'];ln=e['start'];pg=e['page'];src=tex
        labels={'GRSM.T06':'ES.02;ES.03','GRSM.T10':'ES.07;ES.08'}.get(pid,loc)
    else:
        src=md;ln=int(loc);raw=md.read_text().splitlines()[ln-1];pg='';labels=pid
        assert raw and not raw.startswith('```')
    prows.append(dict(zip(pfields,[pid,title,status,deps,anchors,src.name,ln,pg,labels,raw,sha(raw.encode()),sha(src.read_bytes()),check,scope])))
def write_csv(p,rows,fields):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
# Repo uses the separate proof extension rather than changing checked original coverage.
write_csv(repo/'docs/gr-sm/bridge-005-proof-register.csv',prows[5:],pfields)
# All ten local equation labels independently indexed, tied to theorem IDs.
mapping={1:'GRSM.T06',2:'GRSM.T06',3:'GRSM.T06',4:'GRSM.T07',5:'GRSM.T08',6:'GRSM.T09',7:'GRSM.T10',8:'GRSM.T10',9:'GRSM.T11',10:'GRSM.T12'}
byid={p['proof_id']:p for p in prows}
eqrows=[]
for i,(lab,e) in enumerate(eq.items(),1):
    p=byid[mapping[i]]
    eqrows.append(dict(equation_id=lab,proof_id=mapping[i],title=p['title'],source_file=tex.name,start_line=e['start'],end_line=e['end'],pdf_page=e['page'],raw_tex=e['raw'],raw_sha256=sha(e['raw'].encode()),source_sha256=sha(tex.read_bytes()),scope=p['scope'],status=p['status']))
write_csv(repo/'docs/gr-sm/bridge-005-equation-register.csv',eqrows,list(eqrows[0]))
# Local attachment is an exact copy of the previous 362-member checkpoint.
oldzip=root.parent/'upload/Final Drafts(1).zip'
oldprefix='Final Drafts/GRSM_Bridge_Campaign_20261230/deliverables/'
def append_preserve(name,key,rows):
    with zipfile.ZipFile(oldzip) as z:old=z.read(oldprefix+name)
    known=root.parent/'deliverables'/name
    assert old==known.read_bytes(),name
    reader=csv.DictReader(io.StringIO(old.decode('utf-8-sig')));orig=list(reader);fields=reader.fieldnames
    oldids={r[key] for r in orig};newids={r[key] for r in rows}
    assert len(newids)==len(rows) and not oldids&newids,(name,oldids&newids)
    buf=io.StringIO(newline='');w=csv.DictWriter(buf,fieldnames=fields,lineterminator='\r\n' if b'\r\n' in old[:500] else '\n');w.writerows(rows)
    new=old+(b'' if old.endswith(b'\n') else b'\n')+buf.getvalue().encode()
    (out/name).write_bytes(new)
    reread=list(csv.DictReader(io.StringIO(new.decode('utf-8-sig'))))
    assert reread[:len(orig)]==orig and len(reread)==len(orig)+len(rows)
    print(name,len(orig),'->',len(reread))
# Prior repo T01–05 equations retain their exact Markdown source lines. ES labels are the new equation IDs.
items=[]
for p in prows[:5]:
    items.append(dict(id=p['proof_id'],document='GRSM-REPO',title='GR + SM conditional reconstruction',filename=md.name,start_line=p['source_line'],end_line=p['source_line'],original_number=p['proof_id'],number_type='explicit_theorem',heading=p['title']+' ['+p['status']+']',family='GRSM',canonical=p['proof_id'],normalized_sha256=sha(''.join(p['raw_tex'].split()).encode()),raw_tex=p['raw_tex'],full_source_sha256=p['source_sha256']))
for e in eqrows:
    items.append(dict(id=e['equation_id'],document='TFT-BRIDGE-005',title='Electronic scalar alignment and geometric mixed response',filename=tex.name,start_line=e['start_line'],end_line=e['end_line'],original_number=e['equation_id'],number_type='explicit',heading=e['title']+' ['+e['status']+']',family='ES',canonical=e['equation_id'],normalized_sha256=sha(''.join(e['raw_tex'].split()).encode()),raw_tex=e['raw_tex'],full_source_sha256=e['source_sha256']))
append_preserve('This_From_That_Equation_Register.csv','id',items)
ids=[]
for p in prows:
    ids.append(dict(identifier=p['proof_id'],family='GRSM',primary_source=pdf.name if p['pdf_page'] else md.name,primary_pdf_page=p['pdf_page'],primary_heading=p['title'],disposition=p['status']+'; '+p['scope']+'; not newly kernel-checked',all_source_page_locations=f"{p['source_file']}: line {p['source_line']}; {p['equation_labels']}",occurrence_records=1,definitive_chapter_or_appendix='TFT-BRIDGE-005' if p['pdf_page'] else 'Repository GRSM baseline',dependency_stage=p['dependency_nodes']))
for e in eqrows:
    p=byid[e['proof_id']]
    ids.append(dict(identifier=e['equation_id'],family='ES',primary_source=pdf.name,primary_pdf_page=e['pdf_page'],primary_heading=e['title'],disposition=e['status']+'; '+e['scope'],all_source_page_locations=f"{tex.name}: {e['start_line']}–{e['end_line']}; {e['proof_id']}",occurrence_records=1,definitive_chapter_or_appendix='TFT-BRIDGE-005',dependency_stage=p['dependency_nodes']))
append_preserve('Equation_Identifier_Registry.csv','identifier',ids)
append_preserve('TFT_GRSM_Proof_Register.csv','proof_id',[dict(proof_id=p['proof_id'],title=p['title'],status=p['status'],dependency_nodes=p['dependency_nodes'],source_registry_anchors=p['source_registry_anchors'],tex_filename=p['source_file'],tex_line=p['source_line'],pdf_page=p['pdf_page'],raw_tex=p['raw_tex'],sha256_exact_raw_tex=p['sha256_exact_raw_tex'],source_sha256=p['source_sha256'],verification=p['verification']+'; '+p['scope']) for p in prows])
# New private archive contains repo extension, baseline docs/geometry sources and refreshed standalone registers.
# The prior archive stays byte-identical at member level.
arc=out/'Final Drafts - BRIDGE-005.zip';shutil.copyfile(oldzip,arc)
prefix='Final Drafts/GRSM_Bridge_005_20261230/'
files={}
for p in sorted(repo.rglob('*')):
    if p.is_file() and '__pycache__' not in str(p):files['repository_extension/'+str(p.relative_to(repo))]=p
for p in sorted(base.rglob('*')):
    if p.is_file() and '__pycache__' not in str(p):files['repository_baseline/'+str(p.relative_to(base))]=p
for p in sorted(out.glob('*.csv')):files['updated_registries/'+p.name]=p
files['reproduction/build_checkpoint.py']=Path(__file__)
files['GITHUB_CHECKPOINT.json']=root/'GITHUB_CHECKPOINT.json'
for p in sorted((root/'prior_rerun').glob('*')):
    if p.is_file():files['reproduction/prior_grsm_rerun/'+p.name]=p
manifest={k:sha(p.read_bytes()) for k,p in files.items()}
with zipfile.ZipFile(arc,'a',compression=zipfile.ZIP_DEFLATED,compresslevel=7) as z:
    for key,p in files.items():z.write(p,prefix+key)
    z.writestr(prefix+'SHA256_MANIFEST.json',json.dumps(dict(baseline_commit='cd07b70fe9b2e497d9a6f68236f9da747b314c11',files_sha256=manifest),indent=2))
with zipfile.ZipFile(oldzip) as old,zipfile.ZipFile(arc) as new:
    assert len(new.namelist())==len(set(new.namelist()))
    assert new.testzip() is None
    assert all(sha(old.read(n))==sha(new.read(n)) for n in old.namelist())
    assert all(sha(new.read(prefix+k))==v for k,v in manifest.items())
    print('Archive',len(old.namelist()),'->',len(new.namelist()),'entries; all original and new member hashes verified')
