"""Regenerate PyR@TE reference models from the exact user archive; no scientific source patches."""
import argparse, hashlib, pathlib, subprocess, sys, tempfile, zipfile, shutil
P=pathlib.Path
HERE=P(__file__).resolve().parent
ARCHIVE_SHA="57a5f2dedec455ed8e217ddc343a2193ea711a02d7a4f8426d0f95ade8f7fbb0"
def run(archive,out):
    assert hashlib.sha256(archive.read_bytes()).hexdigest()==ARCHIVE_SHA
    out=out.resolve();out.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="tft-pyrate-") as tmp:
        root=P(tmp)
        with zipfile.ZipFile(archive) as z:
            for n in z.namelist():
                if not (root/n).resolve().is_relative_to(root):raise ValueError("unsafe zip path")
            z.extractall(root)
        vendor=root/"pyrate-master"
        settings=vendor/"default.settings"
        t=settings.read_text();old='EndCommands : "pdflatex [name].tex, pdflatex [name].tex"'
        assert old in t;settings.write_text(t.replace(old,'EndCommands : "true"'))
        shutil.copy2(HERE/"FSG_SM3RHN.model",vendor/"models/FSG_SM3RHN.model")
        for name,loop in (("SM",1),("SM",2),("FSG_SM3RHN",2)):
            res=root/f"results-{name}-{loop}"
            dest=out/f"{name}-{loop}.log"
            with dest.open("w") as f:
                p=subprocess.run([sys.executable,str(vendor/"pyR@TE.py"),"-m",f"models/{name}.model","-l",str(loop),"-res",str(res),"-no-tex","-no-math"],cwd=vendor,stdout=f,stderr=subprocess.STDOUT,check=False)
            found=list(res.rglob("RGEs.py"))
            if p.returncode or len(found)!=1:
                raise RuntimeError(f"{name} loop {loop}: exit={p.returncode} files={found}; see {dest}")
            shutil.copy2(found[0],out/f"{name}-{loop}_RGEs.py")
            print(name,loop,"PASS",flush=True)
if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument("--archive",type=P,default=P("sources/supplied/pyrate/pyrate-master.zip"))
    a.add_argument("--output",type=P,required=True)
    v=a.parse_args();run(v.archive.resolve(),v.output)
