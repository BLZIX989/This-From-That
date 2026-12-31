"""Append the independent provisional P1-ADM supplement to the immutable REV.01-49 TeX.
Requires Pandoc, then XeLaTeX (twice or until references settle).
The original numbered derivations are not re-generated or re-numbered.
"""
from pathlib import Path
import re, subprocess, hashlib
here=Path(__file__).resolve().parent
base=here/'TFT_REV_001_049_Working_Proofs.tex'
assert hashlib.sha256(base.read_bytes()).hexdigest()=='2ac474a0155c1afc82c919e6a1dc48627a58f410eced415bcf2e652b806b4406'
src=(here.parents[1]/'docs/reverse-reconstruction/adm-matter-boundary.md').read_text()
src=re.sub(r'(?ms)^```math\n(.*?)\n```\s*$',lambda m:'\n$$\n'+m.group(1)+'\n$$\n\n',src)
body=subprocess.run(['pandoc','-f','markdown+tex_math_single_backslash','-t','latex'],
    input=src,text=True,capture_output=True,check=True).stdout
body=body.replace('\\label{verification-boundary-and-future-reconciliation}', '\\label{p1-adm-verification-boundary}')
tex=base.read_text().replace('Working proofs REV.01--49','REV.01--49 + P1-ADM')
tex=tex.replace('working proof series, REV.01--49','working proof series, REV.01--49 and P1-ADM supplement')
assert tex.count('\\end{document}')==1
tex=tex.replace('\\end{document}', '\\clearpage\n'+body+'\n\\end{document}')
(here/'TFT_REV_001_049_P1_ADM_Working_Proofs.tex').write_text(tex)
