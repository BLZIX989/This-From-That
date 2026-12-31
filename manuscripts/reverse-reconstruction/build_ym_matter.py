"""Append provisional P1-YM to the verified cumulative REV.01–49/P1-ADM LaTeX.
Use Pandoc and XeLaTeX until references settle; earlier statements unchanged."""
from pathlib import Path
import hashlib,re,subprocess
here=Path(__file__).resolve().parent
base=here/'TFT_REV_001_049_P1_ADM_Working_Proofs.tex'
assert hashlib.sha256(base.read_bytes()).hexdigest()=='20a5dca33f4457b5008498062ce838fd57511b89a6af0433aa6c059cb51512d5'
src=(here.parents[1]/'docs/reverse-reconstruction/yang-mills-adm.md').read_text()
src=re.sub(r'(?ms)^```math\n(.*?)\n```\s*$',lambda m:'\n$$\n'+m.group(1)+'\n$$\n\n',src)
body=subprocess.run(['pandoc','-f','markdown+tex_math_single_backslash','-t','latex'],input=src,text=True,capture_output=True,check=True).stdout
body=body.replace('\\label{scope}', '\\label{p1-ym-scope}')
tex=base.read_text().replace('REV.01--49 + P1-ADM','REV.01--49 + P1-ADM + P1-YM')
tex=tex.replace('and P1-ADM supplement','and P1-ADM/P1-YM supplements')
assert tex.count('\\end{document}')==1
tex=tex.replace('\\end{document}','\\clearpage\n'+body+'\n\\end{document}')
(here/'TFT_REV_001_049_P1_ADM_YM_Working_Proofs.tex').write_text(tex)
