"""Append provisional P1-CH to the verified cumulative REV.01–49/P1-ADM/P1-YM LaTeX.
Use Pandoc and XeLaTeX until references settle; earlier statements unchanged."""
from pathlib import Path
import hashlib,re,subprocess
here=Path(__file__).resolve().parent
base=here/'TFT_REV_001_049_P1_ADM_YM_Working_Proofs.tex'
assert hashlib.sha256(base.read_bytes()).hexdigest()=='b9f360f619a92806d9ffea291357048dd46f38071f012982fdad2e70b063f233'
src=(here.parents[1]/'docs/reverse-reconstruction/chiral-tetrad-adm.md').read_text()
src=re.sub(r'(?ms)^```math\n(.*?)\n```\s*$',lambda m:'\n$$\n'+m.group(1)+'\n$$\n\n',src)
body=subprocess.run(['pandoc','-f','markdown+tex_math_single_backslash','-t','latex'],input=src,text=True,capture_output=True,check=True).stdout
body=body.replace('\\label{scope}', '\\label{p1-ch-scope}')
tex=base.read_text().replace('REV.01--49 + P1-ADM + P1-YM','REV.01--49 + ADM/YM/CH')
tex=tex.replace('and P1-ADM/P1-YM supplements','and P1-ADM/P1-YM/P1-CH supplements')
assert tex.count('\\end{document}')==1
tex=tex.replace('\\end{document}','\\clearpage\n'+body+'\n\\end{document}')
(here/'TFT_REV_001_049_P1_ADM_YM_CH_Working_Proofs.tex').write_text(tex)
