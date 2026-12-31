"""Append reconstructed REV.50–58 to the preserved cumulative ADM/YM manuscript."""
from pathlib import Path
import hashlib,re,subprocess
here=Path(__file__).resolve().parent
base=here/'TFT_REV_001_049_P1_ADM_YM_Working_Proofs.tex'
src=(here.parents[1]/'docs/reverse-reconstruction/geometric-action-rebuild.md').read_text()
src=re.sub(r'(?ms)^```math\n(.*?)\n```\s*$',lambda m:'\n$$\n'+m.group(1)+'\n$$\n\n',src)
body=subprocess.run(['pandoc','-f','markdown+tex_math_single_backslash','-t','latex'],input=src,text=True,capture_output=True,check=True).stdout
# Break long immutable hashes at 16-character boundaries without changing digits.
body=re.sub(r"\\texttt\{([0-9a-f]{40,64})\}",lambda m:r"\texttt{"+r"\allowbreak{}".join(m.group(1)[i:i+16] for i in range(0,len(m.group(1)),16))+"}",body)
assert hashlib.sha256(base.read_bytes()).hexdigest()=="b9f360f619a92806d9ffea291357048dd46f38071f012982fdad2e70b063f233", "unexpected cumulative source"
tex=base.read_text()
tex=tex.replace('REV.01--49 + P1-ADM + P1-YM','REV.01--58 + P1-ADM + P1-YM')
tex=tex.replace('REV.01--49 and P1-ADM/P1-YM supplements','REV.01--58 and P1-ADM/P1-YM supplements')
assert tex.count('\\end{document}')==1
tex=tex.replace('\\end{document}','\\clearpage\n'+body+'\n\\end{document}')
(here/'TFT_REV_001_058_P1_ADM_YM_Working_Proofs.tex').write_text(tex)
