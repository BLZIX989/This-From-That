"""Render the complete REV.01–49 source derivations as an editable LaTeX manuscript.
Requires pandoc; compile the generated .tex with XeLaTeX (twice for contents).
The repository Markdown sources remain authoritative.
"""
from pathlib import Path
import re
import subprocess

root=Path(__file__).resolve().parents[2]
here=Path(__file__).resolve().parent
docs=root/'docs/reverse-reconstruction'
names=['reference-kernels.md','chiral-stress-vertices.md','electroweak-flavor.md','nonlinear-gravity.md','phase1-functional-geometry.md']
chapters=[]
for name in names:
    src=(docs/name).read_text()
    # GitHub math fences render as AMS display math in the running proof.
    src=re.sub(r'(?ms)^' + chr(96)*3 + r'math\n(.*?)\n' + chr(96)*3 + r'\s*$',lambda m:'\n$$\n'+m.group(1)+'\n$$\n\n',src)
    # Avoid glyphs absent from Times-compatible text fonts by typesetting common
    # Unicode plain-text equations as written; symbols unavailable in the body
    # font are mapped to equivalent explicit LaTeX math for faithful rendering.
    # Normalize typographic arrow variants only, not mathematical statements.
    # Explicit math typesetting of inherited inline formulae that otherwise
    # overflow because GitHub prose used Unicode/ASCII rather than math fences.
    src=src.replace("[I((ω+i0)²−|k|²)]^{-1}",r"\([I((\omega+i0)^2-|\mathbf{k}|^2)]^{-1}\)")
    src=src.replace("I^{-1}/(2|k|)",r"\(I^{-1}/(2|\mathbf{k}|)\)")
    src=src.replace("I^{-1};",r"\(I^{-1}\);")
    src=src.replace("≅",r"\(\cong\)")
    src=src.replace("v²/4 [[g²,−gg'],[−gg',g'²]]",r"\(\frac{v^2}{4}\begin{pmatrix}g^2&-gg'\\-gg'&g'^2\end{pmatrix}\)")
    src=src.replace("s_W=g'/√(g²+g'²), c_W=g/√(g²+g'²), e_EM=gs_W=g'c_W",r"\(s_W=g'/\sqrt{g^2+g'^2}\), \(c_W=g/\sqrt{g^2+g'^2}\), \(e_{\rm EM}=gs_W=g'c_W\)")
    src=src.replace("S=−∫√(−g)[g^{μν}∂μφ∂νφ+m²φ²]/2",r"\(S=-\tfrac12\int\sqrt{-g}(g^{\mu\nu}\partial_\mu\phi\partial_\nu\phi+m^2\phi^2)\)")
    src=src.replace("δ√(−g)=−√(−g)g_{μν}δg^{μν}/2",r"\(\delta\sqrt{-g}=-\tfrac12\sqrt{-g}g_{\mu\nu}\delta g^{\mu\nu}\)")
    src=src.replace("∂μφ∂νφ−g_{μν}[(∂φ)²+m²φ²]/2",r"\(\partial_\mu\phi\partial_\nu\phi-\tfrac12g_{\mu\nu}[(\partial\phi)^2+m^2\phi^2]\)")
    src=src.replace(r"\(V=V_0+\lambda v^2 h^2+\lambda v h^3+\lambda h^4/4\).",r"\(V=V_0+\lambda v^2 h^2\)"+" "+r"\(+\lambda v h^3+\lambda h^4/4\).")
    src=src.replace("κ_g∫h_{μν}T^{μν}/2",r"\(\frac{\kappa_g}{2}\int h_{\mu\nu}T^{\mu\nu}\)")
    src=src.replace(r"\(R^\rho{}_{\sigma\mu\nu}=\partial_\mu\Gamma^\rho_{\nu\sigma}-\partial_\nu\Gamma^\rho_{\mu\sigma}+\Gamma^\rho_{\mu\lambda}\Gamma^\lambda_{\nu\sigma}-\Gamma^\rho_{\nu\lambda}\Gamma^\lambda_{\mu\sigma}\);",r"\["+r"\begin{aligned}R^\rho{}_{\sigma\mu\nu}={}&\partial_\mu\Gamma^\rho_{\nu\sigma}-\partial_\nu\Gamma^\rho_{\mu\sigma}\\&+\Gamma^\rho_{\mu\lambda}\Gamma^\lambda_{\nu\sigma}-\Gamma^\rho_{\nu\lambda}\Gamma^\lambda_{\mu\sigma}.\end{aligned}"+r"\]")
    if name=='reference-kernels.md': src=re.sub(r'(?m)^### (REV\.)',r'## \1',src)
    if name=='chiral-stress-vertices.md': src=re.sub(r'(?m)^## [0-9]+\. ', '## ', src)
    chapters.append(src)
intro=r"""---
title: "This From That"
subtitle: "Established Physical Foundations and Reverse Reconstruction"
author: "Keith Blaze"
date: "December 2026 — working proof series, REV.01–49"
documentclass: article
fontsize: 11pt
papersize: letter
geometry:
  - top=0.9in
  - bottom=0.9in
  - left=0.8in
  - right=0.8in
mainfont: "DejaVu Serif"
mathfont: "Latin Modern Math"
monofont: "DejaVu Sans Mono"
colorlinks: true
linkcolor: blue
urlcolor: blue
header-includes:
  - \usepackage{amsmath,amssymb}
  - \usepackage{fancyhdr}
  - \pagestyle{fancy}
  - \fancyhf{}
  - \fancyhead[L]{\small This From That}
  - \fancyhead[R]{\small Working proofs REV.01--49}
  - \fancyfoot[C]{\thepage}
  - \setlength{\headheight}{15pt}
  - \allowdisplaybreaks[1]
  - \setlength{\emergencystretch}{2em}
---
"""
preamble="""This cumulative working manuscript assembles the four repository reference-derivation checkpoints and their Phase I extension in dependency order, preserving their identifiers and argument text. It is a reconstruction of established classical and tree-level reference equations from their specified physical actions and mathematical assumptions, not a derivation of those actions or parameters from the microscopic TFT Hamiltonian. The repository proof register and exact source/verification manifests specify which algebraic consequences have been kernel-checked; REV.41–49 add actual functional calculus, local connection and manifold-bracket theorems, with the remaining global and functional obligations explicitly open. Verification evolves in the repository; consult the exact SHA-256 evidence rather than relying on the date of this manuscript. The original forward program and its negative results remain open.\n\n"""
md=intro+'\n'+preamble+'\n\n\\clearpage\n\n'.join(chapters)
subprocess.run(['pandoc','-f','markdown+tex_math_single_backslash','-t','latex','--standalone','--toc','--toc-depth=2','--pdf-engine=xelatex','-o',str(here/'TFT_REV_001_049_Working_Proofs.tex')],input=md,text=True,check=True)

# Give the two longer coefficient columns more room; the table data are unchanged.
out=here/'TFT_REV_001_049_Working_Proofs.tex'
tex=out.read_text()
old=r"""\begin{longtable}[]{@{}
  >{\raggedright\arraybackslash}p{(\columnwidth - 10\tabcolsep) * \real{0.1304}}
  >{\raggedleft\arraybackslash}p{(\columnwidth - 10\tabcolsep) * \real{0.1739}}
  >{\raggedleft\arraybackslash}p{(\columnwidth - 10\tabcolsep) * \real{0.1739}}
  >{\raggedleft\arraybackslash}p{(\columnwidth - 10\tabcolsep) * \real{0.1739}}
  >{\raggedleft\arraybackslash}p{(\columnwidth - 10\tabcolsep) * \real{0.1739}}
  >{\raggedleft\arraybackslash}p{(\columnwidth - 10\tabcolsep) * \real{0.1739}}@{}}"""
new=r"""\begin{longtable}[]{@{}
  >{\raggedright\arraybackslash}p{(\columnwidth - 10\tabcolsep) * \real{0.14}}
  >{\raggedleft\arraybackslash}p{(\columnwidth - 10\tabcolsep) * \real{0.10}}
  >{\raggedleft\arraybackslash}p{(\columnwidth - 10\tabcolsep) * \real{0.10}}
  >{\raggedleft\arraybackslash}p{(\columnwidth - 10\tabcolsep) * \real{0.10}}
  >{\raggedleft\arraybackslash}p{(\columnwidth - 10\tabcolsep) * \real{0.28}}
  >{\raggedleft\arraybackslash}p{(\columnwidth - 10\tabcolsep) * \real{0.28}}@{}}"""
tex=tex.replace(old,new)
# Allow long Git commit identifiers to wrap, preserving every character.
tex=re.sub(r"\\texttt\{([0-9a-f]{40})\}",lambda m:r"\allowbreak ".join(r"\texttt{"+m.group(1)[i:i+10]+"}" for i in range(0,40,10)),tex)
# This paragraph contains a long curvature convention; use relaxed local
# line spacing rather than allowing its inherited prose to cross the margin.
tex=tex.replace("The reference theory assumes a smooth four-dimensional oriented,",r"\begin{sloppypar}"+"\nThe reference theory assumes a smooth four-dimensional oriented,")
tex=tex.replace("canonical algebra requires separate model-specific proof.","canonical algebra requires separate model-specific proof.\n"+r"\end{sloppypar}")
out.write_text(tex)
