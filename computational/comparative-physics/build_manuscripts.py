"""Generate typeset comparative reading editions from verbatim archived Markdown.
The raw sources remain authoritative. Source-export UI artifacts are omitted.
"""
from pathlib import Path
import re,html,subprocess,tempfile,sys

ROOT=Path(__file__).resolve().parents[2]
archive=ROOT/"sources/supplied/comparative-physics"
target=ROOT/"sources/latex/comparative-physics"
target.mkdir(parents=True,exist_ok=True)

def normalize_math(m):
    display=m.group(1)=="["
    content=m.group(2)
    # Export escaped punctuation inside LaTeX; preserve true TeX commands and row breaks.
    content=re.sub(r"\\([_*<>])",r"\1", content)
    content=content.replace("\\\\{",r"\{").replace("\\\\}",r"\}")
    content=content.replace("\\\\|",r"\|").replace("\\\\,",r"\,")
    # The chat export emits three backslashes and a space for alignment line breaks.
    content=re.sub(r"\\{3}(?=\s)",lambda _:r"\\",content)
    content=content.replace("\\\\[",r"\\[").replace("\\\\]",r"\\]")
    content=content.replace(chr(92)*3+"v",chr(92)*2+" v")
    content=content.replace(chr(92)*4+"-",chr(92)*2+"-")
    content=content.replace(chr(92)*4+"[",chr(92)*2+"[").replace(chr(92)*3+"[",chr(92)*2+"[")
    if display:return "\n\n$$"+content.strip()+"$$\n\n"
    return "$"+content+"$"

def convert(filename,slug,title):
    source=(archive/filename).read_text()
    text=html.unescape(source)
    # These image/favicons and UI-only text fragments have no mathematical content.
    text=re.sub(r"(?m)^\[image\]\([^\n]*\)\s*$","",text)
    text=re.sub(r"(?m)^Pasted text[^\n]*\.txt\s*$","",text)
    text=re.sub(r"(?ms)^### \*\*Interactive exact two-state example\*\*.*?(?=^Exact benchmark values:)","### Exact two-state example\n\nThe rotation and its projected probabilities are summarized by the exact values below.\n\n",text)
    text=re.sub(r"(?m)^0\u00b0\s*$|^45\u00b0\s*$|^90\u00b0\s*$|^02004006008005-cell16-cell600-cell\s*$","",text)
    text=re.sub(r"(?ms)^## \*\*One-loop Standard Model coupling evolution\*\*.*?(?=^The three lines approach)", "## One-loop coupling evolution\n\nAt the reported minimum the three inverse couplings are approximately 40.6196, 43.7963 and 39.8893. The mean is 41.435070 and the RMS separation is 1.696025. The corresponding scale is approximately 1.6073e14 GeV.\n\n",text)
    text=text.replace("### Exact two-state example\n\nThe rotation and its projected probabilities are summarized by the exact values below.","### Exact two-state example\n\nThe unitary rotation has matrix $$T(\\theta)=\\begin{pmatrix}\\cos\\theta&-\\sin\\theta\\\\\\sin\\theta&\\cos\\theta\\end{pmatrix}.$$ Its projected probabilities are summarized by the exact values below.")
    text=re.sub(r"(?ms)^Minimum one-loop inverse-coupling separation\s*^# \*\*1\.696024778241914\*\*\s*", "",text)
    # Display and inline math delimiters are doubled in the export.
    text=re.sub(r"\\\\(\[|\()(.*?)\\\\(?:\]|\))", normalize_math,text,flags=re.S)
    # Include a clear provenance and limitations note; originals remain unchanged.
    text=text.replace(text.splitlines()[0],
        "# "+title+"\n\n*Keith Blaze — December 2026. Comparative reading edition; mathematical claims and source identifiers are preserved. See TFT-SYNC-006 for fresh evidence and unresolved obligations.*",1)
    path=target/(slug+".tex")
    subprocess.run(["pandoc","-f","markdown+tex_math_dollars+raw_tex","-t","latex","--standalone","-V","geometry:margin=0.85in","-V","fontsize=11pt","-V","documentclass=article","-o",str(path)],input=text,text=True,check=True)
    t=path.read_text()
    # Keep all original equation tags and allow long displays to split vertically.
    t=t.replace(r"\begin{document}",r"\allowdisplaybreaks\setlength{\emergencystretch}{2em}"+ "\n"+r"\begin{document}",1)
    path.write_text(t)
    ids=set(re.findall(r"\\tag\{([^}]+)\}",source))
    got=set(re.findall(r"\\tag\{([^}]+)\}",t))
    if ids!=got:raise ValueError(f"Tag mismatch {slug}: {ids-got} / {got-ids}")
if __name__=="__main__":
    convert("Pasted text (2)(3).txt","TFT_PHY_001","TFT-PHY-001 — Variational, Hamiltonian and Constrained Dynamics")
    convert("Pasted text(20261231-025515).txt","TFT_COMP_002","TFT-COMP-002 — Standard Model Representation Theory, Anomaly Cancellation and Physical Parameters")
