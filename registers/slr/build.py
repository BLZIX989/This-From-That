"""Rebuild the SLR crosswalk from immutable source rows and later transcriptions."""
import csv
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
LINKS = {
    "613F":"path_cs residual_gap", "613G":"finite_quadratic_error ratio_lower ratio_upper paired_margin cutoff_conversion",

    "613":"paired persistence", "613A":"square penalty finiteBracket",
    "613B":"paired", "613C":"weightedPenalty constantTrial",
    "612":"uniform radii fixedCutoffCounterexample", "612A":"firstMoment distinctSpin",
    "612B":"trialEnergy firstMoment", "612C":"groundCommutator",
    "612D":"localJacobi thirdMoment tail halfMass",
    "A01":"phaseSquare", "150":"normalizedWeight", "162":"witness", "177":"ward", "231":"phaseSquare", "232":"phaseSquare", "233":"phaseSquare", "568":"relativeOrder", "610":"normalizedWeight",
    "042":"invariantRange", "068":"finiteVariance", "069":"finiteVariance quarticSign",
    "071":"inverseDerivative", "121":"twoPole", "122":"twoPole", "123":"taylorRemainder",
    "158":"splitKernel scalarKernel integrateAffine", "263":"filterThird filterLoss",
    "265":"finiteVariance", "266":"survival", "405":"finiteVariance",
    "431":"projectionVariance", "470":"schurEliminate", "479":"mixingExpansion",
    "480":"mixingExpansion", "481":"mixingSpectrum", "564":"inverseDifference",
    "571":"schurEliminate schurResponse", "578":"schurEliminate schurResponse",
    "600":"normRecovery", "602":"splitKernel supportMargin", "603":"scalarKernel",
    "604":"reciprocalMean", "608":"scaling scaledResponse", "609":"probeDifference",
    "610A":"twoSite vectorAlias", "610B":"amgmKernel obstruction",
    "610C":"splitKernel scalarKernel integrateAffine supportMargin",
    "610D":"markovMargin momentThreshold",
    "611":"supportMargin gapless persistence uniformGapless tangentBand tangentMean tangentMargin uniformTangent finiteComparison"
}
entries = {}
for path in [ROOT/"registers/grsm-progress/records/TFT_Spectral_Legendre_Equation_Registry_Extended.csv",
             ROOT/"docs/spectral-legendre/register-supplement.csv"]:
    with path.open(encoding="utf-8-sig", newline="") as src:
        reader = csv.reader(src)
        header = next(reader)
        for row in reader:
            k = row[0].removeprefix("TFT-SLR-")
            assert len(row) == 7 and k not in entries and row[3]
            entries[k] = row + ["original row"]

for line in (HERE/"recovered.txt").read_text().splitlines():
    k, title, eq = line.split("|", 2)
    assert k not in entries and eq
    source = "Recovered SLR discussion, tag " + k
    status = "Historical statement"
    note = "Original model assumptions required. See proof notes for scope."
    kind = "transcription"
    if k in ("429", "578"):
        kind = "partial" if k == "429" else "reconstructed Schur expression"
    if k == "602" or k >= "608":
        kind = "stage summary" if k != "602" else "reconstructed from solver"
        source = "reproducibility/" + {"602":"TFT_SLR_608.py", "608":"TFT_SLR_608.py",
            "609":"TFT_SLR_609.py", "611":"slr-611/README.md"}.get(k,"slr-610/PROOFS.md")
        status = "Conditional bound or convention"
        note = "Positive M1 for probabilities. Uniform model hypotheses open."
        if k == "610A":
            status, note = "Operator identity", "N=2 scalar probability undefined"
        if k == "610D":
            note = "A bounds vector second moment, B_s>0 bounds scalar inverse moment"
        if k == "611":
            note = "Vector support above or at 0<=g<c. v<=F_v and F_s<=u."
    entries[k] = ["TFT-SLR-"+k, "Microscopic spectral response", title, eq, status, note, source, kind]

for suffix, title, eq in [
    ("", "Uniform vector survival", r"p_v(R)\ge 1-289(868+384\rho)/(1644R^2)"),
    ("A", "Vector sum rule", r"M_1=-\tfrac43(\langle X\rangle/N+4)"),
    ("B", "Dimer and three-spin bounds", r"1644/289\le M_1\le32/3"),
    ("C", "Local exchange ceiling", r"T\preceq217I,\quad M_{3,X}\le868"),
    ("D", "Electric locality and vector tail", r"M_3\le868+384\rho,\quad R^2(1-p_v(R))\le M_3/M_1"),
]:
    k = "612"+suffix
    entries[k] = ["TFT-SLR-"+k, "Staggered vector", title, eq, "Analytical with integer certificate",
                  "Even N>=6, rho>0, R>0, 608 Hamiltonian. Paired separation open.",
                  "reproducibility/slr-612/proofs.tex", "new derivation"]

for suffix, title, eq in [
    ("", "Paired excess", r"D\ge(425/576)(F_v-16F_s-36/425)"),
    ("A", "Trial identity", r"A=K^2+z^2I,\quad r=f-Ax,\quad F-Q(x)=\langle r,KA^{-1}r\rangle/M_1"),
    ("B", "Paired trial certificate", r"D\ge(425/576)(Q_v-16(Q_s+W_s)-36/425)"),
    ("C", "Energy-weighted residual", r"W_s=\langle r_s,K r_s\rangle/(z^2 M_{1,s})"),
    ("D", "Electronic projected solve", r"(K^2+z^2 I)x=f,\quad F=\langle f,Kx\rangle/M_1"),
]:
    k = "613"+suffix
    entries[k] = ["TFT-SLR-"+k, "Projected response", title, eq,
                  "Numerical benchmark" if suffix=="D" else "Conditional identity or bound",
                  "Two-cell electronic benchmark" if suffix=="D" else "Positive M1, z=5/6. Uniform paired excess open.",
                  "reproducibility/slr-613/proofs.tex", "new derivation"]

for suffix, title, eq, status, note in [
    ("E", "Exact integer ground enclosure", r"r_i=(Au)_i/(4u_i),\quad \ell=\min_i r_i\le E_0\le e=\sum_i\pi_i r_i", "Analytical with integer witness", "Positive trial on signed connected ring; N=4 at rho=9,64 checked."),
    ("F", "Tree gap and ground transfer", r"C_T=\sum_t\pi(U_t)(1-\pi(U_t))/c_t,\quad E_1\ge\ell+1/\widehat C_T,\quad \|\widehat\Omega-\Omega\|\le3\widehat r/[2(g-e+\ell)]", "Analytical with rational certificate", "Positive connected tree, g>e-ell. Lean covers path and residual steps only."),
    ("G", "Ground-aware paired response interval", r"L_v-16U_s-36/425\le\delta_N\le U_v-16L_s-36/425", "Proven conditional interval", "Enclosures include ground transfer and quadratic residual."),
    ("H", "Exact four-site positive margins", r"\delta_{4,9}\ge0.044710760610,\quad\delta_{4,64}\ge0.220916686546", "Exact rational finite certificate", "No uniform size claim. Six-site archived values remain conditional."),
]:
    k = "613"+suffix
    entries[k] = ["TFT-SLR-"+k,"Paired spectral response",title,eq,status,note,
                  "reproducibility/slr-613-exact/proofs.tex","new derivation"]

for suffix,title,eq,status,note,links in [
    ("","Size-uniform local Krylov witnesses",r"L_v-16U_s>36/425","Open microscopic target","Fixed exchange units; not the electronic refinement.","paired_approximation paired_positive"),
    ("A","Separate variational optimization",r"L=\int(2P-aP^2)d\nu,\quad U=t^{-1}\int(1-2yP+yaP^2)d\nu","Exact analytical identity","Normal-equation Gram optimization; Lean scalar/finite components.","lower_deficit upper_deficit pointwise_bracket finite_bracket lower_normal_equation upper_normal_equation"),
    ("B","Unreduced local gauge Hamiltonian",r"h_x=X_x+\rho(1-P_x),\quad -16I\le X_x\le0","Exact local operator identity","Two-site integer gauge and projector algebra independently checked.",""),
    ("C","Uniform odd-moment envelope",r"M_m\le16b^2(2\ell+m-1)(\ell+m)! (16+\rho)^{m-1}/\ell!","Proven analytical bound","Odd m, fixed exchange units; absolute rather than normalized ceiling.",""),
    ("D","Uniform polynomial completeness",r"\sup_{\nu\in\mathcal C}|F-L(P_v)|,\ \sup_{\nu\in\mathcal C}|U(P_s)-F|<\epsilon","Conditional analytical theorem","Exponential moment envelope; scalar first-moment floor unresolved. No constructive degree.","paired_approximation paired_positive"),
    ("E","Optimized mixed-degree trials",r"\delta_{4,9}^{(6,10)}\approx0.01137563,\quad\delta_{4,64}^{(5,8)}\approx0.00553297","Conditional numerical diagnostics","Reuses archived N=4 ground witnesses. Not rational intervals.",""),
    ("F","Local ground-state certificate target",r"\langle T_v-L C_{v,1}\rangle\ge0,\quad\langle U C_{s,1}-T_s\rangle\ge0,\quad L-16U>36/425","Open sufficient criterion","Identical abstract measures defeat moment-only ceilings; actual microscopic contrast open.","constant_lower equal_energy_obstruction"),
]:
    k="614"+suffix
    entries[k]=["TFT-SLR-"+k,"Paired spectral response",title,eq,status,note,
                "reproducibility/slr-614/proofs.tex","new derivation"]
    if links: LINKS[k]=links

for suffix,title,eq,status,note,links in [
    ("","Uniform scalar first-moment normalization",r"\liminf_N M_{1,s,N}>0","Open microscopic target","Finite positivity proven; uniform floor not established.",""),
    ("A","Exact local scalar sum rule and norm ceiling",r"M_{1,s,N}=\langle C\rangle_N,\quad0\le M_{1,s,N}\le548","Proven analytical with exact matrix certificate","11 nested-commutator terms on four sites, fixed exchange units.","patch_row_arithmetic"),
    ("B","Finite scalar positivity from Marshall witness",r"Dg_N\ge\gamma_N g_N,\quad M_{1,s,N}\ge\Delta_N\gamma_N^2|\langle g_N,\Omega_N\rangle|^2/N>0","Proven finite analytical","Even N>=8 and N=4. No uniform gap or overlap floor.","positive_componentwise_overlap dimer_pattern_floor finite_gap_floor"),
    ("C","Translation-consistent local relaxation obstruction",r"\langle C\rangle=0,\quad\langle\bar X\rangle=-89291179314419940763/10104800350669040251","Exact rational relaxation counterexample","Marshall-positive cyclic spin marginal; no singlet, stability or infinite consistency assertion.","patch_counterexample translation_relaxation_energy"),
    ("D","Exact four-site scalar first moment intervals",r"48.223386726\le M_{1,s,4}(9)\le48.223388121,\quad43.449020902\le M_{1,s,4}(64)\le43.449031325","Exact rational finite intervals","Includes ground vector uncertainty; no asymptotic claim.","ground_transfer finite_intervals_positive"),
    ("E","Local cross witness for scalar floor",r"|c_{s,b,N}|^2\le M_{1,b,N}M_{1,s,N}\le A_bM_{1,s,N}","Proven conditional criterion","A uniform nonzero cross expectation closes the scalar floor. Zero moment forces all fixed cross expectations to vanish.","cross_floor absolute_cross_floor"),
    ("F","Local ground-state stability hierarchy",r"G_{ij}=\langle B_i^\dagger[H,B_j]\rangle\succeq0,\quad\beta_r=\min_{\Gamma_r}\operatorname{Tr}(\Gamma_r C)","Analytical hierarchy; positive level open","A finite positive level suffices; compactness equivalent to no zero state in the hierarchy.",""),
]:
    k="615"+suffix
    entries[k]=["TFT-SLR-"+k,"Scalar normalization",title,eq,status,note,
                "reproducibility/slr-615/proofs.tex","new derivation"]
    if links: LINKS[k]=links
for suffix,title,eq,status,note,links in [
    ("","Dimensional extension",r"C_N\mapsto C_N^{\square d}","Explicit model-family extension","Dimension is chosen, not emergent. SLR-616 remains independent.",""),
    ("A","Product Laplacian and diffusion",r"\lambda_h(\mathbf k)=4h^{-2}\sum_i\sin^2(hk_i/2),\quad d_s^{(d)}=d\,d_s^{(1)}","Exact analytical identity","Spatial spectral dimension tends to d in a continuum diffusion window; finite volume IR tends to zero.","product_heat_log_derivative"),
    ("B","Higher-dimensional four-flag exchange",r"H=\sum_{e}(X_e+\rho(1-P_e)),\quad \chi(x)=(-1)^{\sum_i x_i}","Explicit microscopic extension","Fixed exchange units, even torus; directional scalar bond. Not the original electronic refinement.",""),
    ("C","Uniform vector first moment in three dimensions",r"164364/10201\le M_{1,v}\le64/3","Proven analytical","Marshall symmetry, site dimer trial, local exchange ceiling.","dimer_floor_three vector_floor_from_energy vector_ceiling_from_energy"),
    ("D","Connected moment envelope in d spatial dimensions",r"M_m\le16b^2\ell(\ell+m)(16+\rho)^{m-1}\prod_{r=0}^{m-1}[(2d-1)(\ell+r)+1]","Proven analytical","Odd m, connected bare probe, fixed exchange units; 3D M3v and scalar M1 ceilings, loose vector survival radii.","three_dimensional_counts radius_nine radius_sixty_four"),
    ("E","Lorentzian reference versus microscopic emergence",r"I\ddot\phi+C L_h\phi=0,\quad\omega^2=(C/I)\lambda_h","Conditional reference dispersion","Speed supplied, not derived; common microscopic cone and physical refinement open.",""),
]:
    k="DIM-002"+suffix
    entries[k]=["TFT-SLR-"+k,"Dimensional extension",title,eq,status,note,
                "reproducibility/slr-dim-002/README.md","new derivation"]
    if links: LINKS[k]=links

ids = ["A01"] + [f"{n:03}" for n in range(1,611)] + ["610"+x for x in "ABCD"] + ["611","612"] + ["612"+x for x in "ABCD"] + ["613"] + ["613"+x for x in "ABCDEFGH"] + ["614"] + ["614"+x for x in "ABCDEF"] + ["615"] + ["615"+x for x in "ABCDEF"] + ["DIM-002"] + ["DIM-002"+x for x in "ABCDE"]
assert set(LINKS) <= entries.keys() <= set(ids)
lean = (ROOT/"formal/lean-4.19/slr/SLR.lean").read_text()
lean += "\n" + (ROOT/"formal/lean-4.19/slr/Microscopic.lean").read_text()
lean += "\n" + (ROOT/"formal/lean-4.19/slr/Paired.lean").read_text()
lean += "\n" + (ROOT/"formal/lean-4.19/slr-613/PairedResponse.lean").read_text()
lean += "\n" + (ROOT/"formal/lean-4.19/slr-614/LocalWitness.lean").read_text()
lean += "\n" + (ROOT/"formal/lean-4.19/slr-615/ScalarFloor.lean").read_text()
lean += "\n" + (ROOT/"formal/lean-4.19/slr-dim-002/Dimensional.lean").read_text()
names = set(re.findall(r"^theorem (\w+)", lean, re.M))
assert all(set(v.split()) <= names for v in LINKS.values())
with (HERE/"registry.csv").open("w", newline="", encoding="utf8") as stream:
    out = csv.writer(stream, lineterminator="\n")
    out.writerow(header+["Recovery","Lean_components_only"])
    for k in ids:
        row = entries.get(k, ["TFT-SLR-"+k,"","","","Unresolved","Source assignment needed","","gap"])
        out.writerow(row+[LINKS.get(k,"")])
print(len(entries), "populated including sixteen subentries,", len(ids)-len(entries), "unresolved,", len(LINKS), "with Lean links")
