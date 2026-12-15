"""Statistics review, project 09 - step 5: summarise the MAGMA reruns and quantify MAGMA vs S-LDSC concordance.
Outputs: ../salidas/05_resumen.json, ../salidas/TableS_robustez_clusters.csv, TableS_robustez_superclusters.csv,
TableS_condicional_pares.csv, TableS_magma_vs_sldsc.csv"""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../.."))
import csv, json
from pathlib import Path
import numpy as np
from scipy import stats

P = Path(_os.path.join(DATA_DIR, "manuscritos/ARTICULOS/09 - Genes de riesgo GWAS y circuitos/2_PROYECTO/codigo_y_datos/salidas"))
B = Path(__file__).parents[1]; RUN = B / "magma" / "runs"; OUT = B / "salidas"


def fdr(p):
    p = np.asarray(p, float); o = np.argsort(p); q = np.empty_like(p)
    a = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    q[o] = np.minimum(a, 1); return q


def leer(f):
    L = [l.split() for l in open(f) if not l.startswith("#")]
    cab = L[0]; d = {}
    for c in L[1:]:
        r = dict(zip(cab, c))
        if r.get("P", "NA") == "NA":
            continue
        d[r.get("FULL_NAME", r["VARIABLE"])] = {"beta": float(r["BETA"]), "se": float(r["SE"]), "p": float(r["P"]), "ngenes": int(r["NGENES"])}
    q = fdr([v["p"] for v in d.values()])
    for v, qq in zip(d.values(), q):
        v["q"] = float(qq)
    return d


def run(n):
    f = RUN / f"{n}.gsa.out.txt"
    return leer(f) if f.exists() else None


lab = {l.split("\t")[0]: (l.split("\t")[1], int(l.split("\t")[2])) for l in list(open(P / "siletti_cluster_labels.tsv", encoding="utf-8"))[1:]}
base_cl = leer(P / "mdd2025_siletti_cluster_top10.gsa.out.txt"); base_sc = leer(P / "mdd2025_siletti_supercluster_top10.gsa.out.txt")
sig18 = [k for k, v in sorted(base_cl.items(), key=lambda t: t[1]["p"]) if v["q"] < 0.05]
R = {}
variants_cl = ["cl_top05", "cl_top20", "cl_cpm10", "cl_deciles", "cl_top10_atlasuniverse", "cl_top10_noMHC", "cl_top10_w10", "cl_top10_cond_pan"]
rows = []
for k in base_cl:
    rows.append({"cluster": k, "class": lab[k][0], "nuclei": lab[k][1], "top10_beta": base_cl[k]["beta"], "top10_p": base_cl[k]["p"], "top10_q": base_cl[k]["q"]})
summ = {}
for v in variants_cl:
    d = run(v)
    if d is None:
        continue
    d = {k: x for k, x in d.items() if k != "pan_neuronal"}
    if v == "cl_top10_cond_pan":
        q = fdr([x["p"] for x in d.values()])
        for x, qq in zip(d.values(), q): x["q"] = float(qq)
    for r in rows:
        x = d.get(r["cluster"]); r[f"{v}_p"] = x["p"] if x else None; r[f"{v}_q"] = x["q"] if x else None
    common = [k for k in base_cl if k in d]
    summ[v] = {"n_q05": int(sum(d[k]["q"] < 0.05 for k in d)), "sig18_still_q05": int(sum(d[k]["q"] < 0.05 for k in sig18 if k in d)),
               "sig18_nominal": int(sum(d[k]["p"] < 0.05 for k in sig18 if k in d)),
               "spearman_logp_vs_top10": float(stats.spearmanr([-np.log10(base_cl[k]["p"]) for k in common], [-np.log10(d[k]["p"]) for k in common])[0]),
               "classes_q05": dict(sorted({c: sum(1 for k in d if d[k]["q"] < 0.05 and lab[k][0] == c) for c in {lab[k][0] for k in d}}.items(), key=lambda t: -t[1])[:8]),
               "nonneuronal_q05": int(sum(1 for k in d if d[k]["q"] < 0.05 and lab[k][0] in {"Astrocyte", "Bergmann glia", "Committed oligodendrocyte precursor", "Ependymal", "Fibroblast", "Microglia", "Oligodendrocyte", "Oligodendrocyte precursor", "Vascular"}))}
    summ[v]["classes_q05"] = {c: n for c, n in summ[v]["classes_q05"].items() if n > 0}
R["clusters"] = summ
with open(OUT / "TableS_robustez_clusters.csv", "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader()
    w.writerows(sorted(rows, key=lambda r: r["top10_p"]))
# superclusters
srows = []
for k in base_sc:
    r = {"supercluster": k, "top10_beta": base_sc[k]["beta"], "top10_p": base_sc[k]["p"], "top10_q": base_sc[k]["q"]}
    for v in ["sc_top05", "sc_top20", "sc_cpm10", "sc_deciles", "sc_top10_atlasuniverse", "sc_top10_noMHC"]:
        d = run(v)
        if d:
            x = d.get(k) or d.get(k[:28]); r[f"{v}_p"] = x["p"] if x else None; r[f"{v}_q"] = x["q"] if x else None
    srows.append(r)
R["superclusters"] = {v: {"min_q": min(r[f"{v}_q"] for r in srows if r.get(f"{v}_q") is not None),
                          "best": min(((r["supercluster"], r[f"{v}_p"]) for r in srows if r.get(f"{v}_p") is not None), key=lambda t: t[1])}
                      for v in ["sc_top05", "sc_top20", "sc_cpm10", "sc_deciles", "sc_top10_atlasuniverse", "sc_top10_noMHC"] if f"{v}_q" in srows[0]}
with open(OUT / "TableS_robustez_superclusters.csv", "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=list(srows[0])); w.writeheader(); w.writerows(sorted(srows, key=lambda r: r["top10_p"]))
# regional and stress
reg0 = leer(P / "mdd2025_ahba_dk.gsa.out.txt"); regm = run("ahba_noMHC")
if regm:
    R["regional_noMHC"] = {"n_q05": int(sum(v["q"] < 0.05 for v in regm.values())), "q05": sorted(k for k, v in regm.items() if v["q"] < 0.05),
                           "spearman_beta_vs_primary": float(stats.spearmanr([reg0[k]["beta"] for k in reg0], [regm[k]["beta"] for k in reg0])[0])}
for v in ("stress_noMHC", "stress_noDRD2"):
    d = run(v)
    if d:
        R[v] = {k: {"beta": x["beta"], "p": x["p"], "q": x["q"], "ngenes": x["ngenes"]} for k, x in d.items()}
pan = run("pan_alone"); R["pan_neuronal_alone"] = pan
cp = run("sig18_cond_pan")
if cp:
    R["sig18_conditional_on_pan"] = {k: {"p_marginal": base_cl[k]["p"], "p_cond": cp[k]["p"], "beta_cond": cp[k]["beta"]} for k in sig18 if k in cp}
# joint pairs: parse MODEL column
f = RUN / "sig18_jointpairs.gsa.out.txt"
if f.exists():
    L = [l.split() for l in open(f) if not l.startswith("#")]
    cab = L[0]; recs = [dict(zip(cab, c)) for c in L[1:]]
    models = {}
    for r in recs:
        models.setdefault(r["MODEL"], []).append(r)
    pr = []
    for m, rs in models.items():
        if len(rs) != 2:
            continue
        a, b = rs
        if "pan_neuronal" in (a["VARIABLE"], b["VARIABLE"]):
            continue
        pr.append({"set_A": a["VARIABLE"], "set_B": b["VARIABLE"], "class_A": lab[a["VARIABLE"]][0], "class_B": lab[b["VARIABLE"]][0],
                   "p_A_joint": float(a["P"]), "p_B_joint": float(b["P"]), "p_A_marg": base_cl[a["VARIABLE"]]["p"], "p_B_marg": base_cl[b["VARIABLE"]]["p"]})
    with open(OUT / "TableS_condicional_pares.csv", "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pr[0])); w.writeheader(); w.writerows(pr)
    same = [p for p in pr if p["class_A"] == p["class_B"]]; diff = [p for p in pr if p["class_A"] != p["class_B"]]
    both = lambda ps: sum(p["p_A_joint"] < 0.05 and p["p_B_joint"] < 0.05 for p in ps)
    R["joint_pairs"] = {"n_pairs": len(pr), "within_class": len(same), "within_both_nominal": both(same),
                        "between_class": len(diff), "between_both_nominal": both(diff),
                        "median_logp_ratio_within": float(np.median([np.log10(p["p_A_joint"]) / np.log10(p["p_A_marg"]) for p in same] + [np.log10(p["p_B_joint"]) / np.log10(p["p_B_marg"]) for p in same])),
                        "median_logp_ratio_between": float(np.median([np.log10(p["p_A_joint"]) / np.log10(p["p_A_marg"]) for p in diff] + [np.log10(p["p_B_joint"]) / np.log10(p["p_B_marg"]) for p in diff]))}
st = OUT / "03_stepwise.txt"
R["stepwise"] = st.read_text() if st.exists() else None
# MAGMA vs S-LDSC concordance
sl = {r["Name"]: r for r in csv.DictReader(open(P / "sldsc" / "09_sldsc_results_fdr.csv"))}
z_sl = {k: float(r["Coefficient"]) / float(r["Coefficient_std_error"]) for k, r in sl.items()}
mrows = []
for k, v in base_sc.items():
    if k in z_sl:
        mrows.append({"family": "supercluster", "set": k, "magma_beta": v["beta"], "magma_z": v["beta"] / v["se"], "magma_p": v["p"], "sldsc_coef_z": z_sl[k], "sldsc_p": float(sl[k]["Coefficient_P_value"])})
rt = run("ahba_region_top10")
if rt:
    for k, v in rt.items():
        if k in z_sl:
            mrows.append({"family": "region_top10", "set": k, "magma_beta": v["beta"], "magma_z": v["beta"] / v["se"], "magma_p": v["p"], "sldsc_coef_z": z_sl[k], "sldsc_p": float(sl[k]["Coefficient_P_value"])})
with open(OUT / "TableS_magma_vs_sldsc.csv", "w", newline="", encoding="utf-8-sig") as fh:
    w = csv.DictWriter(fh, fieldnames=list(mrows[0])); w.writeheader(); w.writerows(mrows)
conc = {}
for fam in ("supercluster", "region_top10"):
    m = [r for r in mrows if r["family"] == fam]
    if len(m) > 3:
        rho, p = stats.spearmanr([r["magma_z"] for r in m], [r["sldsc_coef_z"] for r in m])
        top5m = {r["set"] for r in sorted(m, key=lambda r: r["magma_p"])[:5]}; top5s = {r["set"] for r in sorted(m, key=lambda r: r["sldsc_p"])[:5]}
        conc[fam] = {"n": len(m), "spearman_z": float(rho), "p_naive": float(p), "top5_overlap": len(top5m & top5s), "top5_magma": sorted(top5m), "top5_sldsc": sorted(top5s)}
if rt:
    conc["region_top10_magma_n_q05"] = int(sum(v["q"] < 0.05 for v in rt.values()))
    conc["region_top10_magma_best"] = min(((k, v["p"], v["q"]) for k, v in rt.items()), key=lambda t: t[1])
R["magma_vs_sldsc"] = conc
(OUT / "05_resumen.json").write_text(json.dumps(R, indent=1, default=float), encoding="utf-8")
print(json.dumps(R, indent=1, default=float)[:12000])
