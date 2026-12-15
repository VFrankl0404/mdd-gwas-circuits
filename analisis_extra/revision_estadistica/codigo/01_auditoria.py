"""Statistics review, project 09 - step 1: recompute every reported number from the archived outputs (read-only).
Output: ../salidas/01_auditoria.json"""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../.."))
import csv, gzip, json, sys
from pathlib import Path
import numpy as np
from scipy import stats

P = Path(_os.path.join(DATA_DIR, "manuscritos/ARTICULOS/09 - Genes de riesgo GWAS y circuitos/2_PROYECTO/codigo_y_datos/salidas"))
OUT = Path(__file__).parents[1] / "salidas"; OUT.mkdir(exist_ok=True)
G = Path(_os.path.join(DATA_DIR, "datos_proyectos/09_gwas"))


def fdr(p):
    p = np.asarray(p, float); o = np.argsort(p); q = np.empty_like(p)
    a = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    q[o] = np.minimum(a, 1); return q


def gsa(f):
    L = [l.split() for l in open(f) if not l.startswith("#")]
    cab = L[0]; rows = []
    for c in L[1:]:
        d = dict(zip(cab, c))
        if d.get("P", "NA") == "NA":
            continue
        rows.append({"var": d.get("FULL_NAME", d["VARIABLE"]), "ngenes": int(d["NGENES"]), "beta": float(d["BETA"]), "se": float(d["SE"]), "p": float(d["P"])})
    for r, q in zip(rows, fdr([r["p"] for r in rows])):
        r["q"] = float(q)
    return rows


def genes(f):
    L = [l.split() for l in open(f)]
    return {c[0]: (c[1], int(c[2]), int(c[3]), float(c[7]), float(c[8])) for c in L[1:]}


R = {}
g35 = genes(P / "mdd2025_genes.genes.out.txt"); g10 = genes(P / "mdd2025_genes_w10.genes.out.txt")
b35 = 0.05 / len(g35); b10 = 0.05 / len(g10)
s35 = {k for k, v in g35.items() if v[4] < b35}; s10 = {k for k, v in g10.items() if v[4] < b10}
R["genes"] = {"n_tested_35_10": len(g35), "bonf_thr": b35, "n_sig": len(s35), "n_tested_w10": len(g10), "n_sig_w10": len(s10),
              "shared_sig": len(s35 & s10)}
mhc = [k for k, v in g35.items() if v[0] == "6" and v[2] >= 25_000_000 and v[1] <= 34_000_000]
R["genes"]["mhc_genes_tested"] = len(mhc); R["genes"]["mhc_genes_bonf"] = len(set(mhc) & s35)
(OUT / "mhc_genes_25_34Mb.txt").write_text("\n".join(mhc))
# GWAS sample size (n column = effective N, per README)
mx_n = 0; mx_tot = 0; nn = []
with gzip.open(G / "pgc-mdd2025_no23andMe_eur_v3-49-24-11_formatted.tsv.gz", "rt") as fh:
    cab = fh.readline().lstrip("#").rstrip("\n").split("\t"); i_n, i_ca, i_co = cab.index("n"), cab.index("ncases"), cab.index("ncontrols")
    for k, l in enumerate(fh):
        c = l.rstrip("\n").split("\t")
        n = float(c[i_n]); t = float(c[i_ca]) + float(c[i_co])
        if n > mx_n: mx_n = n
        if t > mx_tot: mx_tot, ca, co = t, float(c[i_ca]), float(c[i_co])
        if k % 50 == 0: nn.append(n)
R["gwas_n"] = {"max_neff": mx_n, "max_total": mx_tot, "cases_at_max": ca, "controls_at_max": co, "median_neff_sampled": float(np.median(nn))}

# superclusters
sc = gsa(P / "mdd2025_siletti_supercluster_top10.gsa.out.txt"); sc.sort(key=lambda r: r["p"])
R["supercluster_top10_top5"] = sc[:5]
scc = gsa(P / "mdd2025_siletti_supercluster.gsa.out.txt"); scc.sort(key=lambda r: r["p"])
R["supercluster_covar_top3"] = scc[:3]
# clusters
lab = {l.split("\t")[0]: (l.split("\t")[1], int(l.split("\t")[2])) for l in list(open(P / "siletti_cluster_labels.tsv", encoding="utf-8"))[1:]}
cl = gsa(P / "mdd2025_siletti_cluster_top10.gsa.out.txt")
sig = [r for r in cl if r["q"] < 0.05]
from collections import Counter
nom = Counter(lab[r["var"]][0] for r in cl if r["p"] < 0.05); tot = Counter(lab[r["var"]][0] for r in cl)
R["clusters"] = {"n": len(cl), "n_q05": len(sig), "n_bonf": sum(r["p"] < 0.05 / len(cl) for r in cl), "bonf_thr": 0.05 / len(cl),
                 "beta_range": [min(r["beta"] for r in sig), max(r["beta"] for r in sig)],
                 "ncells_range": [min(lab[r["var"]][1] for r in sig), max(lab[r["var"]][1] for r in sig)],
                 "n_p05": sum(r["p"] < 0.05 for r in cl), "expected_p05": 0.05 * len(cl),
                 "binom_p_excess_nominal": float(stats.binomtest(sum(r["p"] < 0.05 for r in cl), len(cl), 0.05, alternative="greater").pvalue),
                 "nominal_by_class": {k: f"{nom[k]}/{tot[k]}" for k in ("MGE interneuron", "Medium spiny neuron", "Thalamic excitatory", "Splatter", "Eccentric medium spiny neuron", "Deep-layer intratelencephalic", "Amygdala excitatory")},
                 "unlabelled_clusters": sum(v[0] == "Unlabelled" for v in lab.values()),
                 "classes_of_sig": dict(Counter(lab[r["var"]][0] for r in sig))}
clc = gsa(P / "mdd2025_siletti_cluster.gsa.out.txt")
pc = {r["var"]: r for r in clc}
common = [r for r in cl if r["var"] in pc]
R["clusters_covar"] = {"n": len(clc), "n_q05": sum(r["q"] < 0.05 for r in clc), "min_q": min(r["q"] for r in clc),
                       "spearman_logp_top10_vs_covar": float(stats.spearmanr([-np.log10(r["p"]) for r in common], [-np.log10(pc[r["var"]]["p"]) for r in common])[0]),
                       "sig18_nominal_in_covar": sum(pc[r["var"]]["p"] < 0.05 for r in sig if r["var"] in pc)}
# regional
reg = gsa(P / "mdd2025_ahba_dk.gsa.out.txt")
R["regional"] = {"n": len(reg), "n_q05": sum(r["q"] < 0.05 for r in reg), "n_p05": sum(r["p"] < 0.05 for r in reg),
                 "p05_list": sorted([(r["var"], r["beta"], r["p"], r["q"]) for r in reg if r["p"] < 0.05], key=lambda t: t[2])}
# maps
mp = list(csv.DictReader(open(P / "09_regional_vs_maps.csv", encoding="utf-8-sig")))
pet = [float(m["rho"]) for m in mp if m["map"].startswith("PET")]
R["maps"] = {"n_maps": len(mp), "n_pet": len(pet), "pet_rho_range": [min(pet), max(pet)], "min_q": min(float(m["q_spin"]) for m in mp)}
# stress sets: beta CI and minimum detectable effect (80% power, one-sided alpha 0.05)
st = gsa(P / "mdd2025_stress_sets.gsa.out.txt")
z = stats.norm.ppf(0.95) + stats.norm.ppf(0.80)
for r in st:
    r["ci95"] = [r["beta"] - 1.96 * r["se"], r["beta"] + 1.96 * r["se"]]; r["mde80"] = z * r["se"]
R["stress"] = st
R["cluster_beta_se_typical"] = {"median_beta_sig": float(np.median([r["beta"] for r in sig])), "median_se_all": float(np.median([r["se"] for r in cl]))}
# S-LDSC
sl = list(csv.DictReader(open(P / "sldsc" / "09_sldsc_results_fdr.csv")))
cts = [r for r in sl if not r["Name"].startswith("DK_")]; rg = [r for r in sl if r["Name"].startswith("DK_")]
for fam in (cts, rg):
    q = fdr([float(r["Coefficient_P_value"]) for r in fam])
    for r, qq in zip(fam, q): r["q_re"] = float(qq)
R["sldsc"] = {"n_cts": len(cts), "n_regions": len(rg), "min_q_cts": min(float(r["q"]) for r in cts), "min_q_reg": min(float(r["q"]) for r in rg),
              "min_q_cts_recomputed": min(r["q_re"] for r in cts), "min_q_reg_recomputed": min(r["q_re"] for r in rg),
              "nominal_cts": [(r["Name"], float(r["Coefficient_P_value"])) for r in cts if float(r["Coefficient_P_value"]) < 0.05],
              "nominal_reg": [(r["Name"], float(r["Coefficient_P_value"])) for r in rg if float(r["Coefficient_P_value"]) < 0.05]}
# liability-scale h2 (Neff-based sumstats -> sample prevalence 0.5), for population prevalence K = 0.10, 0.15, 0.20
h2, se = 0.0458, 0.0016
liab = {}
for K in (0.10, 0.15, 0.20):
    zz = stats.norm.pdf(stats.norm.ppf(1 - K)); f = K ** 2 * (1 - K) ** 2 / (0.25 * zz ** 2)
    liab[str(K)] = [h2 * f, se * f]
R["h2_liability_P0.5"] = liab
(OUT / "01_auditoria.json").write_text(json.dumps(R, indent=1, default=float), encoding="utf-8")
print(json.dumps(R, indent=1, default=float)[:6000])
