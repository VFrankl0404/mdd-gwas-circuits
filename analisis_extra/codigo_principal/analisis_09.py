"""Project 09 — Where do depression risk genes act? Parses the MAGMA outputs and runs the spatial analyses.
Reproduces tables and figures of 09_extended_results.docx."""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))

import csv
import json
import sys
from pathlib import Path

import numpy as np
import openpyxl

AQUI = Path(__file__).parent
sys.path.insert(0, _os.path.join(REPO_DIR, "analisis_extra/comun"))
import analisis as A  # noqa: E402

FIG = AQUI.parent / "09_figuras"; FIG.mkdir(exist_ok=True)
S = AQUI / "salidas"
G = A.RAIZ / "datos_proyectos" / "09_gwas"


def leer_gsa(nombre):
    filas = []
    lineas = [l for l in open(S / nombre) if not l.startswith("#")]
    cab = lineas[0].split()
    for l in lineas[1:]:
        c = l.split()
        if len(c) < 7 or c[6] == "NA":
            continue
        d = dict(zip(cab, c))
        filas.append({"variable": d.get("FULL_NAME", d["VARIABLE"]), "n_genes": int(d["NGENES"]), "beta": float(d["BETA"]), "se": float(d["SE"]), "p": float(d["P"])})
    for f, q in zip(filas, A.fdr([f["p"] for f in filas])):
        f["q"] = float(q)
    return filas


def main():
    perms = A.permutaciones_spin()
    id2sym = {}
    for l in open(G / "magma" / "NCBI37.3.gene.loc"):
        c = l.split(); id2sym[c[0]] = c[5]
    genes = []
    for l in list(open(S / "mdd2025_genes.genes.out.txt"))[1:]:
        c = l.split()
        genes.append({"entrez": c[0], "symbol": id2sym.get(c[0], c[0]), "chr": c[1], "start": int(c[2]), "stop": int(c[3]), "nsnps": int(c[4]),
                      "z": float(c[7]), "p": float(c[8])})
    bonf = 0.05 / len(genes)
    sig = sorted([g for g in genes if g["p"] < bonf], key=lambda g: g["p"])
    # replication against the published fastBAT gene test (Adams et al. 2025 online results)
    ws = openpyxl.load_workbook(G / "Online_Results_fastBAT.xlsx", read_only=True)["fastBAT Results"]
    fb = {r[0]: (r[8], r[9]) for r in ws.iter_rows(min_row=2, values_only=True) if r[0]}
    comunes = [g for g in genes if g["symbol"] in fb and fb[g["symbol"]][0]]
    rho_rep = A.spearman(np.array([-np.log10(g["p"]) for g in comunes]), np.array([-np.log10(max(float(fb[g["symbol"]][0]), 1e-300)) for g in comunes]))[0]
    fb_sig = {s for s, (p, b) in fb.items() if b == "YES"}
    ours = {g["symbol"] for g in sig}
    rep = {"n_common": len(comunes), "rho_minuslog10p": rho_rep, "fastbat_bonferroni": len(fb_sig), "ours_bonferroni": len(ours),
           "overlap": len(ours & fb_sig), "ours_in_fastbat_pct": 100 * len(ours & fb_sig) / max(1, len(ours))}
    # regional gene-property analysis (MAGMA, AHBA Desikan-Killiany, conditioned on average expression)
    reg = leer_gsa("mdd2025_ahba_dk.gsa.out.txt")
    nombre = {r.replace("_", ""): r for r in A.REGIONES}
    beta = np.array([next(f["beta"] for f in reg if nombre.get(f["variable"]) == r) for r in A.REGIONES])
    logp = np.array([-np.log10(next(f["p"] for f in reg if nombre.get(f["variable"]) == r)) for r in A.REGIONES])
    E, PET, EST = A.enigma(), A.pet(), A.estado()
    H = {k: A.vector(v) for k, v in A.tabla(AQUI.parent / "11_codigo" / "salidas" / "11_hierarchy_dk.csv").items()}
    SA = A.vector(A.tabla(AQUI.parent / "10_codigo" / "salidas" / "10_saaxis_dk.csv")["SA_AXIS"])
    if A.spearman(SA, H["MYELIN"])[0] > 0:
        SA = -SA
    if A.spearman(H["GRADIENT1"], H["MYELIN"])[0] > 0:
        H["GRADIENT1"] = -H["GRADIENT1"]
    mapas = {"ENIGMA MDD adults (thickness)": E["MDD_GROSOR"], "ENIGMA MDD adolescents (thickness)": E["MDDADOL_GROSOR"],
             "ENIGMA MDD recurrent (thickness)": E["MDDREC_GROSOR"], "ENIGMA MDD adults (surface area)": E["MDD_AREA"],
             "Sensorimotor-association axis": SA, "Principal functional gradient": H["GRADIENT1"], "T1w/T2w myelin": H["MYELIN"],
             **{f"PET {k}": v for k, v in PET.items()}}
    corr = []
    for k, v in mapas.items():
        r, p, _ = A.p_spin(beta, v, perms)
        corr.append({"map": k, "rho": r, "p_spin": p, "p_smash": A.p_smash(beta, v) if k.startswith("ENIGMA") else None})
    for t, q in zip(corr, A.fdr([t["p_spin"] for t in corr])):
        t["q_spin"] = float(q)
    # complementary approach: mean regional expression of the Bonferroni genes, with expression-matched gene-set null
    gs, M, _, _ = A.ahba()
    conj = [g["symbol"] for g in sig if g["symbol"] in gs]
    idx = [gs.index(s) for s in conj]
    riesgo = ((M[:, idx] - M[:, idx].mean(0)) / M[:, idx].std(0)).mean(1)
    r_e, p_e, _ = A.p_spin(riesgo, E["MDD_GROSOR"], perms)
    obs, p_set, ng, _ = A.nulo_conjunto_genes(E["MDD_GROSOR"], M, gs, conj)
    comp = {"n_genes": len(conj), "rho_vs_mdd": r_e, "p_spin": p_e, "p_smash": A.p_smash(riesgo, E["MDD_GROSOR"]),
            "geneset_mean_rho": obs, "geneset_p": p_set, "rho_with_magma_map": A.spearman(riesgo, beta)[0]}
    # stress sets and cell types
    estres = leer_gsa("mdd2025_stress_sets.gsa.out.txt")
    sc_top = leer_gsa("mdd2025_siletti_supercluster_top10.gsa.out.txt")
    sc_cov = leer_gsa("mdd2025_siletti_supercluster.gsa.out.txt")
    cl_top = leer_gsa("mdd2025_siletti_cluster_top10.gsa.out.txt")
    etq = {l.split("\t")[0]: (l.split("\t")[1], int(l.split("\t")[2])) for l in list(open(S / "siletti_cluster_labels.tsv", encoding="utf-8"))[1:]}
    for f in cl_top:
        f["supercluster"], f["ncells"] = etq.get(f["variable"], ("?", 0))
    cl_top.sort(key=lambda f: f["p"])
    sc_cl = {}
    for f in cl_top:
        sc_cl.setdefault(f["supercluster"], []).append(f["q"])
    res = {"n_genes_tested": len(genes), "bonferroni_threshold": bonf, "n_bonferroni": len(sig), "top_genes": sig[:40], "replication": rep,
           "regional": reg, "regional_vs_maps": corr, "risk_gene_expression": comp, "stress_sets": estres, "supercluster_top10": sc_top,
           "supercluster_covar": sc_cov, "cluster_top10": cl_top[:40], "n_clusters_q05": int(sum(f["q"] < 0.05 for f in cl_top)),
           "clusters_q05_by_supercluster": {k: int(sum(q < 0.05 for q in v)) for k, v in sc_cl.items() if any(q < 0.05 for q in v)},
           "n_regions_p05": int(sum(f["p"] < 0.05 for f in reg)), "n_regions_q05": int(sum(f["q"] < 0.05 for f in reg))}
    (S / "09_results.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    for nombre_f, filas in (("09_bonferroni_genes.csv", sig), ("09_regional_magma.csv", reg), ("09_regional_vs_maps.csv", corr),
                            ("09_cluster_top10.csv", cl_top), ("09_supercluster_top10.csv", sc_top)):
        with open(S / nombre_f, "w", newline="", encoding="utf-8-sig") as fh:
            w = csv.DictWriter(fh, fieldnames=list(filas[0])); w.writeheader(); w.writerows(filas)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    A.figura_cortex(logp, "MAGMA regional gene-property analysis (−log10 p)", FIG / "fig1_regional_magma", cmap="viridis", vlim=float(max(4, logp.max())))
    o = sorted(sc_top, key=lambda f: f["p"])
    fig, ax = plt.subplots(figsize=(6, 7))
    ax.barh([f["variable"].replace("_", " ") for f in o][::-1], [-np.log10(f["p"]) for f in o][::-1],
            color=["#b2182b" if f["q"] < 0.05 else "#9aa6b2" for f in o][::-1])
    ax.axvline(-np.log10(0.05 / len(o)), color="grey", ls="--", lw=0.8, label="Bonferroni")
    ax.set_xlabel("−log10 p (MAGMA, top-10% specific genes)"); ax.tick_params(axis="y", labelsize=7); ax.legend(fontsize=7)
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(FIG / "fig2_superclusters.png", dpi=300, bbox_inches="tight"); fig.savefig(FIG / "fig2_superclusters.svg", bbox_inches="tight"); plt.close(fig)
    fig, ax = plt.subplots(figsize=(7, 3.2))
    xs = [-np.log10(f["p"]) for f in sorted(cl_top, key=lambda f: (f["supercluster"], f["variable"]))]
    labs = [f["supercluster"] for f in sorted(cl_top, key=lambda f: (f["supercluster"], f["variable"]))]
    uniq = sorted(set(labs)); colores = plt.cm.tab20(np.linspace(0, 1, len(uniq)))
    ax.scatter(range(len(xs)), xs, s=6, c=[colores[uniq.index(l)] for l in labs])
    umbral_q = max([-np.log10(f["p"]) for f in cl_top if f["q"] >= 0.05] or [0])
    ax.axhline(-np.log10(0.05 / len(cl_top)), color="grey", ls="--", lw=0.8)
    ax.set_xlabel("Siletti clusters (ordered by supercluster)"); ax.set_ylabel("−log10 p"); ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(FIG / "fig3_clusters.png", dpi=300, bbox_inches="tight"); fig.savefig(FIG / "fig3_clusters.svg", bbox_inches="tight"); plt.close(fig)
    m = next(t for t in corr if t["map"] == "ENIGMA MDD adults (thickness)")
    A.figura_dispersion(beta, E["MDD_GROSOR"], "MAGMA regional β (risk-gene expression)", "Cohen's d (thickness, adult MDD)",
                        "Genetic risk expression vs. cortical thinning", FIG / "fig4_magma_vs_enigma", f"ρ = {m['rho']:.2f}; p_spin = {m['p_spin']:.4f}")
    print(len(genes), len(sig), rep)
    print("regions p<.05", res["n_regions_p05"], "q<.05", res["n_regions_q05"])
    for t in sorted(corr, key=lambda t: t["p_spin"])[:10]:
        print(t["map"], round(t["rho"], 3), t["p_spin"], round(t["q_spin"], 3), t["p_smash"])
    print(comp); print([(f["variable"], round(f["p"], 4), round(f["q"], 3)) for f in estres])
    print("superclusters q<.05:", [(f["variable"], f["p"], round(f["q"], 3)) for f in sc_top if f["q"] < 0.05])
    print("clusters q<.05:", res["n_clusters_q05"], res["clusters_q05_by_supercluster"])
    print([(f["variable"], f["supercluster"], f["p"], round(f["q"], 4)) for f in cl_top[:12]])
    print([(g["symbol"], g["p"]) for g in sig[:15]])


if __name__ == "__main__":
    main()
