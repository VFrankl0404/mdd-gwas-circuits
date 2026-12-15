"""Summarise cluster-level S-LDSC: FDR within each family (18 primary-specification clusters; 51 CPM clusters), joined with MAGMA results.
Outputs: sldsc_clusters_resultados.csv, sldsc_clusters_resumen.json"""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests
AQ = Path(__file__).parent
ORIG = Path(_os.path.join(REPO_DIR, "analisis_extra/datos_entrada_copia"))
REV = Path(_os.path.join(DATA_DIR, "revision_profunda_2026-11-17/09/estadistica/salidas"))
r = pd.read_csv(AQ / "mdd_clusters_cts.cell_type_results.txt", sep="\t")
man = pd.read_csv(AQ / "sets_manifest.csv")
r = r.merge(man, left_on="Name", right_on="annotation")
rob = pd.read_csv(REV / "TableS_robustez_clusters.csv", encoding="utf-8-sig").set_index("cluster")
lab = pd.read_csv(ORIG / "siletti_cluster_labels.tsv", sep="\t").set_index("cluster")
out = {}
filas = []
for fam, mp, mq in (("raw", "top10_p", "top10_q"), ("cpm", "cl_cpm10_p", "cl_cpm10_q")):
    t = r[r.family == fam].copy()
    t["q_family"] = multipletests(t["Coefficient_P_value"], method="fdr_bh")[1]
    t["bonf"] = np.minimum(t["Coefficient_P_value"] * len(t), 1)
    t["class"] = lab.loc[t.cluster, "supercluster"].values; t["nuclei"] = lab.loc[t.cluster, "ncells"].values
    t["magma_p"] = rob.loc[t.cluster, mp].values; t["magma_q"] = rob.loc[t.cluster, mq].values
    t["coef_z"] = t["Coefficient"] / t["Coefficient_std_error"]
    rho = spearmanr(-np.log10(t["magma_p"]), -np.log10(t["Coefficient_P_value"]))[0]
    out[fam] = {"n": int(len(t)), "n_q05": int((t.q_family < 0.05).sum()), "n_nominal": int((t.Coefficient_P_value < 0.05).sum()),
                "min_p": float(t.Coefficient_P_value.min()), "min_q": float(t.q_family.min()),
                "best": t.sort_values("Coefficient_P_value").head(6)[["cluster", "class", "Coefficient_P_value", "q_family"]].values.tolist(),
                "nominal": t[t.Coefficient_P_value < 0.05].sort_values("Coefficient_P_value")[["cluster", "class", "Coefficient_P_value", "q_family"]].values.tolist(),
                "rho_magma_sldsc": float(rho), "n_positive_coef": int((t.Coefficient > 0).sum())}
    filas.append(t)
T = pd.concat(filas)
T["q_all69"] = multipletests(T["Coefficient_P_value"], method="fdr_bh")[1]
out["all69_min_q"] = float(T.q_all69.min())
T[["family", "cluster", "class", "nuclei", "n_genes", "Coefficient", "Coefficient_std_error", "coef_z", "Coefficient_P_value", "q_family", "bonf", "q_all69", "magma_p", "magma_q"]] \
    .to_csv(AQ / "sldsc_clusters_resultados.csv", index=False)
json.dump(out, open(AQ / "sldsc_clusters_resumen.json", "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
