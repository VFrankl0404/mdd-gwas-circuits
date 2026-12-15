"""Summarise the selection-bias calibration: S-LDSC on 45 clusters NOT selected by MAGMA (30 neuronal, 15 non-neuronal), compared with the
18 MAGMA-selected clusters (same gene-set definition, same control). Outputs: calibracion_resultados.csv, calibracion_resumen.json"""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, fisher_exact
from statsmodels.stats.multitest import multipletests
AQ = Path(__file__).parent
ORIG = Path(_os.path.join(REPO_DIR, "analisis_extra/datos_entrada_copia"))
r = pd.read_csv(AQ / "mdd_calibracion_cts.cell_type_results.txt", sep="\t").merge(pd.read_csv(AQ / "sets_manifest.csv"), left_on="Name", right_on="annotation")
lab = pd.read_csv(ORIG / "siletti_cluster_labels.tsv", sep="\t").set_index("cluster")
r["class"] = lab.loc[r.cluster, "supercluster"].values
r["coef_z"] = r.Coefficient / r.Coefficient_std_error
r["q_45"] = multipletests(r.Coefficient_P_value, method="fdr_bh")[1]
sel = pd.read_csv(AQ.parent / "sldsc_clusters" / "sldsc_clusters_resultados.csv"); sel = sel[sel.family == "raw"]
# common FDR over the 63 annotations (18 selected + 45 non-selected) so rates are comparable
p_all = np.r_[sel.Coefficient_P_value.values, r.Coefficient_P_value.values]; q_all = multipletests(p_all, method="fdr_bh")[1]
sel_q, r["q_63"] = q_all[:len(sel)], q_all[len(sel):]
out = {"selected_18": {"n_q05_63": int((sel_q < 0.05).sum()), "n_nominal": int((sel.Coefficient_P_value < 0.05).sum()), "median_z": float(sel.coef_z.median())}}
for fam in ("neuronal", "non_neuronal"):
    t = r[r.family == fam]
    out[fam] = {"n": int(len(t)), "n_q05_63": int((t.q_63 < 0.05).sum()), "n_q05_own": int((t.q_45 < 0.05).sum()),
                "n_nominal": int((t.Coefficient_P_value < 0.05).sum()), "median_z": float(t.coef_z.median()), "n_positive": int((t.Coefficient > 0).sum()),
                "best": t.sort_values("Coefficient_P_value").head(5)[["cluster", "class", "Coefficient_P_value"]].values.tolist()}
neu = r[r.family == "neuronal"]
out["selected_vs_neuronal_z_mwu_p"] = float(mannwhitneyu(sel.coef_z, neu.coef_z, alternative="greater").pvalue)
out["selected_vs_neuronal_nominal_fisher_p"] = float(fisher_exact([[out["selected_18"]["n_nominal"], 18 - out["selected_18"]["n_nominal"]],
                                                                    [out["neuronal"]["n_nominal"], 30 - out["neuronal"]["n_nominal"]]], alternative="greater")[1])
r[["family", "cluster", "class", "n_genes", "Coefficient", "Coefficient_std_error", "coef_z", "Coefficient_P_value", "q_45", "q_63"]].to_csv(AQ / "calibracion_resultados.csv", index=False)
json.dump(out, open(AQ / "calibracion_resumen.json", "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
