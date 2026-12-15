"""Fase 3 (15-dic-2026): comparaciones adicionales de la calibración pedidas por la revisión estadística.
(1) seleccionados (18) vs no seleccionados neuronales de las MISMAS clases (Mann-Whitney unilateral sobre Z);
(2) Fisher unilateral 7/18 vs 6/30 (FDR sobre 63); (3) cuántos no seleccionados (primaria) son significativos con CPM;
(4) permutación estratificada por clase: etiqueta seleccionado/no seleccionado permutada dentro de clase (10 000, semilla 20261215)."""
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, fisher_exact
X = Path(__file__).parents[1]
c = pd.read_csv(X / "sldsc_calibracion" / "calibracion_resultados.csv")
s = pd.read_csv(X / "sldsc_clusters" / "sldsc_clusters_resultados.csv")
sel = s[s.family == "raw"]; cpm = s[s.family == "cpm"]; neu = c[c.family == "neuronal"]
m = neu[neu["class"].isin(set(sel["class"]))]
mw = mannwhitneyu(sel.coef_z, m.coef_z, alternative="greater")
cal = json.load(open(X / "sldsc_calibracion" / "calibracion_resumen.json"))
a, b = cal["selected_18"]["n_q05_63"], cal["neuronal"]["n_q05_63"]
fz = fisher_exact([[a, 18 - a], [b, 30 - b]], alternative="greater")
# stratified permutation within the classes shared by both groups
d = pd.concat([sel.assign(g=1)[["class", "coef_z", "g"]], m.assign(g=0)[["class", "coef_z", "g"]]])
d = d[d["class"].isin(set(m["class"]))]
obs = d[d.g == 1].coef_z.mean() - d[d.g == 0].coef_z.mean()
rng = np.random.default_rng(20261215); cnt = 0; N = 10000
for _ in range(N):
    g = d.groupby("class")["g"].transform(lambda v: rng.permutation(v.values))
    cnt += (d.coef_z[g == 1].mean() - d.coef_z[g == 0].mean()) >= obs
out = {"n_matched_nonselected": int(len(m)), "n_selected_in_shared_classes": int((d.g == 1).sum()),
       "matched_classes": sorted(set(m["class"])),
       "median_z_selected": float(sel.coef_z.median()), "median_z_matched": float(m.coef_z.median()),
       "mwu_selected_vs_matched_p": float(mw.pvalue),
       "fisher_q05_63_selected_vs_neuronal_p": float(fz.pvalue),
       "stratified_perm_mean_diff": float(obs), "stratified_perm_p": float((cnt + 1) / (N + 1)),
       "nonselected_neuronal_significant_with_cpm": sorted(set(neu.cluster) & set(cpm.cluster)),
       "n_nonselected_beating_16_of_18": int(sum(((sel.coef_z.values < z).sum() >= 16) for z in neu.coef_z))}
json.dump(out, open(X / "sldsc_calibracion" / "calibracion_por_clase.json", "w"), indent=1)
print(json.dumps(out, indent=1))
