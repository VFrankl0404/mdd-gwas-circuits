"""Figure 3 (final): (a) MAGMA enrichment across 461 clusters (primary specification), coloured only for the seven classes that contain
significant clusters (Okabe-Ito palette), others grey; (b) cluster-level S-LDSC vs MAGMA for the 18 primary and 51 CPM clusters."""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
AQ = Path(__file__).parent; OUT = AQ.parents[1] / "figuras"
S = Path(_os.path.join(DATA_DIR, "resultados/09_codigo/salidas"))
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8, "pdf.fonttype": 42})
cl = pd.read_csv(S / "09_cluster_top10.csv", encoding="utf-8-sig")
cl["supercluster"] = cl["supercluster"].fillna("Unlabelled")
glia = {"Astrocyte", "Bergmann glia", "Committed oligodendrocyte precursor", "Ependymal", "Fibroblast", "Microglia", "Oligodendrocyte", "Oligodendrocyte precursor", "Vascular"}
cl["glia"] = cl.supercluster.isin(glia)
cl = cl.sort_values(["glia", "supercluster", "variable"], key=lambda s: s if s.name != "variable" else s.str[1:].astype(int)).reset_index(drop=True)
OK = ["#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7", "#F0E442"]
sigcls = ["MGE interneuron", "Medium spiny neuron", "Eccentric medium spiny neuron", "Deep-layer intratelencephalic", "Thalamic excitatory",
          "Amygdala excitatory", "Splatter"]
col = {c: OK[i] for i, c in enumerate(sigcls)}
fig = plt.figure(figsize=(7.09, 5.6))
ax = fig.add_axes([0.08, 0.56, 0.62, 0.40])
x = np.arange(len(cl)); y = -np.log10(cl.p.values); sig = cl.q.values < 0.05
c = [col.get(s, "#BBBBBB" if not g else "#777777") for s, g in zip(cl.supercluster, cl.glia)]
ax.scatter(x[~sig], y[~sig], s=5, c=[c[i] for i in np.where(~sig)[0]], linewidths=0)
ax.scatter(x[sig], y[sig], s=20, c=[c[i] for i in np.where(sig)[0]], edgecolors="black", linewidths=0.6, zorder=3)
p_sig = cl.p[sig].max(); p_ns = cl.p[~sig].min()
ax.axhline(-np.log10(np.sqrt(p_sig * p_ns)), color="black", ls=":", lw=0.8)
ax.axhline(-np.log10(0.05 / len(cl)), color="grey", ls="--", lw=0.8)
ax.text(len(cl) - 3, -np.log10(np.sqrt(p_sig * p_ns)) + 0.04, "FDR q = 0.05", va="bottom", ha="right", fontsize=6)
ax.text(len(cl) - 3, -np.log10(0.05 / len(cl)) + 0.04, "Bonferroni", va="bottom", ha="right", fontsize=6, color="grey")
gi = np.where(cl.glia.values)[0]
ax.axvspan(gi.min() - 0.5, gi.max() + 0.5, color="#f2f2f2", zorder=0); ax.text((gi.min() + gi.max()) / 2, ax.get_ylim()[1] * 0.97, "non-neuronal", ha="center", fontsize=6, va="top")
ax.set_xticks([]); ax.set_xlabel("461 clusters, grouped by cell class (neuronal, then non-neuronal)"); ax.set_ylabel("MAGMA −log10 P (primary)")
ax.set_xlim(-5, len(cl) + 5); ax.spines[["top", "right"]].set_visible(False)
ax.text(-0.09, 1.03, "a", transform=ax.transAxes, fontsize=10, fontweight="bold")
lab = lambda s: "Diverse subcortical" if s == "Splatter" else s
h = [plt.Line2D([], [], marker="o", ls="", color=col[s], markeredgecolor="black", markersize=5, label=lab(s)) for s in sigcls]
h += [plt.Line2D([], [], marker="o", ls="", color="#BBBBBB", markersize=4, label="Other neuronal classes"),
      plt.Line2D([], [], marker="o", ls="", color="#777777", markersize=4, label="Non-neuronal classes")]
fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.73, 0.96), frameon=False, fontsize=6.5, title="Cell class (outlined: q < 0.05)", title_fontsize=6.5)
# (b)
r = pd.read_csv(AQ.parent / "sldsc_clusters" / "sldsc_clusters_resultados.csv")
axb = fig.add_axes([0.08, 0.08, 0.40, 0.36])
for fam, mk, lb in (("raw", "o", "18 primary-specification clusters"), ("cpm", "^", "51 CPM-specification clusters")):
    t = r[r.family == fam]
    axb.scatter(-np.log10(t.magma_p), -np.log10(t.Coefficient_P_value), s=16 if fam == "raw" else 12, marker=mk,
                c=[col.get(s, "#BBBBBB") for s in t["class"]], edgecolors="black" if fam == "raw" else "none", linewidths=0.5, alpha=0.9)
    axb.scatter([], [], s=16 if fam == "raw" else 12, marker=mk, c="#999999", edgecolors="black" if fam == "raw" else "none", linewidths=0.5, label=lb)
axb.axhline(-np.log10(0.05), color="grey", ls=":", lw=0.7); axb.text(axb.get_xlim()[1], -np.log10(0.05), "P = 0.05", ha="right", va="bottom", fontsize=6, color="grey")
axb.set_xlabel("MAGMA −log10 P (specification of selection)"); axb.set_ylabel("S-LDSC −log10 P (coefficient)")
axb.legend(frameon=True, framealpha=0.9, edgecolor="none", fontsize=6, loc="upper right"); axb.spines[["top", "right"]].set_visible(False)
axb.text(-0.17, 1.03, "b", transform=axb.transAxes, fontsize=10, fontweight="bold")
# (c) coefficient z with 95% CI for the 18 primary clusters
axc = fig.add_axes([0.60, 0.08, 0.37, 0.36])
t = r[r.family == "raw"].sort_values("magma_p", ascending=False).reset_index(drop=True)
z = t.coef_z.values
axc.errorbar(z, np.arange(len(t)), xerr=1.96, fmt="none", ecolor="#999999", elinewidth=0.7)
axc.scatter(z, np.arange(len(t)), c=[col.get(s, "#BBBBBB") for s in t["class"]], s=16, edgecolors="black", linewidths=0.5, zorder=3)
axc.axvline(0, color="black", lw=0.6); axc.set_yticks(np.arange(len(t))); axc.set_yticklabels(t.cluster, fontsize=6)
axc.set_xlabel("S-LDSC coefficient Z (bars, Z ± 1.96)"); axc.spines[["top", "right"]].set_visible(False)
axc.text(-0.2, 1.03, "c", transform=axc.transAxes, fontsize=10, fontweight="bold")
import io
from PIL import Image
fig.savefig(OUT / "Figure3.pdf")
fig.savefig(OUT / "Figure3.png", dpi=300)
_b = io.BytesIO(); fig.savefig(_b, format="png", dpi=600); _b.seek(0)
Image.open(_b).convert("RGB").save(OUT / "Figure3.tiff", compression="tiff_lzw", dpi=(600, 600))  # RGB, no alpha channel
print("ok")
