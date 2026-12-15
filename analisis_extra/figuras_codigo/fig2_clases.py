"""Figure 2 (final): 30 cell classes, MAGMA (top-10% specificity, primary and CPM) vs S-LDSC, as paired dot plot.
Colour-blind-safe Okabe-Ito colours; sized for a double column (180 mm)."""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))
import os
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
OUT = Path(__file__).parents[2] / "figuras"
E = Path(_os.path.join(DATA_DIR, "revision_profunda_2026-11-17/09/estadistica/salidas"))
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8, "pdf.fonttype": 42})
m = pd.read_csv(E / "TableS_magma_vs_sldsc.csv"); m = m[m.family == "supercluster"].set_index("set")
r = pd.read_csv(E / "TableS_robustez_superclusters.csv").set_index("supercluster")
from statsmodels.stats.multitest import multipletests
m["sldsc_q"] = multipletests(m.sldsc_p, method="fdr_bh")[1]
m["cpm_p"] = r.loc[m.index, "sc_cpm10_p"]; m["cpm_q"] = r.loc[m.index, "sc_cpm10_q"]; m["magma_q"] = r.loc[m.index, "top10_q"]
nice = lambda s: s.replace("_", " ").replace("Deep layer", "Deep-layer").replace("Upper layer", "Upper-layer").replace("LAMP5 LHX6", "LAMP5–LHX6") \
    .replace("Hippocampal CA1 3", "Hippocampal CA1–3").replace("Midbrain derived", "Midbrain-derived").replace("near projecting", "near-projecting") \
    .replace("Splatter", "Diverse subcortical")
m = m.sort_values("magma_p", ascending=False)
y = np.arange(len(m))
fig, ax = plt.subplots(figsize=(7.09, 5.2))
C = {"p": "#0072B2", "c": "#E69F00", "s": "#009E73"}
for col, qcol, key, lab, mk, dy in (("magma_p", "magma_q", "p", "MAGMA, primary specificity", "o", 0.22), ("cpm_p", "cpm_q", "c", "MAGMA, CPM-scaled specificity", "s", 0.0),
                                    ("sldsc_p", "sldsc_q", "s", "S-LDSC (100-kb annotation)", "D", -0.22)):
    v = -np.log10(m[col].values); sig = m[qcol].values < 0.05
    ax.scatter(v[~sig], y[~sig] + dy, s=14, marker=mk, facecolor="white", edgecolor=C[key], linewidth=0.9, label=lab)
    ax.scatter(v[sig], y[sig] + dy, s=16, marker=mk, color=C[key], edgecolor="black", linewidth=0.5)
for yy in y:
    ax.axhline(yy, color="#eeeeee", lw=0.5, zorder=0)
ax.axvline(-np.log10(0.05), color="grey", ls=":", lw=0.7); ax.text(-np.log10(0.05), len(m) - 0.2, " P = 0.05", fontsize=6, color="grey", va="bottom")
ax.axvline(-np.log10(0.05 / 30), color="grey", ls="--", lw=0.7); ax.text(-np.log10(0.05 / 30), len(m) - 0.2, " Bonferroni (30)", fontsize=6, color="grey", va="bottom")
ax.set_yticks(y); ax.set_yticklabels([nice(s) for s in m.index]); ax.set_ylim(-0.7, len(m) + 0.6)
ax.set_xlabel("−log10 one-sided P")
ax.scatter([], [], s=16, marker="o", color="grey", edgecolor="black", linewidth=0.5, label="Filled: q < 0.05 within method")
ax.legend(frameon=True, facecolor="white", edgecolor="#cccccc", framealpha=1, loc="lower right", fontsize=6.5)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
import io
from PIL import Image
fig.savefig(OUT / "Figure2.pdf")
fig.savefig(OUT / "Figure2.png", dpi=300)
_b = io.BytesIO(); fig.savefig(_b, format="png", dpi=600); _b.seek(0)
Image.open(_b).convert("RGB").save(OUT / "Figure2.tiff", compression="tiff_lzw", dpi=(600, 600))  # RGB, no alpha channel
print(m[["magma_p", "magma_q", "cpm_p", "cpm_q", "sldsc_p", "sldsc_q"]].sort_values("sldsc_p").head(8).round(4).to_string())
