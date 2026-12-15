"""Figure 1 (final): (a) regional MAGMA gene-property map (-log10 p; regenerated surface panels reused from the archived figure, viridis,
colour-blind safe), (b) regional beta vs adult MDD cortical-thickness effect sizes, (c) regional beta vs a marker-based neuronal index."""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))
import sys
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
import numpy as np, pandas as pd
sys.path.insert(0, _os.path.join(REPO_DIR, "analisis_extra/comun"))
import analisis as A
import json
AQ = Path(__file__).parent; OUT = AQ.parents[1] / "figuras"
ORIG = AQ.parents[1] / "_origen" / "figuras" / "Figure1.png"
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8, "pdf.fonttype": 42})
neu = pd.read_csv(AQ.parent / "control_neuronal" / "indice_neuronal_dk.csv")
res = json.load(open(AQ.parent / "control_neuronal" / "control_neuronal_resultados.json"))
reg = pd.read_csv(_os.path.join(DATA_DIR, "resultados/09_codigo/salidas/09_regional_magma.csv"), encoding="utf-8-sig").set_index("variable")
beta = reg.loc[[r.replace("_", "") for r in A.REGIONES], "beta"].values; q = reg.loc[[r.replace("_", "") for r in A.REGIONES], "q"].values
E = A.enigma()["MDD_GROSOR"]
maps = pd.read_csv(_os.path.join(DATA_DIR, "resultados/09_codigo/salidas/09_regional_vs_maps.csv"), encoding="utf-8-sig").set_index("map")
mm = maps.loc["ENIGMA MDD adults (thickness)"]
fig = plt.figure(figsize=(7.09, 4.6))
axa = fig.add_axes([0.0, 0.50, 1.0, 0.48]); axa.imshow(mpimg.imread(ORIG)); axa.axis("off")
axa.text(0.0, 0.98, "a", transform=axa.transAxes, fontsize=10, fontweight="bold", va="top")
axb = fig.add_axes([0.12, 0.09, 0.35, 0.33]); axc = fig.add_axes([0.62, 0.09, 0.35, 0.33])
sig = q < 0.05
for ax, y, yl, txt, let in ((axb, E, "Cohen's d, cortical thickness\n(adult MDD vs controls)",
                             f"ρ = {mm['rho']:.2f}; spin P = {mm['p_spin']:.3f}; variogram P = 0.674", "b"),
                            (axc, neu["neuronal_index"].values, "Neuronal marker index (z)",
                             f"ρ = {res['beta_vs_neuronal_index']['rho']:.2f}; spin P = {res['beta_vs_neuronal_index']['p_spin']:.2f}; variogram P = {res['beta_vs_neuronal_index']['p_variogram']:.2f}", "c")):
    ok = np.isfinite(y)
    ax.scatter(beta[ok & ~sig], y[ok & ~sig], s=14, c="#0072B2", edgecolor="white", linewidth=0.5, label="q ≥ 0.05")
    ax.scatter(beta[ok & sig], y[ok & sig], s=18, c="#D55E00", edgecolor="black", linewidth=0.5, label="q < 0.05 (posterior regions)")
    ax.set_xlabel("Regional MAGMA β (relative expression of risk genes)"); ax.set_ylabel(yl)
    ax.set_title(txt.replace("-", "−"), fontsize=6.5, loc="left")
    ax.text(-0.30, 1.08, let, transform=ax.transAxes, fontsize=10, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
axc.legend(frameon=False, fontsize=6, loc="lower right")
import io
from PIL import Image
fig.savefig(OUT / "Figure1.pdf")
fig.savefig(OUT / "Figure1.png", dpi=300)
_b = io.BytesIO(); fig.savefig(_b, format="png", dpi=600); _b.seek(0)
Image.open(_b).convert("RGB").save(OUT / "Figure1.tiff", compression="tiff_lzw", dpi=(600, 600))  # RGB, no alpha channel
print("ok", mm["rho"], mm["p_spin"], int(sig.sum()))
