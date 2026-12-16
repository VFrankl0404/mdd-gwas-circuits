"""Article 09, figures v2: render the four cortical views of the regional MAGMA map (-log10 one-sided P, viridis 0-4) on the fsaverage5
inflated surface (nilearn/matplotlib), one PNG per view at 600 dpi, medial wall in flat light grey (no shaded 'hole').
Needs nibabel + nilearn. FreeSurfer fsaverage 'aparc' labels: env FSAVERAGE_LABEL_DIR (folder with lh.aparc.annot, rh.aparc.annot).
Heavy-ish (matplotlib 3D): run under the global lock."""
import os
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import nibabel as nib
from nilearn import datasets, plotting
HERE = Path(__file__).resolve().parent; OUT = HERE / "salidas_v2"; OUT.mkdir(exist_ok=True)
LAB = Path(os.environ["FSAVERAGE_LABEL_DIR"])  # folder with lh/rh.aparc.annot of fsaverage
reg = pd.read_csv(HERE / "datos_entrada" / "09_regional_magma.csv", encoding="utf-8-sig").set_index("variable")
en = pd.read_csv(HERE / "datos_entrada" / "enigma_mdd_thickness_dk68.csv")           # region order (DK-68, L then R)
neglog = -np.log10(reg.loc[[r.replace("_", "") for r in en.region], "p"].values)
VMAX = 4.0
base = plt.get_cmap("viridis", 256); cols = base(np.linspace(0, 1, 256)); cmap = ListedColormap(cols); cmap.set_under("#D9D9D9")
fs = datasets.fetch_surf_fsaverage("fsaverage5")
for side, h in (("L", "left"), ("R", "right")):
    lab, _, nn = nib.freesurfer.read_annot(LAB / f"{'lh' if side == 'L' else 'rh'}.aparc.annot")
    lab = lab[:10242]
    dato = np.full(lab.shape, -1.0)                      # medial wall / unlabeled -> below vmin -> flat grey
    for j, nombre in enumerate(nn):
        r = f"{nombre.decode()}_{side}"
        if r in set(en.region): dato[lab == j] = neglog[list(en.region).index(r)]
    for vista in ("lateral", "medial"):
        fig = plt.figure(figsize=(3.0, 2.4)); ax = fig.add_subplot(111, projection="3d")
        plotting.plot_surf(fs[f"infl_{h}"], surf_map=dato, hemi=h, view=vista, bg_map=None, cmap=cmap, vmin=0, vmax=VMAX, colorbar=False, axes=ax, figure=fig)
        fig.savefig(OUT / f"brain_{side}_{vista}.png", dpi=600, bbox_inches="tight", pad_inches=0.0, transparent=False, facecolor="white")
        plt.close(fig)
print("views saved")
