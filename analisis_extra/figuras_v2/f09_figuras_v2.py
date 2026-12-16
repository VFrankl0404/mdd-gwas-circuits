"""Article 09 (Molecular Psychiatry), figures v2 (16-Dec-2026). Text >= 7 pt at final size (journal art guide 5-7 pt; here 7 pt minimum),
width 180 mm, RGB TIFF without alpha at 600 dpi + vector PDF. Okabe-Ito palette; classes also coded by marker shape.
 Figure 1 (new main figure): (a) MAGMA Manhattan of the 461 clusters; (b) S-LDSC coefficient Z of MAGMA-selected clusters versus non-selected
   clusters (same classes / other neuronal / non-neuronal), with the within-class permutation P = 0.077.
 Figure 2 (former Figure 1): regional map (brain panels from f09_cerebros.py), regional beta vs ENIGMA thickness d (b) and vs neuronal index (c).
 Figure 3 (former Figure 2): enrichment in 30 cell classes, neuronal and non-neuronal blocks.
 Supplementary Figure 1 (former 3b): S-LDSC vs MAGMA evidence; Supplementary Figure 2 (former 3c): S-LDSC coefficient with 95% CI.
The former Figure 4 (text synthesis) is removed. Inputs: ../datos_entrada_copia, ../sldsc_clusters, ../sldsc_calibracion, ../control_neuronal, ./datos_entrada.
"""
import json
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from PIL import Image
from statsmodels.stats.multitest import multipletests

plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.linewidth": 0.7, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "legend.fontsize": 7, "axes.labelsize": 7, "pdf.fonttype": 42})
HERE = Path(__file__).resolve().parent; AQ = HERE.parent; OUT = HERE / "salidas_v2"; OUT.mkdir(exist_ok=True); DI = HERE / "datos_entrada"
MM = 1 / 25.4

def save(fig, name, dpi=600):
    fig.savefig(OUT / f"{name}.pdf"); fig.savefig(OUT / f"{name}.png", dpi=dpi); plt.close(fig)
    im = Image.open(OUT / f"{name}.png").convert("RGB"); im.save(OUT / f"{name}.png", dpi=(dpi, dpi)); im.save(OUT / f"{name}.tif", dpi=(dpi, dpi), compression="tiff_lzw")
    print(f"{name}: {im.width}x{im.height} px, {25.4*im.width/dpi:.0f} x {25.4*im.height/dpi:.0f} mm, {dpi} dpi, {im.mode}")

OKC = ["#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7", "#F0E442"]
SIG = ["MGE interneuron", "Medium spiny neuron", "Eccentric medium spiny neuron", "Deep-layer intratelencephalic", "Thalamic excitatory", "Amygdala excitatory", "Splatter"]
MK = ["o", "s", "D", "^", "v", "P", "X"]
COL = dict(zip(SIG, OKC)); SHP = dict(zip(SIG, MK))
lab_cls = lambda s: "Diverse subcortical" if s == "Splatter" else s
GREY, DGREY = "#BBBBBB", "#777777"
GLIA = {"Astrocyte", "Bergmann glia", "Committed oligodendrocyte precursor", "Ependymal", "Fibroblast", "Microglia", "Oligodendrocyte", "Oligodendrocyte precursor", "Vascular"}

cl = pd.read_csv(AQ / "datos_entrada_copia" / "09_cluster_top10.csv", encoding="utf-8-sig"); cl["supercluster"] = cl["supercluster"].fillna("Unlabelled")
cl["glia"] = cl.supercluster.isin(GLIA)
cl = cl.sort_values(["glia", "supercluster", "variable"], key=lambda s: s if s.name != "variable" else s.str[1:].astype(int)).reset_index(drop=True)
sl = pd.read_csv(AQ / "sldsc_clusters" / "sldsc_clusters_resultados.csv"); raw = sl[sl.family == "raw"].copy()
cal = pd.read_csv(AQ / "sldsc_calibracion" / "calibracion_resultados.csv"); calj = json.load(open(AQ / "sldsc_calibracion" / "calibracion_por_clase.json"))
assert len(raw) == 18 and len(cal) == 45

def class_legend(fig, x, y):
    h = [Line2D([], [], marker=SHP[s], ls="", color=COL[s], markeredgecolor="black", markeredgewidth=0.5, markersize=5, label=lab_cls(s)) for s in SIG]
    h += [Line2D([], [], marker="o", ls="", color=GREY, markersize=4, label="Other neuronal classes"), Line2D([], [], marker="o", ls="", color=DGREY, markersize=4, label="Non-neuronal classes")]
    fig.legend(handles=h, loc="upper left", bbox_to_anchor=(x, y), frameon=False, title="Cell class (outlined: q < 0.05)", title_fontsize=7, handletextpad=0.4, labelspacing=0.5)

# ================================================================ Figure 1 (main): Manhattan + selected vs non-selected S-LDSC
fig = plt.figure(figsize=(180 * MM, 140 * MM))
ax = fig.add_axes([0.075, 0.58, 0.60, 0.38])
x = np.arange(len(cl)); y = -np.log10(cl.p.values); sig = cl.q.values < 0.05
c = [COL.get(s, DGREY if g else GREY) for s, g in zip(cl.supercluster, cl.glia)]
ax.scatter(x[~sig], y[~sig], s=5, c=[c[i] for i in np.where(~sig)[0]], linewidths=0)
for i in np.where(sig)[0]:
    ax.scatter(x[i], y[i], s=22, marker=SHP.get(cl.supercluster[i], "o"), c=c[i], edgecolors="black", linewidths=0.6, zorder=3)
p_sig = cl.p[sig].max(); p_ns = cl.p[~sig].min(); fdr_y = -np.log10(np.sqrt(p_sig * p_ns)); bonf_y = -np.log10(0.05 / len(cl))
ax.axhline(fdr_y, color="black", ls=":", lw=0.8); ax.axhline(bonf_y, color="#555555", ls="--", lw=0.8)
ax.text(len(cl) - 3, fdr_y + 0.05, "FDR q = 0.05", va="bottom", ha="right", fontsize=7)
ax.text(len(cl) - 3, bonf_y + 0.05, "Bonferroni", va="bottom", ha="right", fontsize=7, color="#555555")
gi = np.where(cl.glia.values)[0]
ax.axvspan(gi.min() - 0.5, gi.max() + 0.5, color="#f2f2f2", zorder=0); ax.text((gi.min() + gi.max()) / 2, ax.get_ylim()[1] * 0.97, "non-neuronal", ha="center", fontsize=7, va="top")
ax.set_xticks([]); ax.set_xlabel("461 clusters, grouped by cell class (neuronal, then non-neuronal)"); ax.set_ylabel("MAGMA −log10 P (primary)")
ax.set_xlim(-5, len(cl) + 5); ax.spines[["top", "right"]].set_visible(False)
ax.text(-0.09, 1.04, "a", transform=ax.transAxes, fontsize=10, fontweight="bold")
class_legend(fig, 0.71, 0.97)
# b: strip plot of S-LDSC coefficient Z
matched = cal[(cal.family == "neuronal") & cal["class"].isin(calj["matched_classes"])]; other = cal[(cal.family == "neuronal") & ~cal["class"].isin(calj["matched_classes"])]
nonn = cal[cal.family == "non_neuronal"]
assert len(matched) == calj["n_matched_nonselected"] == 12
groups = [("Selected by\nMAGMA", raw, raw.q_all69 if False else None), ("Not selected,\nsame classes", matched, None), ("Not selected,\nother neuronal", other, None), ("Not selected,\nnon-neuronal", nonn, None)]
axb = fig.add_axes([0.075, 0.10, 0.60, 0.36]); rng = np.random.default_rng(20261216)
fdr63 = lambda d, col: int((d[col] < 0.05).sum())
q63_sel = multipletests(np.r_[raw.Coefficient_P_value.values, cal.Coefficient_P_value.values], method="fdr_bh")[1]   # FDR across the 63 annotations
raw["q63"] = q63_sel[:18]; assert int((raw.q63 < 0.05).sum()) == 7 and int((cal.q_63 < 0.05).sum()) == 6
nsig = [int((raw.q63 < 0.05).sum()), fdr63(matched, "q_63"), fdr63(other, "q_63"), fdr63(nonn, "q_63")]
for gi_, (nm, d, _) in enumerate(groups):
    zz = d.coef_z.values; xx = gi_ + rng.uniform(-0.24, 0.24, len(d))
    for xv, zv, cls in zip(xx, zz, d["class"]):
        axb.scatter(xv, zv, s=22, marker=SHP.get(cls, "o"), c=COL.get(cls, DGREY if gi_ == 3 else GREY), edgecolors="black", linewidths=0.5, zorder=3)
    axb.plot([gi_ - 0.34, gi_ + 0.34], [np.median(zz)] * 2, color="black", lw=1.6, zorder=4)
axb.axhline(1.645, color="#555555", ls="--", lw=0.8); axb.axhline(0, color="black", lw=0.5)
axb.text(3.45, 1.645, "one-sided P = 0.05", ha="right", va="bottom", fontsize=7, color="#555555")
axb.set_xticks(range(4)); axb.set_xticklabels([f"{nm}\nn = {len(d)}; {k} q < 0.05" for (nm, d, _), k in zip(groups, nsig)])
axb.set_xlim(-0.55, 3.55); axb.set_ylabel("S-LDSC coefficient Z"); axb.spines[["top", "right"]].set_visible(False)
axb.text(-0.09, 1.06, "b", transform=axb.transAxes, fontsize=10, fontweight="bold")
fig.text(0.71, 0.44, "Black bars: group medians\n(Z = 2.00, 1.57, 0.80*, −2.36)\n\nSame six classes, selected\nvs not selected:\nmedian Z 2.00 vs 1.57,\nwithin-class permutation\nP = 0.077 (Mann–Whitney\nP = 0.12)", va="top", fontsize=7, linespacing=1.3)
med_other = float(np.median(other.coef_z)); print("median Z other neuronal:", round(med_other, 2), "matched", round(float(np.median(matched.coef_z)), 2), "nonneuronal", round(float(np.median(nonn.coef_z)), 2), "q counts", nsig)
fig.texts[-1].set_text(f"Black bars: group medians\n(Z = {np.median(raw.coef_z):.2f}, {np.median(matched.coef_z):.2f}, {med_other:.2f}, {np.median(nonn.coef_z):.2f})\n\nSame six classes, selected\nvs not selected:\nmedian Z 2.00 vs 1.57,\nwithin-class permutation\nP = 0.077 (Mann–Whitney\nP = 0.12)".replace("-", "−") if False else f"Black bars: group medians\n(Z = {np.median(raw.coef_z):.2f}, {np.median(matched.coef_z):.2f}, {med_other:.2f}, {np.median(nonn.coef_z):.2f})\n\nSame six classes, selected\nvs not selected:\nmedian Z 2.00 vs 1.57,\nwithin-class permutation\nP = 0.077 (Mann–Whitney\nP = 0.12)".replace("-2", "−2"))
save(fig, "Figure1_cell_types")

# ================================================================ Figure 2 (former Figure 1): regional map
reg = pd.read_csv(DI / "09_regional_magma.csv", encoding="utf-8-sig").set_index("variable")
en = pd.read_csv(DI / "enigma_mdd_thickness_dk68.csv"); neu = pd.read_csv(AQ / "control_neuronal" / "indice_neuronal_dk.csv")
assert list(en.region) == list(neu.region)
keys = [r.replace("_", "") for r in en.region]
beta = reg.loc[keys, "beta"].values; q = reg.loc[keys, "q"].values; pv = reg.loc[keys, "p"].values
res = json.load(open(AQ / "control_neuronal" / "control_neuronal_resultados.json"))
vm = pd.read_csv(DI / "09_regional_vs_maps.csv", encoding="utf-8-sig").set_index("map").loc["ENIGMA MDD adults (thickness)"]
d_en = en.enigma_mdd_thickness_dk68.values if "enigma_mdd_thickness_dk68" in en else en.enigma_mdd_thickness_d.values
hemi = en.hemisphere.values; sigr = q < 0.05
from scipy.stats import spearmanr
rho_L = spearmanr(beta[hemi == "L"], d_en[hemi == "L"])[0]; print("rho all", round(spearmanr(beta, d_en)[0], 3), "rho left", round(rho_L, 3), "n sig", int(sigr.sum()))
assert abs(rho_L - 0.12) < 0.006
fdr_p = pv[sigr].max(); fdr_line = -np.log10(fdr_p)
fig = plt.figure(figsize=(180 * MM, 128 * MM))
views = [("L", "lateral", "Left hemisphere,\nlateral", "A", "P"), ("L", "medial", "Left hemisphere,\nmedial", "P", "A"), ("R", "lateral", "Right hemisphere,\nlateral", "P", "A"), ("R", "medial", "Right hemisphere,\nmedial", "A", "P")]
xs = [0.005, 0.22, 0.435, 0.65]
for (s, v, ttl, left, right), x0 in zip(views, xs):
    im = Image.open(OUT / f"brain_{s}_{v}.png").convert("RGB"); im = im.crop(Image.eval(im.convert("L"), lambda p_: 255 if p_ < 250 else 0).getbbox()); im = np.array(im); h_, w_ = im.shape[:2]
    wfrac = 0.205; hfrac = wfrac * (w_ / h_) * (180 / 128) ** -1 * (128 / 180) ** 0  # keep aspect: axes height in figure fraction
    wmm = wfrac * 180; hmm = wmm * h_ / w_; hfr = hmm / 128
    a_ = fig.add_axes([x0, 0.945 - 0.05 - hfr, wfrac, hfr]); a_.imshow(im); a_.axis("off")
    fig.text(x0 + wfrac / 2, 0.955, ttl, ha="center", va="top", fontsize=7, linespacing=1.15)
    fig.text(x0 + 0.01, 0.945 - 0.05 - hfr - 0.012, left, ha="left", va="top", fontsize=7, fontweight="bold"); fig.text(x0 + wfrac - 0.01, 0.945 - 0.05 - hfr - 0.012, right, ha="right", va="top", fontsize=7, fontweight="bold")
    ybot = 0.945 - 0.05 - hfr
cax = fig.add_axes([0.885, 0.66, 0.012, 0.22]); grad = np.linspace(0, 4, 256)[:, None]
cax.imshow(grad, aspect="auto", origin="lower", cmap="viridis", extent=[0, 1, 0, 4], vmin=0, vmax=4); cax.set_xticks([]); cax.yaxis.tick_left()
cax.set_yticks([0, 1, 2, 3, 4]); cax.tick_params(length=2, pad=1)
cax.axhline(fdr_line, color="white", lw=1.4); cax.text(1.5, fdr_line, "FDR\nq = 0.05", va="center", fontsize=7, transform=cax.get_yaxis_transform())
fig.text(0.885, 0.985, "−log10 P\n(one-sided)", ha="left", va="top", fontsize=7, linespacing=1.15)
fig.text(0.003, 0.985, "a", fontsize=10, fontweight="bold", va="top")
fig.text(0.005, 0.605, "Grey, medial wall (not analysed). A, anterior; P, posterior. Expression was mirrored: left and right hemispheres are not independent.", fontsize=7, ha="left")
axb = fig.add_axes([0.105, 0.085, 0.36, 0.36]); axc = fig.add_axes([0.605, 0.085, 0.36, 0.36])
specs = [(axb, d_en, "Cohen's d, cortical thickness\n(adult MDD − controls; < 0, thinner)", f"All 68 regions: ρ = {vm['rho']:.2f}; spin P = {vm['p_spin']:.3f}; variogram P = 0.674\nLeft hemisphere only: ρ = {rho_L:.2f}; spin P = 0.569", "b"),
         (axc, neu.neuronal_index.values, "Neuronal marker index (z)", f"ρ = {res['beta_vs_neuronal_index']['rho']:.2f}; spin P = {res['beta_vs_neuronal_index']['p_spin']:.2f}; variogram P = {res['beta_vs_neuronal_index']['p_variogram']:.2f}", "c")]
for a_, yv, yl, ttl, let in specs:
    for hm, mk in (("L", "o"), ("R", "^")):
        m_ = hemi == hm; ok = np.isfinite(yv)
        a_.scatter(beta[ok & m_ & ~sigr], yv[ok & m_ & ~sigr], s=14, marker=mk, c="#0072B2", edgecolor="white", linewidth=0.4)
        a_.scatter(beta[ok & m_ & sigr], yv[ok & m_ & sigr], s=20, marker=mk, c="#D55E00", edgecolor="black", linewidth=0.5)
    a_.set_xlabel("Regional MAGMA β (relative expression of risk genes)"); a_.set_ylabel(yl); a_.set_title(ttl.replace("-", "−"), fontsize=7, loc="left", pad=4, linespacing=1.25)
    a_.text(-0.27 if let == "b" else -0.25, 1.26 if let == "b" else 1.12, let, transform=a_.transAxes, fontsize=10, fontweight="bold"); a_.spines[["top", "right"]].set_visible(False)
h = [Line2D([], [], marker="o", ls="", color="#0072B2", markersize=4, label="q ≥ 0.05, left"), Line2D([], [], marker="^", ls="", color="#0072B2", markersize=4, label="q ≥ 0.05, right"),
     Line2D([], [], marker="o", ls="", color="#D55E00", markeredgecolor="black", markersize=4.5, label="q < 0.05, left"), Line2D([], [], marker="^", ls="", color="#D55E00", markeredgecolor="black", markersize=4.5, label="q < 0.05, right")]
axc.legend(handles=h, frameon=False, loc="lower right", fontsize=7, handletextpad=0.2, labelspacing=0.3)
save(fig, "Figure2_regional")

# ================================================================ Figure 3 (former Figure 2): 30 cell classes
m = pd.read_csv(DI / "TableS_magma_vs_sldsc.csv"); m = m[m.family == "supercluster"].set_index("set")
r = pd.read_csv(DI / "TableS_robustez_superclusters.csv").set_index("supercluster")
m["sldsc_q"] = multipletests(m.sldsc_p, method="fdr_bh")[1]; m["cpm_p"] = r.loc[m.index, "sc_cpm10_p"]; m["cpm_q"] = r.loc[m.index, "sc_cpm10_q"]; m["magma_q"] = r.loc[m.index, "top10_q"]
nice = lambda s: s.replace("_", " ").replace("Deep layer", "Deep-layer").replace("Upper layer", "Upper-layer").replace("LAMP5 LHX6", "LAMP5–LHX6").replace("Hippocampal CA1 3", "Hippocampal CA1–3") \
    .replace("Midbrain derived", "Midbrain-derived").replace("near projecting", "near-projecting").replace("Splatter", "Diverse subcortical")
isg = lambda s: nice(s) in GLIA
m["glia"] = [isg(s) for s in m.index]
neu_ = m[~m.glia].sort_values("magma_p"); glia_ = m[m.glia].sort_values("magma_p")
order = list(neu_.index) + list(glia_.index); ypos = {}; yy = 0
for k, s in enumerate(order):
    if k == len(neu_): yy += 0.8
    ypos[s] = yy; yy += 1
ymax = yy
fig, ax = plt.subplots(figsize=(180 * MM, 140 * MM)); fig.subplots_adjust(left=0.27, right=0.97, top=0.93, bottom=0.10)
C = {"p": "#0072B2", "c": "#E69F00", "s": "#009E73"}
ax.axhspan(len(neu_) - 0.5 + 0.0, ymax + 0.5, xmin=0, xmax=1, color="#f2f2f2", zorder=0)
for col, qcol, key, lab, mk, dy in (("magma_p", "magma_q", "p", "MAGMA, primary specificity", "o", -0.22), ("cpm_p", "cpm_q", "c", "MAGMA, CPM-scaled specificity", "s", 0.0),
                                    ("sldsc_p", "sldsc_q", "s", "S-LDSC (100-kb annotation)", "D", 0.22)):
    v = -np.log10(m.loc[order, col].values); sg = m.loc[order, qcol].values < 0.05; yv = np.array([ypos[s] for s in order])
    ax.scatter(v[~sg], yv[~sg] + dy, s=16, marker=mk, facecolor="white", edgecolor=C[key], linewidth=0.9, label=lab)
    ax.scatter(v[sg], yv[sg] + dy, s=18, marker=mk, color=C[key], edgecolor="black", linewidth=0.5)
ax.axvline(-np.log10(0.05), color="#555555", ls=":", lw=0.8); ax.axvline(-np.log10(0.05 / 30), color="#555555", ls="--", lw=0.8)
ax.text(-np.log10(0.05), -0.9, " P = 0.05", fontsize=7, color="#555555", va="center"); ax.text(-np.log10(0.05 / 30), -0.9, " Bonferroni (30)", fontsize=7, color="#555555", va="center")
ax.set_yticks([ypos[s] for s in order]); ax.set_yticklabels([nice(s) for s in order]); ax.set_ylim(ymax + 0.2, -1.5)   # top = strongest MAGMA
ax.text(3.45, 0.2 + 0.0, "neuronal classes", fontsize=7, ha="right", va="top", style="italic"); ax.text(3.45, len(neu_) + 0.6, "non-neuronal classes", fontsize=7, ha="right", va="top", style="italic")
ax.set_xlabel("−log10 one-sided P (values near 0: P ≈ 1 or negative coefficient)"); ax.set_xlim(-0.1, 3.5)
ax.scatter([], [], s=18, marker="o", color="grey", edgecolor="black", linewidth=0.5, label="Filled: q < 0.05 within method")
ax.legend(frameon=True, facecolor="white", edgecolor="#cccccc", framealpha=1, loc="lower right", fontsize=7, bbox_to_anchor=(1.0, 0.0))
ax.spines[["top", "right"]].set_visible(False)
save(fig, "Figure3_classes")

# ================================================================ Supplementary Figure 1 (former 3b)
fig, ax = plt.subplots(figsize=(110 * MM, 90 * MM)); fig.subplots_adjust(left=0.12, right=0.97, top=0.97, bottom=0.12)
for fam, lb, fill in (("raw", "18 primary-specification clusters (outlined)", True), ("cpm", "51 CPM-specification clusters", False)):
    t = sl[sl.family == fam]
    for _, rw in t.iterrows():
        ax.scatter(-np.log10(rw.magma_p), -np.log10(rw.Coefficient_P_value), s=22 if fam == "raw" else 16, marker=SHP.get(rw["class"], "o"), c=COL.get(rw["class"], GREY),
                   edgecolors="black" if fam == "raw" else "none", linewidths=0.5, alpha=0.95 if fam == "raw" else 0.6)
ax.axhline(-np.log10(0.05), color="#555555", ls=":", lw=0.8); ax.text(ax.get_xlim()[1], -np.log10(0.05), "S-LDSC P = 0.05 ", ha="right", va="bottom", fontsize=7, color="#555555")
ax.set_xlabel("MAGMA −log10 P (specification in which the cluster was selected)"); ax.set_ylabel("S-LDSC −log10 P (coefficient)"); ax.spines[["top", "right"]].set_visible(False)
hh = [Line2D([], [], marker=SHP[s], ls="", color=COL[s], markeredgecolor="black", markeredgewidth=0.4, markersize=4.5, label=lab_cls(s)) for s in SIG]
hh += [Line2D([], [], marker="o", ls="", color="white", markeredgecolor="black", markeredgewidth=0.6, markersize=4.5, label="18 primary (outlined)"), Line2D([], [], marker="o", ls="", color="#999999", markersize=4, label="51 CPM (no outline)")]
ax.set_ylim(0.3, 8.4)
ax.legend(handles=hh, frameon=False, loc="upper left", ncol=2, fontsize=7, handletextpad=0.3, columnspacing=0.8, labelspacing=0.3)
save(fig, "FigureS1_sldsc_vs_magma")

# ================================================================ Supplementary Figure 2 (former 3c): coefficient with 95% CI
t = raw.sort_values("magma_p", ascending=False).reset_index(drop=True); tau = t.Coefficient.values * 1e9; se = t.Coefficient_std_error.values * 1e9
fig, ax = plt.subplots(figsize=(110 * MM, 118 * MM)); fig.subplots_adjust(left=0.13, right=0.97, top=0.98, bottom=0.27)
ax.errorbar(tau, np.arange(len(t)), xerr=1.96 * se, fmt="none", ecolor="#555555", elinewidth=0.9, capsize=1.5)
for i, rw in t.iterrows():
    ax.scatter(tau[i], i, s=22, marker=SHP.get(rw["class"], "o"), c=COL.get(rw["class"], GREY), edgecolors="black", linewidths=0.5, zorder=3)
ax.axvline(0, color="black", lw=0.6); ax.set_yticks(range(len(t))); ax.set_yticklabels(t.cluster)
ax.set_xlabel("S-LDSC coefficient τ (×10$^{-9}$; bars, 95% CI = τ ± 1.96 SE)"); ax.spines[["top", "right"]].set_visible(False)
fig.legend(handles=hh[:7], frameon=False, loc="lower center", ncol=2, fontsize=7, handletextpad=0.3, labelspacing=0.3, columnspacing=1.0, bbox_to_anchor=(0.55, 0.0))
save(fig, "FigureS2_sldsc_coefficient_CI")
t.assign(tau_x1e9=tau, se_x1e9=se, ci95_low=tau - 1.96 * se, ci95_high=tau + 1.96 * se)[["cluster", "class", "tau_x1e9", "se_x1e9", "ci95_low", "ci95_high", "coef_z", "Coefficient_P_value"]].to_csv(OUT / "S2_coefficient_CI.csv", index=False, float_format="%.4g")
print("done")
