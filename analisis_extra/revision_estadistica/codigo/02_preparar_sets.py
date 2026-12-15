"""Statistics review, project 09 - step 2: alternative cell-type gene sets for robustness checks (read-only on project files).
Re-derives the top-10% specificity sets exactly as preparar_celulas.especificidad() (checked against the archived file) and writes:
  - top 5% and top 20% sets (clusters, superclusters)
  - top 10% after per-cell-type CPM normalisation (Bryois et al. 2020 style; removes differences in sequencing depth between cell types)
  - specificity-decile covariates (0 = not expressed, 1..10 = deciles among expressed genes; MAGMA_Celltyping 'linear' mode)
  - a pan-neuronal set (top 10% of genes specific to neurons versus non-neuronal cells) for conditional analyses
  - list of Entrez IDs present in the atlas (to restrict the gene universe)
Outputs in ../magma/inputs/."""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../.."))
from pathlib import Path
import h5py
import numpy as np

P = Path(_os.path.join(DATA_DIR, "manuscritos/ARTICULOS/09 - Genes de riesgo GWAS y circuitos/2_PROYECTO/codigo_y_datos/salidas"))
LOOM = Path(_os.path.join(DATA_DIR, "datos_proyectos/09_gwas/siletti_agg/adult_human_20221007_Pool_Clean.agg.loom"))
OUT = Path(__file__).parents[1] / "magma" / "inputs"; OUT.mkdir(parents=True, exist_ok=True)
NONNEURO = {"Astrocyte", "Bergmann glia", "Committed oligodendrocyte precursor", "Ependymal", "Fibroblast", "Microglia",
            "Oligodendrocyte", "Oligodendrocyte precursor", "Vascular"}


def limpio(c):
    return c.replace(" ", "_").replace("-", "_").replace("/", "_").replace(",", "")


sym2id = dict(l.split("\t") for l in (P / "symbol_entrez.tsv").read_text(encoding="utf-8").splitlines())
lab = {}
for l in list(open(P / "siletti_cluster_labels.tsv", encoding="utf-8"))[1:]:
    c, s, n = l.rstrip("\n").split("\t"); lab[int(c[1:])] = s
f = h5py.File(LOOM, "r")
genes = [g.decode() if isinstance(g, bytes) else str(g) for g in f["row_attrs"]["Gene"][:]]
clusters = f["col_attrs"]["Clusters"][:].astype(int); ncell = f["col_attrs"]["NCells"][:].astype(float)
X = f["matrix"][:].astype(np.float64)
sc_de = np.array([lab.get(int(c), "Unlabelled") for c in clusters])
superc = sorted(set(sc_de) - {"Unlabelled"})


def agg(M):
    return np.column_stack([(M[:, sc_de == s] * ncell[sc_de == s]).sum(1) / ncell[sc_de == s].sum() for s in superc])


mejor = {}
for i, g in enumerate(genes):
    if g in sym2id and X[i].max() > 0:
        e = sym2id[g]
        if e not in mejor or X[i].sum() > X[mejor[e]].sum():
            mejor[e] = i
filas = sorted(mejor.items(), key=lambda t: t[1]); ids = [e for e, _ in filas]; rows = [i for _, i in filas]
(OUT / "atlas_genes.txt").write_text("\n".join(ids))
Xcpm = X / X.sum(0, keepdims=True) * 1e6


def sets(M, cols, frac, nombre):
    Mk = M[rows]; esp = Mk / Mk.sum(1, keepdims=True); expresado = Mk > 0
    with open(OUT / nombre, "w") as fh:
        for j, c in enumerate(cols):
            ok = expresado[:, j]; corte = np.quantile(esp[ok, j], 1 - frac)
            fh.write(limpio(c) + " " + " ".join(ids[k] for k in np.where(ok & (esp[:, j] >= corte))[0]) + "\n")
    return esp, expresado


def deciles(esp, expresado, cols, nombre):
    D = np.zeros(esp.shape, dtype=int)
    for j in range(esp.shape[1]):
        ok = expresado[:, j]
        cortes = np.quantile(esp[ok, j], np.arange(0.1, 1.0, 0.1))
        D[ok, j] = 1 + np.searchsorted(cortes, esp[ok, j], side="right")
    with open(OUT / nombre, "w") as fh:
        fh.write("GENE " + " ".join(limpio(c) for c in cols) + "\n")
        for k, e in enumerate(ids):
            fh.write(e + " " + " ".join(map(str, D[k])) + "\n")


ccols = [f"C{c}" for c in clusters]
S = agg(X); Scpm = agg(Xcpm)
for frac, tag in ((0.05, "top05"), (0.10, "top10"), (0.20, "top20")):
    esp_c, ex_c = sets(X, ccols, frac, f"cluster_{tag}.txt")
    esp_s, ex_s = sets(S, superc, frac, f"supercluster_{tag}.txt")
    if tag == "top10":
        deciles(esp_c, ex_c, ccols, "cluster_deciles_covar.txt"); deciles(esp_s, ex_s, superc, "supercluster_deciles_covar.txt")
sets(Xcpm, ccols, 0.10, "cluster_cpm_top10.txt"); sets(Scpm, superc, 0.10, "supercluster_cpm_top10.txt")
# identity check against the archived sets
a = {l.split()[0]: set(l.split()[1:]) for l in open(P / "siletti_cluster_top10_sets.txt")}
b = {l.split()[0]: set(l.split()[1:]) for l in open(OUT / "cluster_top10.txt")}
print("cluster top10 identical to archived:", all(a[k] == b[k] for k in a), len(a))
a = {l.split()[0]: set(l.split()[1:]) for l in open(P / "siletti_supercluster_top10_sets.txt")}
b = {l.split()[0]: set(l.split()[1:]) for l in open(OUT / "supercluster_top10.txt")}
print("supercluster top10 identical to archived:", all(a[k] == b[k] for k in a), len(a))
# pan-neuronal set: neurons (all labelled neuronal superclusters, excluding 'Miscellaneous') vs non-neuronal cells
neu = np.array([s not in NONNEURO and s not in ("Unlabelled", "Miscellaneous") for s in sc_de]); gl = np.array([s in NONNEURO for s in sc_de])
N = (X[:, neu] * ncell[neu]).sum(1) / ncell[neu].sum(); Gm = (X[:, gl] * ncell[gl]).sum(1) / ncell[gl].sum()
two = np.column_stack([N, Gm])[rows]; esp = two[:, 0] / two.sum(1); ok = two[:, 0] > 0
corte = np.quantile(esp[ok], 0.9)
pan = [ids[k] for k in np.where(ok & (esp >= corte))[0]]
(OUT / "pan_neuronal.txt").write_text("pan_neuronal " + " ".join(pan) + "\n")
# Jaccard overlap among the 18 significant clusters (top-10% sets) for interpretation of conditional analyses
sig = [l.split(",")[0] for l in list(open(P / "09_cluster_top10.csv", encoding="utf-8-sig"))[1:19]]
cl ={l.split()[0]: l.split()[1:] for l in open(OUT / "cluster_top10.txt")}
with open(OUT / "sig18_top10_plus_pan.txt", "w") as fh:
    for k in sig:
        fh.write(k + " " + " ".join(cl[k]) + "\n")
    fh.write("pan_neuronal " + " ".join(pan) + "\n")
J = np.array([[len(set(cl[i]) & set(cl[j])) / len(set(cl[i]) | set(cl[j])) for j in sig] for i in sig])
np.savetxt(OUT.parent / "jaccard_sig18.csv", J, delimiter=",", header=",".join(sig), fmt="%.3f", comments="")
print("pan-neuronal genes:", len(pan), "| overlap with sig18 sets (mean frac of set in pan):",
      round(float(np.mean([len(set(cl[k]) & set(pan)) / len(cl[k]) for k in sig])), 3))
print("Jaccard sig18 off-diagonal: median", round(float(np.median(J[~np.eye(len(sig), dtype=bool)])), 3), "max", round(float(J[~np.eye(len(sig), dtype=bool)].max()), 3))
