"""Project 09 — cell-type expression covariates for MAGMA from the Siletti et al. 2023 human brain atlas (aggregated clusters).

Cluster -> supercluster labels come from the CELLxGENE dissections already in atlas/siletti2023 (obs: cluster_id, supercluster_term).
For each gene, expression of each supercluster (NCells-weighted mean of its clusters) and each cluster is converted to log2(x + 1);
MAGMA conditions on the average across all cells, so each covariate tests whether risk genes are more expressed in that cell type
than on average (gene-property analysis; Watanabe et al. 2019).
Outputs: salidas/siletti_supercluster_covar.txt, salidas/siletti_cluster_covar.txt, salidas/siletti_cluster_labels.tsv, validation printout.
"""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))

import glob
import sys
from collections import Counter, defaultdict
from pathlib import Path

import h5py
import numpy as np

AQUI = Path(__file__).parent
RAIZ = Path(DATA_DIR)  # authors' data root (see README)
OUT = AQUI / "salidas"
LOOM = RAIZ / "datos_proyectos" / "09_gwas" / "siletti_agg" / "adult_human_20221007_Pool_Clean.agg.loom"


def etiquetas():
    votos = defaultdict(Counter)
    for f in glob.glob(str(RAIZ / "atlas" / "siletti2023" / "*.h5ad")):
        h = h5py.File(f, "r")
        cl = h["obs"]["cluster_id"]; sc = h["obs"]["supercluster_term"]
        cid = cl["categories"][:][cl["codes"][:]] if isinstance(cl, h5py.Group) else cl[:]
        snm = sc["categories"][:][sc["codes"][:]] if isinstance(sc, h5py.Group) else sc[:]
        for a, b in zip(cid, snm):
            votos[int(a)][b.decode() if isinstance(b, bytes) else str(b)] += 1
    return {c: v.most_common(1)[0][0] for c, v in votos.items()}


def main():
    lab = etiquetas()
    sym2id = dict(l.split("\t") for l in (OUT / "symbol_entrez.tsv").read_text(encoding="utf-8").splitlines())
    f = h5py.File(LOOM, "r")
    genes = [g.decode() if isinstance(g, bytes) else str(g) for g in f["row_attrs"]["Gene"][:]]
    clusters = f["col_attrs"]["Clusters"][:].astype(int); ncell = f["col_attrs"]["NCells"][:].astype(float)
    X = f["matrix"][:].astype(np.float64)                       # genes x clusters (mean UMI per cell)
    sc_de = np.array([lab.get(int(c), "Unlabelled") for c in clusters])
    print("clusters labelled:", int((sc_de != "Unlabelled").sum()), "of", len(clusters))
    superc = sorted(set(sc_de) - {"Unlabelled"})
    S = np.column_stack([(X[:, sc_de == s] * ncell[sc_de == s]).sum(1) / ncell[sc_de == s].sum() for s in superc])
    # one row per Entrez ID: duplicated gene symbols in the loom keep the row with the highest total expression
    mejor = {}
    for i, g in enumerate(genes):
        if g in sym2id and X[i].max() > 0:
            e = sym2id[g]
            if e not in mejor or X[i].sum() > X[mejor[e]].sum():
                mejor[e] = i
    keep = sorted(mejor.values())
    def escribir(nombre, M, cols):
        L = np.log2(M[keep] + 1); avg = np.log2((X[keep] * ncell).sum(1) / ncell.sum() + 1)
        with open(OUT / nombre, "w") as fh:
            fh.write("GENE " + " ".join(cols) + " Average\n")
            for j, i in enumerate(keep):
                fh.write(sym2id[genes[i]] + " " + " ".join(f"{x:.5f}" for x in L[j]) + f" {avg[j]:.5f}\n")
    escribir("siletti_supercluster_covar.txt", S, [s.replace(" ", "_").replace("-", "_").replace("/", "_").replace(",", "") for s in superc])
    escribir("siletti_cluster_covar.txt", X, [f"C{c}" for c in clusters])
    with open(OUT / "siletti_cluster_labels.tsv", "w", encoding="utf-8") as fh:
        fh.write("cluster\tsupercluster\tncells\n")
        for c, s, n in zip(clusters, sc_de, ncell):
            fh.write(f"C{c}\t{s}\t{int(n)}\n")
    # validation: canonical markers should peak in the expected supercluster
    gi = {g: i for i, g in enumerate(genes)}
    for g in ("P2RY12", "GFAP", "MOBP", "PVALB", "SST", "SLC17A7", "DRD1", "TH", "SLC6A4", "PDGFRA"):
        if g in gi:
            print(g, "->", superc[int(np.argmax(S[gi[g]]))])
    print(len(keep), "genes;", len(superc), "superclusters")


if __name__ == "__main__" and len(sys.argv) == 1:
    main()


def especificidad():
    """Skene et al. 2018 / Bryois et al. 2020 approach: specificity = expression in a cell type / summed expression across cell types;
    the top 10% most specific genes of each cell type form a gene set for MAGMA competitive gene-set analysis."""
    lab = etiquetas()
    sym2id = dict(l.split("\t") for l in (OUT / "symbol_entrez.tsv").read_text(encoding="utf-8").splitlines())
    f = h5py.File(LOOM, "r")
    genes = [g.decode() if isinstance(g, bytes) else str(g) for g in f["row_attrs"]["Gene"][:]]
    clusters = f["col_attrs"]["Clusters"][:].astype(int); ncell = f["col_attrs"]["NCells"][:].astype(float)
    X = f["matrix"][:].astype(np.float64)
    sc_de = np.array([lab.get(int(c), "Unlabelled") for c in clusters])
    superc = sorted(set(sc_de) - {"Unlabelled"})
    S = np.column_stack([(X[:, sc_de == s] * ncell[sc_de == s]).sum(1) / ncell[sc_de == s].sum() for s in superc])
    mejor = {}
    for i, g in enumerate(genes):
        if g in sym2id and X[i].max() > 0:
            e = sym2id[g]
            if e not in mejor or X[i].sum() > X[mejor[e]].sum():
                mejor[e] = i
    filas = sorted(mejor.items(), key=lambda t: t[1])
    for nombre, M, cols in (("supercluster", S, superc), ("cluster", X, [f"C{c}" for c in clusters])):
        Mk = M[[i for _, i in filas]]
        esp = Mk / Mk.sum(1, keepdims=True)
        expresado = Mk > 0
        with open(OUT / f"siletti_{nombre}_top10_sets.txt", "w") as fh:
            for j, c in enumerate(cols):
                ok = expresado[:, j]
                corte = np.quantile(esp[ok, j], 0.9)
                ids = [filas[k][0] for k in np.where(ok & (esp[:, j] >= corte))[0]]
                fh.write(c.replace(" ", "_").replace("-", "_").replace("/", "_").replace(",", "") + " " + " ".join(ids) + "\n")
    print("specificity sets written")


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "especificidad":
    especificidad()
