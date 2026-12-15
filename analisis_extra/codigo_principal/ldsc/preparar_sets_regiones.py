"""Project 09 — regional gene sets for S-LDSC: for each of the 34 Desikan-Killiany regions (left and right averaged), the 10% of genes
with the highest relative AHBA expression (regional value minus the mean across regions, same normalised matrix as the MAGMA
gene-property analysis). Output: ../salidas/ahba_region_top10_sets.txt (Entrez IDs) and gene_coord_entrez.txt for make_annot."""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../.."))

import sys
from pathlib import Path

import numpy as np

AQUI = Path(__file__).parent
sys.path.insert(0, _os.path.join(REPO_DIR, "analisis_extra/comun"))
import analisis as A  # noqa: E402

S = AQUI.parent / "salidas"
LOC = A.RAIZ / "datos_proyectos" / "09_gwas" / "magma" / "NCBI37.3.gene.loc"


def main():
    sym2id = dict(l.split("\t") for l in (S / "symbol_entrez.tsv").read_text(encoding="utf-8").splitlines())
    genes, M, _, _ = A.ahba()
    regiones = sorted({r[:-2] for r in A.REGIONES})
    # M is regions x genes; average homologous left/right regions, then centre each gene across regions
    B = np.vstack([(M[A.REGIONES.index(f"{r}_L")] + M[A.REGIONES.index(f"{r}_R")]) / 2 for r in regiones])
    rel = B - B.mean(0, keepdims=True)
    ok = [i for i, g in enumerate(genes) if g in sym2id]
    with open(S / "ahba_region_top10_sets.txt", "w") as fh:
        for j, r in enumerate(regiones):
            corte = np.quantile(rel[j, ok], 0.9)
            fh.write(f"DK_{r} " + " ".join(sym2id[genes[i]] for i in ok if rel[j, i] >= corte) + "\n")
    with open(S / "gene_coord_entrez.txt", "w") as fh:
        fh.write("GENE\tCHR\tSTART\tEND\n")
        for l in open(LOC):
            c = l.split()
            if c[1].isdigit():
                fh.write(f"{c[0]}\t{c[1]}\t{c[2]}\t{c[3]}\n")
    print(len(regiones), "regional sets;", len(ok), "genes")


if __name__ == "__main__":
    main()
