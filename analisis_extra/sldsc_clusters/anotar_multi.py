"""Thin multi-column S-LDSC annotation for one chromosome (adapted from anotar_conjunto.py of project 09).
A SNP is annotated 1 for a set if it lies within `ventana` bp of any gene of that set (equivalent to make_annot.py
--gene-set-file --gene-coord-file --windowsize). One column per set, in the order of sets.list. Python 2.7/3.
Uso: python anotar_multi.py sets.list sets_dir gene_coord.txt bim ventana salida.annot.gz"""
import gzip
import sys
import numpy as np
import pandas as pd

lista, sdir, coords, bim, ventana, salida = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), sys.argv[6]
nombres = [l.strip() for l in open(lista) if l.strip()]
gc = pd.read_csv(coords, sep="\t", dtype={"GENE": str})
b = pd.read_csv(bim, sep=r"\s+", header=None, usecols=[0, 3], names=["CHR", "BP"])
chrom = b["CHR"].iloc[0]
gc = gc[gc["CHR"].astype(str) == str(chrom)]
pos = b["BP"].values
cols = []
for n in nombres:
    genes = set(l.strip() for l in open(sdir + "/" + n + ".txt") if l.strip())
    g = gc[gc["GENE"].isin(genes)]
    anot = np.zeros(len(b), dtype=np.int8)
    if len(g):
        ini = np.maximum(g["START"].values - ventana, 0); fin = g["END"].values + ventana
        o = np.argsort(ini); ini, fin = ini[o], fin[o]
        mi, mf = [ini[0]], [fin[0]]
        for a, z in zip(ini[1:], fin[1:]):
            if a <= mf[-1]:
                mf[-1] = max(mf[-1], z)
            else:
                mi.append(a); mf.append(z)
        mi, mf = np.array(mi), np.array(mf)
        k = np.searchsorted(mi, pos, side="right") - 1
        dentro = (k >= 0) & (pos <= mf[np.clip(k, 0, None)])
        anot[dentro] = 1
    cols.append(anot)
A = np.column_stack(cols)
with gzip.open(salida, "wb") as f:
    f.write(("\t".join(nombres) + "\n").encode())
    for fila in A:
        f.write(("\t".join(map(str, fila)) + "\n").encode())
sys.stdout.write("chr %s: %d SNPs, annotated fraction per set min %.3f max %.3f\n" % (chrom, len(b), A.mean(0).min(), A.mean(0).max()))
