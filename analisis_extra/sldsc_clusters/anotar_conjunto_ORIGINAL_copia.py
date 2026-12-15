"""Thin S-LDSC annotation for one gene set and chromosome, equivalent to ldsc/make_annot.py --gene-set-file --gene-coord-file
--windowsize (a SNP is annotated 1 if it lies within `ventana` bp of any gene of the set), written without BEDTools.
Python 2.7/3 compatible (runs in the ldsc environment).
Uso: python anotar_conjunto.py genes.txt gene_coord.txt bim ventana salida.annot.gz"""
import gzip
import sys

import numpy as np
import pandas as pd

conjunto, coords, bim, ventana, salida = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
genes = set(l.strip() for l in open(conjunto) if l.strip())
gc = pd.read_csv(coords, sep="\t", dtype={"GENE": str})
b = pd.read_csv(bim, sep=r"\s+", header=None, usecols=[0, 3], names=["CHR", "BP"])
chrom = b["CHR"].iloc[0]
g = gc[(gc["GENE"].isin(genes)) & (gc["CHR"].astype(str) == str(chrom))]
ini = np.maximum(g["START"].values - ventana, 0)
fin = g["END"].values + ventana
anot = np.zeros(len(b), dtype=int)
if len(ini):
    orden = np.argsort(ini)
    ini, fin = ini[orden], fin[orden]
    # merge overlapping intervals
    mi, mf = [ini[0]], [fin[0]]
    for a, z in zip(ini[1:], fin[1:]):
        if a <= mf[-1]:
            mf[-1] = max(mf[-1], z)
        else:
            mi.append(a); mf.append(z)
    mi, mf = np.array(mi), np.array(mf)
    pos = b["BP"].values
    k = np.searchsorted(mi, pos, side="right") - 1
    dentro = (k >= 0) & (pos <= mf[np.clip(k, 0, None)])
    anot[dentro] = 1
with gzip.open(salida, "wb") as f:
    f.write(("ANNOT\n" + "\n".join(map(str, anot)) + "\n").encode())
