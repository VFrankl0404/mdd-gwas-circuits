"""Split a multi-annotation LD-score output (prefix.CHR.l2.ldscore.gz, .l2.M, .l2.M_5_50) into one file set per annotation,
so that each annotation can be listed in an --h2-cts .ldcts file (Python 2.7/3).
Uso: python separar_ldscores.py multi_prefix chr out_dir"""
import sys
import pandas as pd
pref, chrom, outd = sys.argv[1], sys.argv[2], sys.argv[3]
L = pd.read_csv("%s.%s.l2.ldscore.gz" % (pref, chrom), sep="\t", compression="gzip")
anots = [c for c in L.columns if c not in ("CHR", "SNP", "BP")]
M = open("%s.%s.l2.M" % (pref, chrom)).read().split()
M5 = open("%s.%s.l2.M_5_50" % (pref, chrom)).read().split()
assert len(M) == len(anots) == len(M5)
for i, c in enumerate(anots):
    n = c[:-2] if c.endswith("L2") else c
    sub = L[["CHR", "SNP", "BP", c]].rename(columns={c: "L2"})
    sub.to_csv("%s/%s.%s.l2.ldscore.gz" % (outd, n, chrom), sep="\t", index=False, compression="gzip")
    open("%s/%s.%s.l2.M" % (outd, n, chrom), "w").write(M[i] + "\n")
    open("%s/%s.%s.l2.M_5_50" % (outd, n, chrom), "w").write(M5[i] + "\n")
print("chr", chrom, len(anots), "annotations split")
