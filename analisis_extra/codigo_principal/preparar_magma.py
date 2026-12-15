"""Project 09 — writes the MAGMA SNP p-value file (rsid, p, N) from the PGC MDD 2025 European summary statistics (no 23andMe)."""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))

import gzip
from pathlib import Path

RAIZ = Path(DATA_DIR)
G = RAIZ / "datos_proyectos" / "09_gwas"
OUT = Path(__file__).parent / "salidas"


def main():
    n = 0
    with gzip.open(G / "pgc-mdd2025_no23andMe_eur_v3-49-24-11_formatted.tsv.gz", "rt") as fi, open(OUT / "mdd2025_eur_pval.txt", "w") as fo:
        cab = fi.readline().lstrip("#").rstrip("\n").split("\t")
        i_snp, i_p, i_n = cab.index("rsid"), cab.index("p_value"), cab.index("n")
        fo.write("SNP\tP\tN\n")
        for linea in fi:
            c = linea.rstrip("\n").split("\t")
            if c[i_snp].startswith("rs"):
                fo.write(f"{c[i_snp]}\t{c[i_p]}\t{c[i_n]}\n"); n += 1
    print(n, "SNPs")


if __name__ == "__main__":
    main()
