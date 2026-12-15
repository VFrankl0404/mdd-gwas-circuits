"""Project 09 — writes MAGMA input files for gene-property and gene-set analyses.

- salidas/ahba_dk_covar.txt: Entrez ID + AHBA expression in each of the 68 Desikan-Killiany regions + average (gene-property analysis,
  conditioned on the average as in Watanabe et al. 2017 / FUMA).
- salidas/stress_sets.txt: curated stress-system gene sets (Entrez IDs) for competitive gene-set analysis.
Gene symbols are mapped to Entrez IDs with the MAGMA NCBI37.3 gene location file.
"""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))

import sys
from pathlib import Path

import numpy as np

AQUI = Path(__file__).parent
sys.path.insert(0, _os.path.join(REPO_DIR, "analisis_extra/comun"))
import analisis as A  # noqa: E402

OUT = AQUI / "salidas"
LOC = A.RAIZ / "datos_proyectos" / "09_gwas" / "magma" / "NCBI37.3.gene.loc"
SETS = {
    "Glucocorticoid receptor signalling": ["NR3C1", "NR3C2", "FKBP5", "FKBP4", "SGK1", "TSC22D3", "HSD11B1", "HSD11B2", "PER1", "KLF9", "DUSP1", "ZBTB16", "NFKBIA", "CRISPLD2"],
    "HPA axis / CRF system": ["CRH", "CRHR1", "CRHR2", "CRHBP", "POMC", "AVP", "AVPR1A", "AVPR1B", "MC2R", "STAR", "CYP11A1", "CYP11B1", "CYP17A1", "CYP21A2", "NR5A1"],
    "Monoamine signalling": ["SLC6A4", "TPH2", "HTR1A", "HTR1B", "HTR2A", "HTR2C", "MAOA", "COMT", "SLC6A3", "SLC6A2", "TH", "DBH", "DRD1", "DRD2", "ADRA2A"],
    "Interneuron markers": ["PVALB", "SST", "VIP", "GAD1", "GAD2", "LHX6", "NPY", "CCK", "RELN", "CALB2"],
    "Neurotrophic and synaptic plasticity": ["BDNF", "NTRK2", "CREB1", "ARC", "EGR1", "FOS", "HOMER1", "DLG4", "SYN1", "SYP", "GRIN2A", "GRIN2B", "GRIA1", "CAMK2A"],
    "Inflammation (cytokine receptors, microglia)": ["IL1B", "IL1R1", "IL6", "IL6R", "IL6ST", "TNF", "TNFRSF1A", "P2RY12", "CX3CR1", "TREM2", "AIF1", "CSF1R", "TMEM119", "TSPO"],
}


def main():
    sym2id = {}
    for linea in open(LOC):
        c = linea.split()
        sym2id.setdefault(c[5], c[0])
    genes, M, _, _ = A.ahba()
    filas = [(sym2id[g], M[:, i]) for i, g in enumerate(genes) if g in sym2id]
    with open(OUT / "ahba_dk_covar.txt", "w") as fh:
        fh.write("GENE " + " ".join(r.replace("_", "") for r in A.REGIONES) + " Average\n")
        for gid, v in filas:
            fh.write(gid + " " + " ".join(f"{x:.5f}" for x in v) + f" {np.mean(v):.5f}\n")
    with open(OUT / "stress_sets.txt", "w") as fh:
        for nombre, gs in SETS.items():
            ids = [sym2id[g] for g in gs if g in sym2id]
            fh.write(nombre.replace(" ", "_").replace("/", "-").replace(",", "").replace("(", "").replace(")", "") + " " + " ".join(ids) + "\n")
    (OUT / "symbol_entrez.tsv").write_text("\n".join(f"{s}\t{i}" for s, i in sym2id.items()), encoding="utf-8")
    print(len(filas), "genes with AHBA expression;", {k: sum(g in sym2id for g in v) for k, v in SETS.items()})


if __name__ == "__main__":
    main()
