"""Project 09 final: selection-bias calibration for cluster-level S-LDSC.
The 18/51 tested clusters were selected by MAGMA on the same GWAS, so S-LDSC on them is not an independent replication. As a reference
rate, the same S-LDSC pipeline is applied to clusters NOT selected by MAGMA (primary specification q >= 0.05): a random sample (fixed seed)
of 30 neuronal and 15 non-neuronal clusters, using the same top-10% primary-specification gene sets and the same all-atlas-genes control.
Outputs in ./sets, sets.list, sets_manifest.csv."""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))
import csv
from pathlib import Path
import numpy as np, pandas as pd
from statsmodels.stats.multitest import multipletests
AQ = Path(__file__).parent; OUT = AQ / "sets"; OUT.mkdir(exist_ok=True)
ORIG = Path(_os.path.join(REPO_DIR, "analisis_extra/datos_entrada_copia"))
REV = Path(_os.path.join(DATA_DIR, "revision_profunda_2026-11-17/09/estadistica/magma"))
NO_NEURO = {"Astrocyte", "Bergmann glia", "Committed oligodendrocyte precursor", "Ependymal", "Fibroblast", "Microglia", "Oligodendrocyte",
            "Oligodendrocyte precursor", "Vascular", "Choroid plexus"}
AMBIG = {"Miscellaneous", "Unlabelled", "Splatter"}
t = pd.read_csv(ORIG / "mdd2025_siletti_cluster_top10.gsa.out.txt", sep=r"\s+", comment="#")
t["q"] = multipletests(t["P"], method="fdr_bh")[1]
lab = pd.read_csv(ORIG / "siletti_cluster_labels.tsv", sep="\t").set_index("cluster")
t["clase"] = lab.loc[t.VARIABLE, "supercluster"].values
no_sel = t[t.q >= 0.05]
rng = np.random.default_rng(20261214)
neu = no_sel[~no_sel.clase.isin(NO_NEURO | AMBIG)]; glia = no_sel[no_sel.clase.isin(NO_NEURO)]
pick = [("neuronal", c) for c in rng.choice(neu.VARIABLE.values, 30, replace=False)] + \
       [("non_neuronal", c) for c in rng.choice(glia.VARIABLE.values, 15, replace=False)]
S = {l.split()[0]: l.split()[1:] for l in open(ORIG / "siletti_cluster_top10_sets.txt") if l.strip()}
rows = []
for fam, c in pick:
    n = f"CAL_{c}"; (OUT / f"{n}.txt").write_text("\n".join(S[c]) + "\n"); rows.append((n, fam, c, len(S[c])))
todos = [l.strip() for l in open(REV / "inputs" / "atlas_genes.txt") if l.strip()]
(OUT / "CONTROL_atlas_all_genes.txt").write_text("\n".join(todos) + "\n")
with open(AQ / "sets_manifest.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["annotation", "family", "cluster", "n_genes"]); w.writerows(rows)
(AQ / "sets.list").write_text("\n".join([r[0] for r in rows] + ["CONTROL_atlas_all_genes"]) + "\n", newline="\n")  # LF: read by bash in WSL
print(len(rows), "calibration sets; eligible neuronal", len(neu), "non-neuronal", len(glia))
