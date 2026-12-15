"""Project 09, final submission (15-Dec-2026): gene sets for cluster-level S-LDSC.
Families: (a) the 18 clusters with MAGMA q < 0.05 in the primary specification (top-10% specificity, unnormalised means);
(b) the clusters with MAGMA q < 0.05 after per-cluster CPM scaling (Bryois et al. 2020 convention), using their CPM top-10% sets.
Control annotation: all Entrez genes present (expressed) in the Siletti cluster-level atlas (Finucane et al. 2018 'all genes' control).
Read-only inputs from the archived analysis folders; outputs in ./sets."""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))
import csv
from pathlib import Path
import pandas as pd
from statsmodels.stats.multitest import multipletests

AQUI = Path(__file__).parent
ORIG = Path(_os.path.join(REPO_DIR, "analisis_extra/datos_entrada_copia"))
REV = Path(_os.path.join(DATA_DIR, "revision_profunda_2026-11-17/09/estadistica/magma"))
OUT = AQUI / "sets"; OUT.mkdir(exist_ok=True)

def leer_sets(f):
    return {l.split()[0]: l.split()[1:] for l in open(f) if l.strip()}

def gsa(f):
    t = pd.read_csv(f, sep=r"\s+", comment="#")
    t["q"] = multipletests(t["P"], method="fdr_bh")[1]
    return t

raw = gsa(ORIG / "mdd2025_siletti_cluster_top10.gsa.out.txt")
sig_raw = list(raw.loc[raw.q < 0.05].sort_values("P")["VARIABLE"])
cpm = gsa(REV / "runs" / "cl_cpm10.gsa.out.txt")
sig_cpm = list(cpm.loc[cpm.q < 0.05].sort_values("P")["VARIABLE"])
print("raw sig:", len(sig_raw), sig_raw)
print("cpm sig:", len(sig_cpm), "overlap with raw:", len(set(sig_raw) & set(sig_cpm)))
S_raw = leer_sets(ORIG / "siletti_cluster_top10_sets.txt")
S_cpm = leer_sets(REV / "inputs" / "cluster_cpm_top10.txt")
nombres = []
for c in sig_raw:
    n = f"RAW_{c}"; (OUT / f"{n}.txt").write_text("\n".join(S_raw[c]) + "\n"); nombres.append((n, "raw", c, len(S_raw[c])))
for c in sig_cpm:
    n = f"CPM_{c}"; (OUT / f"{n}.txt").write_text("\n".join(S_cpm[c]) + "\n"); nombres.append((n, "cpm", c, len(S_cpm[c])))
todos = [l.strip() for l in open(REV / "inputs" / "atlas_genes.txt") if l.strip()]
(OUT / "CONTROL_atlas_all_genes.txt").write_text("\n".join(todos) + "\n")
with open(AQUI / "sets_manifest.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["annotation", "family", "cluster", "n_genes"]); w.writerows(nombres)
    w.writerow(["CONTROL_atlas_all_genes", "control", "", len(todos)])
(AQUI / "sets.list").write_text("\n".join([n for n, *_ in nombres] + ["CONTROL_atlas_all_genes"]) + "\n")
print(len(nombres), "test sets; control genes:", len(todos))
