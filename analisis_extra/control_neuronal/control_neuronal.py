"""Project 09, final submission (15-Dec-2026): does the posterior regional map of depression risk genes reflect neuronal density?
Marker-based deconvolution proxy (as in imaging-transcriptomic cell-type decoding): a regional neuronal index = mean, across the
pan-neuronal genes of the Siletti atlas (top 10% neuron-vs-non-neuron specificity; defined in the 17-Nov review), of each gene's
AHBA expression z-scored across the 68 Desikan-Killiany regions. Three checks:
 (1) Spearman correlation between the regional MAGMA beta map and the neuronal index (10,000 spins; variogram surrogates);
 (2) MAGMA gene-property models re-run after regressing the neuronal index out of every gene's regional profile (residual + gene mean);
 (3) MAGMA gene-property models re-run with the original covariates but excluding the pan-neuronal genes.
Inputs are read-only (archived project files); outputs are written here."""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))
import json, subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd

AQUI = Path(__file__).parent
BR = Path(DATA_DIR)
sys.path.insert(0, str(BR / "resultados" / "comun"))
import analisis as A  # noqa: E402
S09 = BR / "resultados" / "09_codigo" / "salidas"
MAGMA = str(BR / "datos_proyectos" / "09_gwas" / "magma" / "magma.exe")
RAW = str(S09 / "mdd2025_genes.genes.raw")
PAN = BR / "revision_profunda_2026-11-17" / "09" / "estadistica" / "magma" / "inputs" / "pan_neuronal.txt"

sym2id = dict(l.split("\t") for l in (S09 / "symbol_entrez.tsv").read_text(encoding="utf-8").splitlines())
id2sym = {v: k for k, v in sym2id.items()}
pan_ids = PAN.read_text().split()[1:]
pan_sym = {id2sym[i] for i in pan_ids if i in id2sym}
genes, M, _, _ = A.ahba()                      # M: 68 regions x genes (SRS-normalised, mirrored)
M = np.asarray(M, dtype=np.float64)
Z = (M - M.mean(0)) / M.std(0, ddof=0)
jp = [j for j, g in enumerate(genes) if g in pan_sym]
indice = np.nanmean(Z[:, jp], 1)
print("pan-neuronal genes with AHBA data:", len(jp))

reg = pd.read_csv(S09 / "09_regional_magma.csv", encoding="utf-8-sig").set_index("variable")
nombres = [r.replace("_", "") for r in A.REGIONES]
beta = reg.loc[nombres, "beta"].values
rho, p_spin, n = A.p_spin(beta, indice)
p_var = A.p_smash(indice, beta, n=10000)
print(f"beta vs neuronal index: rho={rho:.3f} p_spin={p_spin:.4f} p_variogram={p_var:.4f}")
pd.DataFrame({"region": A.REGIONES, "neuronal_index": indice, "magma_beta": beta}).to_csv(AQUI / "indice_neuronal_dk.csv", index=False)

# (2) residualised covariates
X = np.column_stack([np.ones(68), indice])
coef, *_ = np.linalg.lstsq(X, M, rcond=None)
R = M - X @ coef + M.mean(0)
with open(AQUI / "ahba_dk_covar_residual_neuronal.txt", "w") as fh:
    fh.write("GENE " + " ".join(nombres) + " Average\n")
    for j, g in enumerate(genes):
        if g in sym2id:
            fh.write(sym2id[g] + " " + " ".join(f"{x:.5f}" for x in R[:, j]) + f" {R[:, j].mean():.5f}\n")
(AQUI / "excluir_pan_neuronal.txt").write_text("\n".join(pan_ids) + "\n")

def magma(out, *args):
    r = subprocess.run([MAGMA, "--gene-results", RAW, *args, "--out", str(AQUI / out)], capture_output=True, text=True)
    if r.returncode:
        print(r.stdout[-1500:], r.stderr[-1500:]); raise SystemExit(1)

magma("ahba_residual_neuronal", "--gene-covar", str(AQUI / "ahba_dk_covar_residual_neuronal.txt"), "--model", "direction=greater", "condition-hide=Average")
magma("ahba_sin_pan_neuronal", "--gene-covar", str(S09 / "ahba_dk_covar.txt"), "--model", "direction=greater", "condition-hide=Average",
      "--settings", f"gene-exclude={AQUI / 'excluir_pan_neuronal.txt'}")

def leer(f):
    t = pd.read_csv(f, sep=r"\s+", comment="#"); t["q"] = A.fdr(t["P"].values); return t.set_index("VARIABLE")

res = {"pan_neuronal_genes_ahba": len(jp), "beta_vs_neuronal_index": {"rho": rho, "p_spin": p_spin, "p_variogram": p_var},
       "neuronal_index_vs_regions_top": sorted(zip(indice.round(3).tolist(), A.REGIONES))[-8:]}
orig = leer(S09 / "mdd2025_ahba_dk.gsa.out.txt")
for tag in ("ahba_residual_neuronal", "ahba_sin_pan_neuronal"):
    f = AQUI / f"{tag}.gsa.out"
    t = leer(f if f.exists() else Path(str(f) + ".txt"))
    t = t.loc[nombres]
    sig = list(t.index[t.q < 0.05]); nom = list(t.index[t.P < 0.05])
    from scipy.stats import spearmanr
    r = spearmanr(t["BETA"], orig.loc[nombres, "BETA"])[0]
    res[tag] = {"n_q05": len(sig), "sig": sig, "n_nominal": len(nom), "nominal": nom, "min_q": float(t.q.min()),
                "rho_beta_vs_primary": float(r), "beta_vs_neuronal_index_rho": float(A.spearman(t["BETA"].values, indice)[0])}
    t.to_csv(AQUI / f"{tag}_fdr.csv")
json.dump(res, open(AQUI / "control_neuronal_resultados.json", "w"), indent=1, default=str)
print(json.dumps(res, indent=1, default=str))
