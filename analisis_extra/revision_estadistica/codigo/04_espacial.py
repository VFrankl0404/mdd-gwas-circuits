"""Statistics review, project 09 - step 4: spatial-correspondence checks (read-only on project files).
(a) MAGMA regional beta vs ENIGMA maps using the left hemisphere only (AHBA expression is mirrored, so 68 values are not independent);
(b) critical |rho| under the spin null (what correlation could have been detected);
(c) gene-set null for the mean-expression map of the Bonferroni genes using the SAME statistic as the observed one
    (rho of the mean z-scored map with the ENIGMA map), with random gene sets of equal size, unmatched and matched on gene size.
Output: ../salidas/04_espacial.json"""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../.."))
import csv, json, sys
from pathlib import Path
import numpy as np

sys.path.insert(0, _os.path.join(REPO_DIR, "analisis_extra/comun"))
import analisis as A  # noqa: E402

P = Path(_os.path.join(DATA_DIR, "manuscritos/ARTICULOS/09 - Genes de riesgo GWAS y circuitos/2_PROYECTO/codigo_y_datos/salidas"))
OUT = Path(__file__).parents[1] / "salidas"
perms = A.permutaciones_spin()
reg = {r["variable"]: float(r["beta"]) for r in csv.DictReader(open(P / "09_regional_magma.csv", encoding="utf-8-sig"))}
beta = np.array([reg[r.replace("_", "")] for r in A.REGIONES])
E = A.enigma()
maps = {"MDD adults thickness": E["MDD_GROSOR"], "MDD adolescents thickness": E["MDDADOL_GROSOR"], "MDD recurrent thickness": E["MDDREC_GROSOR"], "MDD adults area": E["MDD_AREA"]}
L = np.array([r.endswith("_L") for r in A.REGIONES]); nL = int(L.sum())
permL = perms[:, :nL]
assert permL.max() < nL
R = {"left_only": {}, "both": {}}
rng = np.random.default_rng(11)
for k, v in maps.items():
    r, n = A.spearman(beta[L], v[L])
    nul = np.array([A.spearman(beta[L], v[L][p])[0] for p in permL])
    R["left_only"][k] = {"rho": r, "n": n, "p_spin": float((1 + np.sum(np.abs(nul) >= abs(r))) / (1 + len(nul))), "crit_abs_rho_95": float(np.quantile(np.abs(nul), 0.95))}
    r2, _ = A.spearman(beta, v)
    nul2 = np.array([A.spearman(beta, v[p])[0] for p in perms])
    R["both"][k] = {"rho": r2, "p_spin": float((1 + np.sum(np.abs(nul2) >= abs(r2))) / (1 + len(nul2))), "crit_abs_rho_95": float(np.quantile(np.abs(nul2), 0.95))}
# (c) gene-set null with the observed statistic
gs, M, _, _ = A.ahba()
sig = [r["symbol"] for r in csv.DictReader(open(P / "09_bonferroni_genes.csv", encoding="utf-8-sig"))]
gi = {g: i for i, g in enumerate(gs)}
idx = np.array([gi[s] for s in sig if s in gi])
Z = (M - M.mean(0)) / M.std(0)
ok = np.isfinite(Z).all(0)
y = E["MDD_GROSOR"]
obs = A.spearman(Z[:, idx].mean(1), y)[0]
# gene size (number of SNPs) for matching, from the MAGMA gene output
id2sym = {}
for l in open(_os.path.join(DATA_DIR, "datos_proyectos/09_gwas/magma/NCBI37.3.gene.loc")):
    c = l.split(); id2sym[c[0]] = c[5]
nsnp = {}
for l in list(open(P / "mdd2025_genes.genes.out.txt"))[1:]:
    c = l.split(); nsnp[id2sym.get(c[0], c[0])] = int(c[4])
pool = np.array([i for i, g in enumerate(gs) if ok[i] and g in nsnp])
sz = np.array([nsnp[gs[i]] for i in pool]); dec = np.digitize(sz, np.quantile(sz, np.arange(0.1, 1, 0.1)))
pos = {i: k for k, i in enumerate(pool)}
idx = np.array([i for i in idx if i in pos])
by = {d: pool[dec == d] for d in range(10)}
nul_u, nul_m = np.empty(5000), np.empty(5000)
for b in range(5000):
    nul_u[b] = A.spearman(Z[:, rng.choice(pool, len(idx), replace=False)].mean(1), y)[0]
    pick = np.concatenate([rng.choice(by[d], np.sum(dec[[pos[i] for i in idx]] == d), replace=False) for d in range(10)])
    nul_m[b] = A.spearman(Z[:, pick].mean(1), y)[0]
R["geneset_null_same_statistic"] = {"n_genes": int(len(idx)), "rho_obs": obs,
    "p_random_sets": float((1 + np.sum(np.abs(nul_u) >= abs(obs))) / 5001), "null_mean_random": float(nul_u.mean()),
    "p_size_matched": float((1 + np.sum(np.abs(nul_m) >= abs(obs))) / 5001), "null_mean_matched": float(nul_m.mean()),
    "null_sd_matched": float(nul_m.std())}
(OUT / "04_espacial.json").write_text(json.dumps(R, indent=1), encoding="utf-8")
print(json.dumps(R, indent=1))
