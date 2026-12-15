"""Statistics review, project 09 - step 3: light MAGMA gene-set / gene-property reruns from the archived gene-level .raw file.
No new gene analysis; each run reuses mdd2025_genes.genes.raw (19,132 genes). Outputs in ../magma/runs/."""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../.."))
import subprocess, sys
from pathlib import Path

MAGMA = _os.path.join(DATA_DIR, "datos_proyectos/09_gwas/magma/magma.exe")
S09 = Path(_os.path.join(DATA_DIR, "resultados/09_codigo/salidas"))
RAW = str(S09 / "mdd2025_genes.genes.raw")
RAW10 = str(S09 / "mdd2025_genes_w10.genes.raw")
BASE = Path(__file__).parents[1]
IN = BASE / "magma" / "inputs"; RUN = BASE / "magma" / "runs"; RUN.mkdir(parents=True, exist_ok=True)
MHC = str(BASE / "salidas" / "mhc_genes_25_34Mb.txt")
(IN / "drd2.txt").write_text("1813\n")


def magma(out, *args, raw=RAW):
    if (RUN / f"{out}.gsa.out").exists() or (RUN / f"{out}.gsa.out.txt").exists():
        print("skip", out, flush=True); return
    cmd = [MAGMA, "--gene-results", raw, *args, "--out", str(RUN / out)]
    print(" ".join(cmd[1:]), flush=True)
    r = subprocess.run(cmd, cwd=str(RUN), capture_output=True, text=True)
    if r.returncode != 0:
        print("FAILED", out, r.stdout[-800:], r.stderr[-800:], flush=True)


SETS = lambda f: ["--set-annot", str(IN / f)]
runs = [
    # (1) specificity threshold and normalisation
    ("cl_top05", SETS("cluster_top05.txt")), ("cl_top20", SETS("cluster_top20.txt")), ("cl_cpm10", SETS("cluster_cpm_top10.txt")),
    ("sc_top05", SETS("supercluster_top05.txt")), ("sc_top20", SETS("supercluster_top20.txt")), ("sc_cpm10", SETS("supercluster_cpm_top10.txt")),
    ("cl_deciles", ["--gene-covar", str(IN / "cluster_deciles_covar.txt"), "--model", "direction=greater"]),
    ("sc_deciles", ["--gene-covar", str(IN / "supercluster_deciles_covar.txt"), "--model", "direction=greater"]),
    # (2) gene universe restricted to genes present in the atlas
    ("cl_top10_atlasuniverse", SETS("cluster_top10.txt") + ["--settings", f"gene-include={IN / 'atlas_genes.txt'}"]),
    ("sc_top10_atlasuniverse", SETS("supercluster_top10.txt") + ["--settings", f"gene-include={IN / 'atlas_genes.txt'}"]),
    # (3) MHC (chr6:25-34 Mb, GRCh37) excluded
    ("cl_top10_noMHC", SETS("cluster_top10.txt") + ["--settings", f"gene-exclude={MHC}"]),
    ("sc_top10_noMHC", SETS("supercluster_top10.txt") + ["--settings", f"gene-exclude={MHC}"]),
    ("ahba_noMHC", ["--gene-covar", str(S09 / "ahba_dk_covar.txt"), "--model", "direction=greater", "condition-hide=Average", "--settings", f"gene-exclude={MHC}"]),
    ("stress_noMHC", ["--set-annot", str(S09 / "stress_sets.txt"), "--settings", f"gene-exclude={MHC}"]),
    # (4) stress sets without DRD2 (single strong gene in the monoamine set)
    ("stress_noDRD2", ["--set-annot", str(S09 / "stress_sets.txt"), "--settings", f"gene-exclude={IN / 'drd2.txt'}"]),
    # (5) regional top-10% sets (same sets as S-LDSC) for a like-for-like MAGMA vs S-LDSC comparison
    ("ahba_region_top10", ["--set-annot", str(S09 / "ahba_region_top10_sets.txt")]),
    # (6) conditional analyses among the 18 FDR-significant clusters and on a pan-neuronal set
    ("sig18_jointpairs", SETS("sig18_top10_plus_pan.txt") + ["--model", "joint-pairs"]),
    ("sig18_cond_pan", SETS("sig18_top10_plus_pan.txt") + ["--model", "condition=pan_neuronal"]),
    ("pan_alone", SETS("pan_neuronal.txt")),
    # (7) +-10 kb window: cluster sets
    ("cl_top10_w10", SETS("cluster_top10.txt"), RAW10),
]
for r in runs:
    magma(r[0], *r[1], **({"raw": r[2]} if len(r) > 2 else {}))

# all 461 clusters conditioned on the pan-neuronal set
allp = IN / "cluster_top10_plus_pan.txt"
allp.write_text((IN / "cluster_top10.txt").read_text() + (IN / "pan_neuronal.txt").read_text())
magma("cl_top10_cond_pan", "--set-annot", str(allp), "--model", "condition=pan_neuronal")


# (8) forward stepwise conditional selection among the 18 significant clusters
def leer(out):
    f = RUN / f"{out}.gsa.out.txt"
    L = [l.split() for l in open(f) if not l.startswith("#")]
    cab = L[0]; return {d["VARIABLE"]: float(d["P"]) for d in (dict(zip(cab, c)) for c in L[1:]) if d["P"] != "NA"}


sig18 = IN / "sig18_only.txt"
sig18.write_text("".join(l for l in open(IN / "sig18_top10_plus_pan.txt") if not l.startswith("pan_neuronal")))
sel = []; log = []
for paso in range(10):
    out = f"step{paso}"
    magma(out, "--set-annot", str(sig18), *(["--model", "condition=" + ",".join(sel)] if sel else []))
    p = {k: v for k, v in leer(out).items() if k not in sel}
    if not p:
        break
    k, v = min(p.items(), key=lambda t: t[1])
    log.append(f"step {paso}: conditioned on {sel or 'none'} -> best {k} p={v:.3g}; remaining with p<0.05: {sum(x < 0.05 for x in p.values())}/{len(p)}")
    print(log[-1], flush=True)
    if v >= 0.05:
        break
    sel.append(k)
(BASE / "salidas" / "03_stepwise.txt").write_text("\n".join(log) + f"\nselected: {sel}\n")
print("DONE", flush=True)
