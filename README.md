# Regional, cellular and stress-pathway expression of common genetic risk for depression and its relation to cortical thinning

Code and derived results for the manuscript:

> Virto-Farfán CH, Váscones-Román FF, Tafet GE. Regional, cellular and stress-pathway expression of common genetic risk for depression and its relation to cortical thinning.

**Status:** Manuscript submitted to *Molecular Psychiatry*; under review. The article reference and the Zenodo DOI will be added on publication.

Where common genetic risk for depression is expressed: MAGMA gene-property and gene-set analyses and cluster-level stratified LD score regression (S-LDSC) of the PGC depression GWAS against regional (Allen Human Brain Atlas) and cellular (Human Brain Cell Atlas) expression, with neuronal-composition controls and a selection-bias calibration.

Corresponding author: Carlos Hesed Virto Farfán, Centro de Investigación en Neurociencias (CENEURO), Universidad Andina del Cusco, Cusco, Peru (hesedvirto@gmail.com).

## Contents

| Path | Content |
|---|---|
| `analisis_extra` | Analysis and figure scripts, with their outputs (`salidas/`) and small input tables. (171 files) |
| `CITATION.cff` | How to cite this repository. |
| `figuras` | Final figures of the article (PNG, and PDF where available). (8 files) |
| `LICENSE` | MIT licence (code). |
| `LICENSE-DATA.md` | Licences of the derived data and figures. |
| `requirements.txt` | Python packages and versions used. |

Folder names keep the authors' working layout (Spanish), so that the relative paths inside the scripts still work: `analisis_extra` = analyses and figures of the final submission; `salidas` = outputs; `figuras` = figures; `datos_entrada`/`datos_entrada_copia` = small input tables produced by earlier steps of the pipeline; `codigo_original`/`codigo_original_copia`/`codigo_copiado`/`codigo_base` = scripts of the original analysis; `comun` = shared helper library (Desikan–Killiany regions, spatial nulls, FDR).

### Scripts (in running order)

| Script | Purpose |
|---|---|
| `analisis_extra/control_neuronal/control_neuronal.py` | Project 09, final submission (15-Dec-2026): does the posterior regional map of depression risk genes reflect neuronal density? Marker-based deconvolution proxy (as in imaging-transcriptomic cell-type decoding): a regional neuronal… |
| `analisis_extra/sldsc_clusters/01_preparar_sets.py` | Project 09, final submission (15-Dec-2026): gene sets for cluster-level S-LDSC. |
| `analisis_extra/sldsc_clusters/correr_sldsc_clusters.sh` | Project 09, final submission (15-Dec-2026): cluster-level stratified LD score regression (adapted copy of correr_sldsc.sh). |
| `analisis_extra/sldsc_clusters/02_resumir.py` | Summarise cluster-level S-LDSC: FDR within each family (18 primary-specification clusters; 51 CPM clusters), joined with MAGMA results. |
| `analisis_extra/sldsc_calibracion/01_preparar_calibracion.py` | Project 09 final: selection-bias calibration for cluster-level S-LDSC. |
| `analisis_extra/sldsc_calibracion/correr_sldsc_calibracion.sh` | Project 09, final submission (15-Dec-2026): selection-bias calibration of cluster-level S-LDSC (copy of ../sldsc_clusters/correr_sldsc_clusters.sh; only output names changed). |
| `analisis_extra/sldsc_calibracion/02_resumir_calibracion.py` | Summarise the selection-bias calibration: S-LDSC on 45 clusters NOT selected by MAGMA (30 neuronal, 15 non-neuronal), compared with the 18 MAGMA-selected clusters (same gene-set definition, same control). |
| `analisis_extra/figuras_codigo/fig1_regional.py` | Figure 1 (final): (a) regional MAGMA gene-property map (-log10 p; regenerated surface panels reused from the archived figure, viridis, colour-blind safe), (b) regional beta vs adult MDD cortical-thickness effect sizes, (c) regiona… |
| `analisis_extra/figuras_codigo/fig2_clases.py` | Figure 2 (final): 30 cell classes, MAGMA (top-10% specificity, primary and CPM) vs S-LDSC, as paired dot plot. |
| `analisis_extra/figuras_codigo/fig3_clusters.py` | Figure 3 (final): (a) MAGMA enrichment across 461 clusters (primary specification), coloured only for the seven classes that contain significant clusters (Okabe-Ito palette), others grey; |
| `analisis_extra/figuras_codigo/fig4_sintesis.py` | Figure 4 (final): synthesis schematic for the Discussion. |
| `analisis_extra/codigo_principal/analisis_09.py` | Project 09 — Where do depression risk genes act? Parses the MAGMA outputs and runs the spatial analyses. |
| `analisis_extra/codigo_principal/ldsc/instalar_ldsc.sh` | Project 09 — installs the official LD score regression software (github.com/bulik/ldsc, Python 2.7) in an isolated micromamba environment inside WSL (~/ldsc_env). micromamba is the official static binary from micro.mamba.pm; packa… |
| `analisis_extra/codigo_principal/ldsc/preparar_sets_regiones.py` | Project 09 — regional gene sets for S-LDSC: for each of the 34 Desikan-Killiany regions (left and right averaged), the 10% of genes with the highest relative AHBA expression (regional value minus the mean across regions, same norm… |
| `analisis_extra/codigo_principal/preparar_celulas.py` | Project 09 — cell-type expression covariates for MAGMA from the Siletti et al. 2023 human brain atlas (aggregated clusters). |
| `analisis_extra/codigo_principal/preparar_covariables.py` | Project 09 — writes MAGMA input files for gene-property and gene-set analyses. - salidas/ahba_dk_covar.txt: Entrez ID + AHBA expression in each of the 68 Desikan-Killiany regions + average (gene-property analysis, conditioned on t… |
| `analisis_extra/codigo_principal/preparar_magma.py` | Project 09 — writes the MAGMA SNP p-value file (rsid, p, N) from the PGC MDD 2025 European summary statistics (no 23andMe). |
| `analisis_extra/comun/analisis.py` | Shared helper library: Desikan–Killiany regions, input maps (ENIGMA, PET, neuromaps, AHBA), spherical-rotation and variogram nulls, expression-matched gene-set nulls, FDR and cortical-surface figures. |
| `analisis_extra/control_neuronal/correr.cmd` | Windows launcher of control_neuronal.py. |
| `analisis_extra/revision_estadistica/codigo/01_auditoria.py` | Statistics review, project 09 - step 1: recompute every reported number from the archived outputs (read-only). |
| `analisis_extra/revision_estadistica/codigo/02_preparar_sets.py` | Statistics review, project 09 - step 2: alternative cell-type gene sets for robustness checks (read-only on project files). |
| `analisis_extra/revision_estadistica/codigo/03_correr_magma.py` | Statistics review, project 09 - step 3: light MAGMA gene-set / gene-property reruns from the archived gene-level .raw file. |
| `analisis_extra/revision_estadistica/codigo/04_espacial.py` | Statistics review, project 09 - step 4: spatial-correspondence checks (read-only on project files). |
| `analisis_extra/revision_estadistica/codigo/05_resumir.py` | Statistics review, project 09 - step 5: summarise the MAGMA reruns and quantify MAGMA vs S-LDSC concordance. |
| `analisis_extra/sldsc_calibracion/03_comparacion_por_clase.py` | Additional class-wise comparisons of the selection-bias calibration requested by the statistical review. |
| `analisis_extra/sldsc_calibracion/anotar_multi.py` | Thin multi-column S-LDSC annotation for one chromosome (adapted from anotar_conjunto.py of project 09). |
| `analisis_extra/sldsc_calibracion/lanzar.cmd` | Windows launcher: runs the S-LDSC shell pipeline under WSL (Ubuntu 22.04). |
| `analisis_extra/sldsc_calibracion/separar_ldscores.py` | Split a multi-annotation LD-score output (prefix.CHR.l2.ldscore.gz, .l2.M, .l2.M_5_50) into one file set per annotation, so that each annotation can be listed in an --h2-cts .ldcts file (Python 2.7/3). |
| `analisis_extra/sldsc_clusters/anotar_conjunto_ORIGINAL_copia.py` | Thin S-LDSC annotation for one gene set and chromosome, equivalent to ldsc/make_annot.py --gene-set-file --gene-coord-file --windowsize (a SNP is annotated 1 if it lies within `ventana` bp of any gene of the set), written without … |
| `analisis_extra/sldsc_clusters/anotar_multi.py` | Thin multi-column S-LDSC annotation for one chromosome (adapted from anotar_conjunto.py of project 09). |
| `analisis_extra/sldsc_clusters/check_make_annot.sh` | Identity check: custom annotation script vs official ldsc make_annot.py (needs bedtools via pybedtools) on chromosome 22, one set. |
| `analisis_extra/sldsc_clusters/correr_sldsc_ORIGINAL_copia.sh` | Project 09 — stratified LD score regression (S-LDSC) sensitivity analysis, run inside WSL with the official ldsc (~/ldsc, ~/ldsc_env). wsl -d Ubuntu-22.04 -- bash "${DATA_DIR}/resultados/09_codigo/ldsc/correr_sldsc.sh" Design (Fin… |
| `analisis_extra/sldsc_clusters/lanzar.cmd` | Windows launcher: runs the S-LDSC shell pipeline under WSL (Ubuntu 22.04). |
| `analisis_extra/sldsc_clusters/separar_ldscores.py` | Split a multi-annotation LD-score output (prefix.CHR.l2.ldscore.gz, .l2.M, .l2.M_5_50) into one file set per annotation, so that each annotation can be listed in an --h2-cts .ldcts file (Python 2.7/3). |

`analisis_extra/codigo_principal/` holds the original pipeline (`preparar_magma.py`, `preparar_celulas.py`, `preparar_covariables.py`, `analisis_09.py`, and `ldsc/` with `instalar_ldsc.sh` and `preparar_sets_regiones.py`; the S-LDSC runner and annotation script are the `*_ORIGINAL_copia.*` files in `sldsc_clusters/`). `analisis_extra/revision_estadistica/codigo/` holds the statistical review (01–05). Not included: `informe_09.py` and `06_edits.py` (report and manuscript edits).

Scripts that only assembled the manuscript, supplement, cover letter or reference checks are not included (the manuscript is unpublished).

## What is not included

- The manuscript, supplementary material and cover letter (unpublished).
- Third-party data that can be downloaded from their providers (see *Data sources*); they are cited and linked instead.
- Participant-level or raw imaging data of any kind.
- Temporary and working files, logs and caches.
- PGC summary statistics (PGC terms prohibit redistribution), MAGMA and LDSC reference files (download from their developers).
- The AHBA-derived regional covariate matrix used by MAGMA (`ahba_dk_covar_residual_neuronal.txt`, 8 MB), which `control_neuronal.py` regenerates from the Allen data.
- The S-LDSC working files (annotations and LD scores, about 1.3 GB), regenerated by the shell scripts.
- `figuras_codigo/fig4_sintesis.py` reads its box texts from a manuscript-building module that is not distributed (manuscript unpublished); edit the texts in the script to run it.

## Requirements

- Python 3.13 (main analyses): `pip install -r requirements.txt`.
- Linux or WSL (Ubuntu 22.04) with bash for the shell scripts; LDSC (Python 2.7/3 environment of the LDSC developers) for S-LDSC.

## Configuration

The scripts originally used absolute paths of the authors' computer. They now read the location of the input data from the environment variable `DATA_DIR` (default: `data_external/` at the root of this repository, ignored by git). `REPO_DIR` is the repository root and is computed automatically.

```bash
# Linux / macOS
export DATA_DIR=/path/to/inputs
# Windows PowerShell
$env:DATA_DIR = 'D:\path\to\inputs'
```

`DATA_DIR` must reproduce the folder layout used by the authors. The scripts read these paths under `DATA_DIR`:

- `datos_proyectos/09_gwas`
- `datos_proyectos/09_gwas/magma/NCBI37.3.gene.loc`
- `datos_proyectos/09_gwas/magma/magma.exe`
- `datos_proyectos/09_gwas/siletti_agg/adult_human_20221007_Pool_Clean.agg.loom`
- `manuscritos/ARTICULOS/09 - Genes de riesgo GWAS y circuitos/2_PROYECTO/codigo_y_datos/salidas`
- `resultados/09_codigo/salidas`
- `resultados/09_codigo/salidas/09_regional_magma.csv`
- `resultados/09_codigo/salidas/09_regional_vs_maps.csv`
- `revision_profunda_2026-11-17/09/estadistica/magma`
- `revision_profunda_2026-11-17/09/estadistica/salidas`

`atlas/` holds the downloaded sources (for example `atlas/enigma/`, `atlas/_neuromaps/`, `atlas/freesurfer_icbm152/` with the fsaverage Desikan–Killiany annotation, `atlas/siletti2023/`). Paths under `resultados/` and `revision_*` are outputs of the earlier steps of the analysis (original pipeline and statistical review); where those scripts are part of this repository they are listed above, and copies of the small intermediate tables are provided in `analisis_extra/datos_entrada*/` when they were available.

The S-LDSC shell scripts run under WSL/Linux and read: `GENE_COORD` (MAGMA NCBI37 gene-location file, required), the LDSC reference panels and munged summary statistics under `~/sldsc_09/` (`ref/`, `mdd.sumstats.gz`), the LDSC environment `~/ldsc_env` and the LDSC code `~/ldsc`. Edit the variables at the top of `correr_sldsc_*.sh` if your layout differs.

The annotation scripts (`anotar_multi.py`) receive the MAGMA gene-location file through `GENE_COORD`; it is not included (MAGMA reference file, download it from the MAGMA site).

## How to reproduce

1. Create the environment(s) listed under *Requirements*.
2. Download the data sources below and place them under `DATA_DIR` (see *Configuration*).
3. Run the scripts in the order of the table above, from the folder that contains each script (for example `cd analisis_extra && python script.py`). Random seeds are fixed inside the scripts; outputs are written next to the scripts (`salidas/`) and figures to `figuras/`.
4. Compare the outputs with the tables and JSON files distributed here.

## Data sources

Download each source from its provider and cite it:

- **PGC major depression GWAS summary statistics (pgc-mdd2025_no23andMe_eur_v3-49-24-11)** — https://pgc.unc.edu/for-researchers/download-results/. Major Depressive Disorder Working Group of the Psychiatric Genomics Consortium. Trans-ancestry genome-wide study of depression identifies 697 associations implicating cell types and pharmacotherapies. Cell. 2025;188:640–652.e9. Data: https://doi.org/10.6084/m9.figshare.27061255. Terms: PGC terms of use: redistribution not allowed (not included).
- **MAGMA and its reference files (gene locations, 1000 Genomes EUR)** — https://ctg.cncr.nl/software/magma. de Leeuw CA, Mooij JM, Heskes T, Posthuma D. MAGMA: generalized gene-set analysis of GWAS data. PLoS Comput Biol. 2015;11:e1004219. Terms: MAGMA licence; reference files from the MAGMA site (not included).
- **LD score regression (S-LDSC) and reference files (1000 Genomes Phase 3 EUR, baseline v1.2, HapMap3 weights)** — https://github.com/bulik/ldsc. Finucane HK, et al. Heritability enrichment of specifically expressed genes identifies disease-relevant tissues and cell types. Nat Genet. 2018;50:621–629. Bulik-Sullivan BK, et al. LD Score regression distinguishes confounding from polygenicity in genome-wide association studies. Nat Genet. 2015;47:291–295. Terms: GPL-3.0 (software); reference files from the LDSC developers (not included).
- **Allen Human Brain Atlas (microarray)** — https://human.brain-map.org. Hawrylycz MJ, et al. An anatomically comprehensive atlas of the adult human brain transcriptome. Nature. 2012;489:391–399. https://doi.org/10.1038/nature11405. Terms: Allen Institute terms of use (non-commercial research use with citation).
- **abagen (AHBA processing)** — https://github.com/rmarkello/abagen. Markello RD, et al. Standardizing workflows in imaging transcriptomics with the abagen toolbox. eLife. 2021;10:e72129. https://doi.org/10.7554/eLife.72129. Terms: BSD-3-Clause (software).
- **Human Brain Cell Atlas v1.0 (single-nucleus RNA-seq), CZ CELLxGENE Discover** — https://cellxgene.cziscience.com. Siletti K, et al. Transcriptomic diversity of cell types across the adult human brain. Science. 2023;382:eadd7046. https://doi.org/10.1126/science.add7046. Terms: CC BY 4.0.
- **ENIGMA Toolbox (case-control summary statistics, HCP connectivity matrices)** — https://github.com/MICA-MNI/ENIGMA. Larivière S, et al. The ENIGMA Toolbox: multiscale neural contextualization of multisite neuroimaging datasets. Nat Methods. 2021;18:698–700. https://doi.org/10.1038/s41592-021-01186-4. Terms: BSD-3-Clause (toolbox); cite the ENIGMA working-group papers of each map; HCP data under the HCP Open Access Data Use Terms.
- **Normative PET receptor and transporter atlas** — https://github.com/netneurolab/hansen_receptors. Hansen JY, et al. Mapping neurotransmitter systems to the structural and functional organization of the human neocortex. Nat Neurosci. 2022;25:1569–1581. https://doi.org/10.1038/s41593-022-01186-3. Terms: CC BY-NC-SA 4.0.

## Licence

Code: MIT (`LICENSE`). Derived data and figures: see `LICENSE-DATA.md` (CC BY 4.0 unless a source requires otherwise).

## Citation

Please cite the article (reference to be added on publication) and this repository (`CITATION.cff`), together with the original data sources.

## Figures v2

The figures were redrawn (`analisis_extra/figuras_v2/f09_cerebros.py` renders the cortical views; `f09_figuras_v2.py` builds the figures). Figure 1: Manhattan plot of 461 clusters and S-LDSC strip plot (selected vs non-selected clusters); Figure 2: regional map and scatter plots; Figure 3: 30 cell classes. Supplementary Figures 1-2 are in `figuras/suplemento`. The former synthesis figure (Figure 4) was removed. The older scripts in `analisis_extra/figuras_codigo` correspond to the previous figure set.
