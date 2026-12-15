# Licences of the derived data

The code is released under the MIT licence (`LICENSE`). The derived data and figures in this repository are released under the licences below. A derived file keeps the most restrictive terms of the sources it was computed from; where a source allows it, CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/) is used. No third-party input data are redistributed: download them from the providers listed in `README.md`.

| Files | Licence | Reason |
|---|---|---|
| `analisis_extra/**/*.gsa.out.txt`, `*_fdr.csv`, `*resultados*`, `*.cell_type_results.txt` | CC BY 4.0 | gene-set and S-LDSC statistics computed by the authors (no SNP-level data) |
| `analisis_extra/**/sets/`, `siletti_cluster_*` | CC BY 4.0 | gene sets derived from the Human Brain Cell Atlas (CC BY 4.0) |
| `analisis_extra/control_neuronal/indice_neuronal_dk.csv` | Allen Institute terms of use | regional values derived from Allen Human Brain Atlas expression |
| `figuras/` | CC BY 4.0 | figures by the authors |

## Terms of the sources

| Source | Terms |
|---|---|
| PGC major depression GWAS summary statistics (pgc-mdd2025_no23andMe_eur_v3-49-24-11) | PGC terms of use: redistribution not allowed (not included) |
| MAGMA and its reference files (gene locations, 1000 Genomes EUR) | MAGMA licence; reference files from the MAGMA site (not included) |
| LD score regression (S-LDSC) and reference files (1000 Genomes Phase 3 EUR, baseline v1.2, HapMap3 weights) | GPL-3.0 (software); reference files from the LDSC developers (not included) |
| Allen Human Brain Atlas (microarray) | Allen Institute terms of use (non-commercial research use with citation) |
| abagen (AHBA processing) | BSD-3-Clause (software) |
| Human Brain Cell Atlas v1.0 (single-nucleus RNA-seq), CZ CELLxGENE Discover | CC BY 4.0 |
| ENIGMA Toolbox (case-control summary statistics, HCP connectivity matrices) | BSD-3-Clause (toolbox); cite the ENIGMA working-group papers of each map; HCP data under the HCP Open Access Data Use Terms |
| Normative PET receptor and transporter atlas | CC BY-NC-SA 4.0 |

CC BY-NC-SA 4.0: https://creativecommons.org/licenses/by-nc-sa/4.0/ · Allen Institute terms of use: https://alleninstitute.org/terms-of-use/

## Atlases and software with specific terms

| Source | Licence or terms | Citation |
|---|---|---|
| FreeSurfer 7.4.1 (software, fsaverage, aseg/aparc segmentations, hypothalamic and hippocampal subfield modules) | FreeSurfer Software License Agreement: https://surfer.nmr.mgh.harvard.edu/fswiki/FreeSurferSoftwareLicense (free; licence file required to run). The licence covers the software; meshes and tables derived from running it are shared here under the licence of the repository data. | Fischl B. FreeSurfer. NeuroImage. 2012;62:774–781. https://doi.org/10.1016/j.neuroimage.2012.01.021 |
