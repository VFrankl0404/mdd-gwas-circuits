#!/usr/bin/env bash
# Project 09, final submission (15-Dec-2026): selection-bias calibration of cluster-level S-LDSC (copy of ../sldsc_clusters/correr_sldsc_clusters.sh; only output names changed).
# Same design as the archived class/region run (Finucane et al. 2018 --h2-cts; 1000G Phase 3 EUR; baseline v1.2; HapMap3 weights;
# +-100 kb gene windows; 1-cM LD window; HapMap3 SNPs printed), with two changes: (1) all annotations are computed in ONE multi-column
# --l2 pass per chromosome and then split per annotation (identical LD scores, much less compute); (2) control annotation = all genes
# present in the Siletti cluster-level atlas. Reference panels and munged sumstats are READ-ONLY from ~/sldsc_09; all outputs stay here.
# Usage (inside WSL): bash correr_sldsc_clusters.sh [chromosomes...]   (default 1..22, then h2-cts)
set -eo pipefail
AQ="$(cd "$(dirname "$0")" && pwd)"
REF=~/sldsc_09/ref; SUMS=~/sldsc_09/mdd.sumstats.gz
PY=~/ldsc_env/bin/python; L=~/ldsc
BL=$(dirname "$(find $REF -name 'baseline.1.l2.ldscore.gz' | head -1)")/baseline.
WT=$(dirname "$(find $REF -name 'weights.hm3_noMHC.1.l2.ldscore.gz' | head -1)")/weights.hm3_noMHC.
BIM=$(dirname "$(find $REF -name '1000G.EUR.QC.1.bim' | head -1)")/1000G.EUR.QC.
GC="${GENE_COORD:?set GENE_COORD to the MAGMA NCBI37 gene-location file (gene_coord_entrez.txt), see README}"
W="$AQ/trabajo"; mkdir -p "$W/multi" "$W/annot" "$AQ/logs"
CHRS="${@:-$(seq 1 22)}"
uno() {
  set -e; chr=$1
  [ -f "$W/annot/CONTROL_atlas_all_genes.$chr.l2.ldscore.gz" ] && return 0
  $PY "$AQ/anotar_multi.py" "$AQ/sets.list" "$AQ/sets" "$GC" "$BIM$chr.bim" 100000 "$W/multi/multi.$chr.annot.gz" > "$AQ/logs/annot.$chr.log" 2>&1
  $PY $L/ldsc.py --l2 --bfile "$BIM$chr" --ld-wind-cm 1 --annot "$W/multi/multi.$chr.annot.gz" --thin-annot --out "$W/multi/multi.$chr" \
      --print-snps ~/sldsc_09/ref/hm3.snps > "$AQ/logs/l2.$chr.log" 2>&1
  $PY "$AQ/separar_ldscores.py" "$W/multi/multi" $chr "$W/annot" >> "$AQ/logs/annot.$chr.log" 2>&1
  rm -f "$W/multi/multi.$chr.annot.gz" "$W/multi/multi.$chr.l2.ldscore.gz"
  echo "chr $chr done $(date +%T)"
}
export -f uno; export PY L BIM AQ W GC
echo "start $(date)"
for c in $CHRS; do echo $c; done | xargs -P ${NPAR:-2} -n 1 bash -c 'uno "$@"' _
n=$(ls "$W/annot/"*CONTROL*.l2.ldscore.gz | wc -l)
echo "chromosomes with LD scores: $n"
if [ "$n" -eq 22 ]; then
  cd "$W"   # relative paths: ldsc splits .ldcts lines on whitespace and the project path contains spaces
  grep -v CONTROL "$AQ/sets.list" | while read -r s; do echo -e "$s\tannot/$s.,annot/CONTROL_atlas_all_genes."; done > sets.ldcts
  $PY $L/ldsc.py --h2-cts $SUMS --ref-ld-chr "$BL" --ref-ld-chr-cts sets.ldcts --w-ld-chr "$WT" --out mdd_calibracion_cts > "$AQ/logs/cts.out" 2>&1
  cp mdd_calibracion_cts.cell_type_results.txt mdd_calibracion_cts.log "$AQ/"
  echo SLDSC_CALIB_DONE $(date)
fi
