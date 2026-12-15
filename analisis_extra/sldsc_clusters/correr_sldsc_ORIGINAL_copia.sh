#!/usr/bin/env bash
# Project 09 — stratified LD score regression (S-LDSC) sensitivity analysis, run inside WSL with the official ldsc (~/ldsc, ~/ldsc_env).
#   wsl -d Ubuntu-22.04 -- bash "${DATA_DIR}/resultados/09_codigo/ldsc/correr_sldsc.sh"
# Design (Finucane et al. 2018, cell-type-specific analysis): for each gene set (top-10% specific genes of 30 Siletti superclusters and
# 34 Desikan-Killiany regions, as in the MAGMA analyses), an annotation of SNPs within 100 kb of the genes is built, LD scores are
# computed on 1000 Genomes EUR (HapMap3 SNPs printed), and the set is tested conditional on baseline v1.2 and on an all-genes control
# annotation (--h2-cts). Three LD-score jobs run in parallel so that the concurrent FreeSurfer run keeps its memory.
set -eo pipefail
BR="${DATA_DIR}"
REF_WIN="$BR/datos_proyectos/09_gwas/ldsc_ref"
S09="$BR/resultados/09_codigo/salidas"
W=~/sldsc_09; mkdir -p "$W/ref" "$W/annot" "$W/logs"
PY=~/ldsc_env/bin/python; L=~/ldsc; ANOTAR="$BR/resultados/09_codigo/ldsc/anotar_conjunto.py"
cd "$W"

# 1) reference panels (extracted once into the Linux file system)
for f in 1000G_Phase3_baseline_v1.2_ldscores 1000G_Phase3_weights_hm3_no_MHC 1000G_Phase3_frq 1000G_Phase3_plinkfiles; do
  [ -f "ref/.$f.done" ] || { tar -xzf "$REF_WIN/$f.tgz" -C ref && touch "ref/.$f.done"; }
done
cp -n "$REF_WIN/hm3_no_MHC.list.txt" ref/ 2>/dev/null || true
BL=$(dirname "$(find ref -name 'baseline.1.l2.ldscore.gz' | head -1)")/baseline.
WT=$(dirname "$(find ref -name 'weights.hm3_noMHC.1.l2.ldscore.gz' | head -1)")/weights.hm3_noMHC.
BIM=$(dirname "$(find ref -name '1000G.EUR.QC.1.bim' | head -1)")/1000G.EUR.QC.
echo "baseline: $BL | weights: $WT | plink: $BIM"
# HapMap3 SNP list for --print-snps (one rsID per line)
awk 'NR>1 || $1 ~ /^rs/ {print $1}' ref/hm3_no_MHC.list.txt | grep '^rs' > ref/hm3.snps

# 2) summary statistics -> munged (PGC MDD 2025, EUR, no 23andMe)
if [ ! -f mdd.sumstats.gz ]; then
  zcat "$BR/datos_proyectos/09_gwas/pgc-mdd2025_no23andMe_eur_v3-49-24-11_formatted.tsv.gz" | \
    awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){h=$i; sub(/^#/,"",h); c[h]=i}; print "SNP\tA1\tA2\tBETA\tP\tN"; next}
                $c["rsid"] ~ /^rs/ {print $c["rsid"]"\t"$c["effect_allele"]"\t"$c["other_allele"]"\t"$c["beta"]"\t"$c["p_value"]"\t"$c["n"]}' > mdd_input.txt
  $PY $L/munge_sumstats.py --sumstats mdd_input.txt --N-col N --snp SNP --a1 A1 --a2 A2 --p P --signed-sumstats BETA,0 \
      --merge-alleles ref/hm3.snps --out mdd > logs/munge.out 2>&1 || \
  $PY $L/munge_sumstats.py --sumstats mdd_input.txt --N-col N --snp SNP --a1 A1 --a2 A2 --p P --signed-sumstats BETA,0 --out mdd > logs/munge.out 2>&1
  rm -f mdd_input.txt
fi

# 3) gene sets: one file per set (Entrez IDs) + all-genes control
cp "$S09/gene_coord_entrez.txt" gene_coord.txt
mkdir -p sets
cat "$S09/siletti_supercluster_top10_sets.txt" "$S09/ahba_region_top10_sets.txt" | while read -r nombre genes; do
  echo "$genes" | tr ' ' '\n' | grep -v '^$' > "sets/$nombre.txt"
done
cat sets/*.txt | sort -u > sets/control_all_genes.txt
ls sets/*.txt | xargs -n1 basename | sed 's/\.txt$//' > sets.list

# 4) annotations and LD scores per set and chromosome (resumable; 3 jobs in parallel)
uno() {
  set -e
  nombre=$1; chr=$2
  out="annot/$nombre.$chr"
  [ -f "$out.l2.ldscore.gz" ] && return 0
  # equivalent of ldsc/make_annot.py (gene set ± 100 kb) without the BEDTools dependency
  $PY "$ANOTAR" "sets/$nombre.txt" gene_coord.txt "$BIM$chr.bim" 100000 "$out.annot.gz" > "logs/$nombre.$chr.annot.log" 2>&1
  $PY $L/ldsc.py --l2 --bfile "$BIM$chr" --ld-wind-cm 1 --annot "$out.annot.gz" --thin-annot --out "$out" \
      --print-snps ref/hm3.snps > "logs/$nombre.$chr.l2.log" 2>&1
}
export -f uno; export PY L BIM ANOTAR
for n in $(cat sets.list); do for c in $(seq 1 22); do echo "$n $c"; done; done | xargs -P 3 -n 2 bash -c 'uno "$@"' _
echo "LD scores done: $(ls annot/*.l2.ldscore.gz | wc -l) files"

# 5) cell-type-specific heritability enrichment, conditional on baseline v1.2 and the all-genes control
grep -v control_all_genes sets.list | while read -r n; do echo -e "$n\tannot/$n.,annot/control_all_genes."; done > sets.ldcts
$PY $L/ldsc.py --h2-cts mdd.sumstats.gz --ref-ld-chr "$BL" --ref-ld-chr-cts sets.ldcts --w-ld-chr "$WT" --out mdd_cts > logs/cts.out 2>&1
# overall SNP-heritability and intercept (quality control)
$PY $L/ldsc.py --h2 mdd.sumstats.gz --ref-ld-chr "$BL" --w-ld-chr "$WT" --out mdd_h2 > logs/h2.out 2>&1
mkdir -p "$S09/sldsc"; cp mdd_cts.cell_type_results.txt mdd_h2.log mdd.log logs/cts.out "$S09/sldsc/" 2>/dev/null || true
echo SLDSC_DONE
