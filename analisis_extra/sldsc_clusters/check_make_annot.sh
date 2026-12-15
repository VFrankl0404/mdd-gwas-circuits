#!/usr/bin/env bash
# Identity check: custom annotation script vs official ldsc make_annot.py (needs bedtools via pybedtools) on chromosome 22, one set.
set -e
AQ="$(cd "$(dirname "$0")" && pwd)"; W="$AQ/trabajo/check"; mkdir -p "$W"
PY=~/ldsc_env/bin/python; BIM=$(dirname "$(find ~/sldsc_09/ref -name '1000G.EUR.QC.22.bim' | head -1)")/1000G.EUR.QC.22.bim
ls ~/ldsc_env/bin/bedtools && echo bedtools_ok
GC="${GENE_COORD:?set GENE_COORD to the MAGMA NCBI37 gene-location file (gene_coord_entrez.txt), see README}"
for s in RAW_C403 CONTROL_atlas_all_genes; do
  $PY ~/ldsc/make_annot.py --gene-set-file "$AQ/sets/$s.txt" --gene-coord-file "$GC" --windowsize 100000 --bimfile "$BIM" --annot-file "$W/$s.official.annot.gz"
  echo "$s" > "$W/one.list"
  $PY "$AQ/anotar_multi.py" "$W/one.list" "$AQ/sets" "$GC" "$BIM" 100000 "$W/$s.custom.annot.gz"
  $PY - "$W/$s.official.annot.gz" "$W/$s.custom.annot.gz" <<'PYE'
import sys, pandas as pd
a = pd.read_csv(sys.argv[1], sep=r"\s+").iloc[:, -1].values; b = pd.read_csv(sys.argv[2], sep=r"\s+").iloc[:, 0].values
print("n SNPs", len(a), len(b), "annotated official", int(a.sum()), "custom", int(b.sum()), "identical", bool((a == b).all()))
PYE
done
