#!/bin/bash
# Downloads the GSE243013 supplementary files from GEO into INNWOP/GSE243013/raw below the data folder.
set -u
DATA_DIR="$INNWOP_DATA_DIR"
cd $DATA_DIR/INNWOP/GSE243013/raw
BASE="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE243nnn/GSE243013/suppl"
FILES="GSE243013_barcodes.csv.gz GSE243013_NSCLC_immune_scRNA_metadata.csv.gz GSE243013_UMAP_info.tar.gz GSE243013_T_with_TCR_annotation.csv.gz GSE243013_NSCLC_immune_scRNA_counts.mtx.gz"
for f in $FILES; do
  echo "$(date +%H:%M:%S) start $f"
  curl -sS -L -C - --retry 5 --retry-delay 10 --retry-all-errors -o "$f" "$BASE/$f"
  echo "$(date +%H:%M:%S) finished $f  rc=$? size=$(du -h "$f" 2>/dev/null | cut -f1)"
done
echo "All downloads finished"
