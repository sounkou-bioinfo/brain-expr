#!/usr/bin/env bash
# Downloads the inputs of extract/mgelineage.R into <raw_dir> (about 35 MB).
set -euo pipefail
cd "${1:?usage: fetch_mgelineage.sh <raw_dir>}"
ftp=https://ftp.ncbi.nlm.nih.gov/geo/series
get() { # accession file
  local acc=$1 f=$2 p
  p=$(echo "$acc" | sed -E 's/[0-9]{3}$/nnn/')
  mkdir -p "geo/$acc"
  [ -s "geo/$acc/$f" ] || curl -sSfL --retry 5 -o "geo/$acc/$f" "$ftp/$p/$acc/suppl/$f"
}

# Mi 2018: read counts (genes x cells) and the sample records (age, tissue per cell).
get GSE109796 GSE109796_Oscar.GEO.singleCell.gene.count.txt.gz
[ -s geo/GSE109796/samples.txt ] || curl -sSfL --retry 5 -o geo/GSE109796/samples.txt \
  "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE109796&targ=gsm&form=text&view=brief"

# Keefe 2023: gene-level counts and filtered cell metadata.
get GSE230467 GSE230467_MGE_counts_gene_level.txt.gz
get GSE230467 GSE230467_MGE_metadata_filtered.txt.gz
