#!/usr/bin/env bash
## Downloads every large input of the analysis and lays it out the way config.R expects, in one folder (DATA_DIR).
##
##   bash 00_get_data.sh [folder]          default folder: $NANOG_DATA, else ./nanog_data
##   bash 00_get_data.sh [folder] --rcmc   also the three RCMC maps of GSE207225 (optional: data/rcmc_viewer_tracks.tsv
##                                         stands in for them)
##   bash 00_get_data.sh [folder] --no-microc   leave out the Micro-C map of GSE286495 (large; needed by 05_contact)
##
## Then point the scripts at the folder:  export NANOG_DATA=/path/to/folder   (or DATA_DIR in config_local.R).
## Files already in place are not downloaded again, so the script can be re-run after an interrupted download.
## Needs: bash, curl, tar, gzip, unzip, md5sum (or md5 on macOS).
##
## What it fetches
##   GEO GSE358724 (SuperSeries of this study)
##     GSE358721  tagmentation mapping: the collapsed insertion tables of the sort-seq pools  -> E3109_insertions_collapsed/,
##                                                                                              E2861_insertions_collapsed/
##     GSE358722  pA-DamID: read counts per GATC fragment (all reads, 129S1, CAST)            -> gatc_counts/
##     GSE358720  RNA-seq: gene counts per run, allele-specific (WASP) counts, GFP/Sox2       -> E2430_RNAseq_GCF7615/,
##                                                                                              E2560_RNAseq_2/
##   Zenodo 10.5281/zenodo.24840935  FCS files of the sorts                                   -> fcs_files/sorting/
##   GENCODE vM25 basic annotation                                                            -> E2560_RNAseq_2/
##   UCSC mm10-to-mm39 liftOver chain                                                         -> mm10ToMm39.over.chain
##   GEO GSE286495 Micro-C of mESCs, merged (Jusuf et al. 2026)                               -> *.mcool
##   GEO GSE207225 RCMC (Goel et al. 2023), with --rcmc                                       -> *.mcool
##
## GEO renames files on deposit (accession prefix, gzip, '#' in pool names replaced by '_'); this script restores the
## names the code reads. The ChIP-seq tracks in chipseq/ (see CHIP_TRACKS in config.R) are not fetched here; see the
## end of the script and the README.
set -euo pipefail

DEST=""; RCMC=0; MICROC=1
for a in "$@"; do
  case "$a" in
    --rcmc) RCMC=1 ;;
    --no-microc) MICROC=0 ;;
    -h|--help) sed -n '2,30p' "$0"; exit 0 ;;
    *) DEST="$a" ;;
  esac
done
DEST="${DEST:-${NANOG_DATA:-nanog_data}}"
REPO="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$DEST"; DEST="$(cd "$DEST" && pwd)"
TMP="$DEST/.download"; mkdir -p "$TMP"; FAILED=0
echo "Data folder: $DEST"

GEO="https://ftp.ncbi.nlm.nih.gov/geo"
geo_series() { local acc=$1; echo "$GEO/series/${acc:0:${#acc}-3}nnn/$acc/suppl"; }
geo_sample() { local acc=$1; echo "$GEO/samples/${acc:0:${#acc}-3}nnn/$acc/suppl"; }

## fetch URL FILE: download to FILE unless it exists (resumes a partial download)
fetch() {
  local url=$1 out=$2
  if [ -s "$out" ]; then echo "  have $(basename "$out")"; return; fi
  echo "  get  $(basename "$out")"
  mkdir -p "$(dirname "$out")"
  if curl -fL --retry 5 --retry-delay 10 -C - -o "$out.part" "$url"; then mv "$out.part" "$out"
  else echo "  FAILED: $url" >&2; FAILED=1; fi
}
## fetch_gz URL FILE: download a .gz and unpack it to FILE
fetch_gz() {
  local url=$1 out=$2
  if [ -s "$out" ]; then echo "  have $(basename "$out")"; return; fi
  fetch "$url" "$TMP/$(basename "$url")"
  [ -s "$TMP/$(basename "$url")" ] || return 0
  mkdir -p "$(dirname "$out")"
  gzip -dc "$TMP/$(basename "$url")" > "$out.part" && mv "$out.part" "$out"
}
md5_of() { if command -v md5sum >/dev/null; then md5sum "$1" | cut -d' ' -f1; else md5 -q "$1"; fi; }

## ---- tagmentation mapping: insertion tables (GSE358721) ------------------------------------------------------------
echo "Insertion tables (GSE358721)"
S=$(geo_series GSE358721)
for pair in "HP2715_1:HP2715#1" "HP2715_2:HP2715#2" "HP2715_3:HP2715#3" "HP2396_3-GFP:HP2396#3-GFP" \
            "HP2396_3-mT:HP2396#3-mT" "HP2712_1-slanted:HP2712#1-slanted"; do
  geo=${pair%%:*}; name=${pair#*:}
  fetch_gz "$S/GSE358721_$geo.txt.gz" "$DEST/E3109_insertions_collapsed/$name.txt"
done
for i in 1 2 3; do
  fetch_gz "$S/GSE358721_HP${i}_mindepth1.txt.gz" "$DEST/E2861_insertions_collapsed/HP${i}_mindepth1.txt"
done

## ---- pA-DamID: counts per GATC fragment (GSE358722) ----------------------------------------------------------------
echo "pA-DamID counts (GSE358722)"
n=$(ls "$DEST/gatc_counts" 2>/dev/null | grep -c -- '-gatc\.counts\.txt\.gz$' || true)
if [ "$n" -ge 96 ]; then
  echo "  have $n count tables"
else
  fetch "$(geo_series GSE358722)/GSE358722_RAW.tar" "$TMP/GSE358722_RAW.tar"
  [ -s "$TMP/GSE358722_RAW.tar" ] && {
  mkdir -p "$TMP/padamid" "$DEST/gatc_counts"
  tar -xf "$TMP/GSE358722_RAW.tar" -C "$TMP/padamid"
  for f in "$TMP"/padamid/GSM*-gatc.counts.txt.gz; do
    mv "$f" "$DEST/gatc_counts/$(basename "$f" | sed -E 's/^GSM[0-9]+_//')"   # GSM10268664_cl110_DAM_rep1-... -> cl110_DAM_rep1-...
  done
  rm -rf "$TMP/padamid"; }
fi

## ---- RNA-seq: count tables (GSE358720) -------------------------------------------------------------------------------
echo "RNA-seq counts (GSE358720)"
S=$(geo_series GSE358720)
fetch_gz "$S/GSE358720_genecounts2.txt.gz"                       "$DEST/E2430_RNAseq_GCF7615/genecounts2.txt"
fetch_gz "$S/GSE358720_VF240326_gene_counts_WASP.tsv.gz"         "$DEST/E2430_RNAseq_GCF7615/VF240326_gene_counts_WASP.tsv"
fetch_gz "$S/GSE358720_total_count_test.csv.gz"                  "$DEST/E2560_RNAseq_2/total_count_test.csv"
fetch_gz "$S/GSE358720_VF240627_gene_counts_WASP.tsv.gz"         "$DEST/E2560_RNAseq_2/VF240627_gene_counts_WASP.tsv"
fetch_gz "$S/GSE358720_mv20251004_GFP_Sox2_mapped_by_Vini.csv.gz" "$DEST/E2560_RNAseq_2/mv20251004_GFP_Sox2_mapped_by_Vini.csv"

echo "GENCODE vM25 basic annotation"
fetch "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.basic.annotation.gtf.gz" \
      "$DEST/E2560_RNAseq_2/gencode.vM25.basic.annotation.gtf.gz"

## ---- FCS files of the sorts (Zenodo) -----------------------------------------------------------------------------------
## The archive's own folder layout does not matter: every file named in data/sort_gating/samples.tsv is looked up in it
## and placed in fcs_files/sorting/.
echo "FCS files (Zenodo 10.5281/zenodo.24840935)"
need=$(awk -F'\t' 'NR>1 {print $2}' "$REPO/data/sort_gating/samples.tsv" | sort -u)
missing_fcs=0; for f in $need; do [ -s "$DEST/fcs_files/sorting/$f" ] || missing_fcs=1; done
if [ $missing_fcs -eq 0 ]; then
  echo "  have $(echo "$need" | wc -l | tr -d ' ') FCS files"
else
  fetch "https://zenodo.org/records/24840935/files/fcs_files.zip?download=1" "$TMP/fcs_files.zip"
  [ -s "$TMP/fcs_files.zip" ] && {
  [ "$(md5_of "$TMP/fcs_files.zip")" = "057a78aa409c645473aeb53d90cf757d" ] || { echo "fcs_files.zip: checksum differs" >&2; exit 1; }
  rm -rf "$TMP/fcs"; mkdir -p "$TMP/fcs" "$DEST/fcs_files/sorting"
  unzip -q "$TMP/fcs_files.zip" -d "$TMP/fcs"
  for f in $need; do
    hit=$(find "$TMP/fcs" -type f -name "$f" | head -1)
    if [ -n "$hit" ]; then mv "$hit" "$DEST/fcs_files/sorting/$f"; else echo "  not in the archive: $f" >&2; fi
  done
  rm -rf "$TMP/fcs"; }
fi

## ---- liftOver chain and contact maps -------------------------------------------------------------------------------------
echo "mm10-to-mm39 chain (UCSC)"
fetch_gz "https://hgdownload.soe.ucsc.edu/goldenPath/mm10/liftOver/mm10ToMm39.over.chain.gz" "$DEST/mm10ToMm39.over.chain"

if [ $MICROC -eq 1 ]; then
  echo "Micro-C (GSE286495; large)"
  fetch "$(geo_series GSE286495)/GSE286495_mESC_merged_15.6B_mm39.mcool" "$DEST/GSE286495_mESC_merged_15.6B_mm39.mcool"
fi
if [ $RCMC -eq 1 ]; then
  echo "RCMC (GSE207225)"
  for f in GSM6281849_RCMC_BR1_merged_allCap_WT_mm39.merged.50.mcool \
           GSM6281851_RCMC_BR1_merged_allCap_DMSO_mm39.merged.50.mcool \
           GSM6281852_RCMC_BR1_merged_allCap_IAA_mm39.merged.50.mcool; do
    fetch "$(geo_sample "${f%%_*}")/$f" "$DEST/$f"
  done
fi

## ---- check -------------------------------------------------------------------------------------------------------------------
echo
echo "Check"
ok=1
chk() { if [ -s "$DEST/$1" ]; then printf '  ok       %s\n' "$1"; else printf '  MISSING  %s%s\n' "$1" "${2:+  ($2)}"; ok=0; fi; }
for f in "HP2715#1" "HP2715#2" "HP2715#3" "HP2396#3-GFP" "HP2396#3-mT" "HP2712#1-slanted"; do chk "E3109_insertions_collapsed/$f.txt"; done
for i in 1 2 3; do chk "E2861_insertions_collapsed/HP${i}_mindepth1.txt"; done
n=$(ls "$DEST/gatc_counts" 2>/dev/null | grep -c -- '-gatc\.counts\.txt\.gz$' || true)
if [ "$n" -eq 96 ]; then echo "  ok       gatc_counts/ (96 count tables)"; else echo "  MISSING  gatc_counts/ ($n of 96 count tables)"; ok=0; fi
for f in E2430_RNAseq_GCF7615/genecounts2.txt E2430_RNAseq_GCF7615/VF240326_gene_counts_WASP.tsv \
         E2560_RNAseq_2/total_count_test.csv E2560_RNAseq_2/VF240627_gene_counts_WASP.tsv \
         E2560_RNAseq_2/mv20251004_GFP_Sox2_mapped_by_Vini.csv E2560_RNAseq_2/gencode.vM25.basic.annotation.gtf.gz \
         mm10ToMm39.over.chain; do chk "$f"; done
nf=0; nt=0; for f in $need; do nt=$((nt+1)); [ -s "$DEST/fcs_files/sorting/$f" ] && nf=$((nf+1)); done
if [ $nf -eq $nt ]; then echo "  ok       fcs_files/sorting/ ($nt FCS files)"; else echo "  MISSING  fcs_files/sorting/ ($nf of $nt FCS files)"; ok=0; fi
if [ $MICROC -eq 1 ]; then chk GSE286495_mESC_merged_15.6B_mm39.mcool "05_contact"; fi
## ChIP-seq tracks: read from chipseq/ under the names in CHIP_TRACKS of config.R; not downloaded by this script.
for f in $(grep -o 'chipseq", "[^"]*"' "$REPO/config.R" | sed 's/chipseq", "//; s/"//'); do
  chk "chipseq/$f" "ChIP-seq track; see README"
done
echo
[ $FAILED -eq 1 ] && echo "Some downloads failed (FAILED above); run the script again to retry them."
[ $ok -eq 1 ] && echo "All inputs in place." || echo "Some inputs are missing (above)."
echo "Run the analysis with:  export NANOG_DATA=$DEST"
