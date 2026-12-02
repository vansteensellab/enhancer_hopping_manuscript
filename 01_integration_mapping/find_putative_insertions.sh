#!/bin/bash
# Extracts the insertion-site reads from the mapped BAM files of one pairing id, one line per read.
# Called by rule find_putative_insertions_mvmod of the Snakefile.


usage="$(basename "$0") [-h] -b <bam(s)> -m <INT> -i <...> -o <...>

script to find putative transposon insertion sites.

where:
    -h show this help text
    -b one or two BAM files. Either pass both as one space-separated,
       quoted argument (-b \"Fw.bam Rv.bam\", as the snakemake pipeline
       does via {input.bam}), or pass -b twice (-b Fw.bam -b Rv.bam).
       Each filename must end in '_Fw.bam' or '_Rv.bam' so the script can
       tell which tagmentation arm/reaction it came from.
    -m minimum for highest mapq on each side
    -i expected transposon insertion site overhang sequence (e.g. TA, TTAA)
    -o output file"

bam=()

while getopts ':h:b:m:i:o:' option; do
  case "$option" in
    h) echo "$usage"
       exit
       ;;
    b) IFS=' ' read -ra _b_split <<< "$OPTARG"
       bam+=("${_b_split[@]}")
       ;;
    m) mapq="$OPTARG"
       ;;
    i) insertion="$OPTARG"
       ;;
    o) out="$OPTARG"
       ;;
    :) printf "missing argument for -%s\n" "$OPTARG" >&2
       echo "$usage" >&2
       exit 1
       ;;
    \?) printf "illegal option: -%s\n" "$OPTARG" >&2
        echo "$usage" >&2
        exit 1
        ;;
  esac
done
shift $((OPTIND - 1))

#------------------------------------------------------------------------------#

# (0) Declare variables and initialise files
BAM_QNAME=1
BAM_CHR=3
BAM_SEQSTART=4
BAM_MAPQ=5
BAM_TLEN=9
BAM_SEQ=10
INSERTION_LENGTH=${#insertion}

if [ "${#bam[@]}" -eq 0 ]; then
  echo "ERROR: no input bam file(s) given. Use -b at least once." >&2
  echo "$usage" >&2
  exit 1
fi

# (0a) Determine the tagmentation arm (Fw/Rv) for each input bam from its
#      filename, and make sure the result is unambiguous before writing
#      anything to the output file.
declare -A tag_count
declare -A bam_tag
for bamfile in "${bam[@]}"; do
  bamname="$(basename "${bamfile}")"
  case "${bamname}" in
    *_Fw.bam) tag="Fw" ;;
    *_Rv.bam) tag="Rv" ;;
    *)
      echo "ERROR: cannot determine tagmentation arm (Fw/Rv) from filename '${bamname}'." >&2
      echo "       Input filenames must end in '_Fw.bam' or '_Rv.bam'." >&2
      exit 1
      ;;
  esac
  bam_tag["${bamfile}"]="${tag}"
  tag_count["${tag}"]=$(( ${tag_count["${tag}"]:-0} + 1 ))
done
for tag in "${!tag_count[@]}"; do
  if [ "${tag_count[${tag}]}" -gt 1 ]; then
    echo "ERROR: more than one input bam file was identified as the '${tag}' arm." >&2
    echo "       Check your -b arguments." >&2
    exit 1
  fi
done

touch "${out}"

# Temp file for the per-bam QNAME -> R1(start,end) lookup table, cleaned up on exit.
tmp_r1_lookup="$(mktemp)"
trap 'rm -f "${tmp_r1_lookup}"' EXIT

# (1) Extract insertion site sequences, whilst accounting for transposon
#     characteristics, e.g. length of the sequence (PiggyBac, TTAA = 4), and
#     accepting alternative sequences as observed in the reads.
#     Runs once per input bam file (one or two), tagged by its detected arm.
for bamfile in "${bam[@]}"; do
  tag="${bam_tag[${bamfile}]}"

  # Build the QNAME -> R1 start/end lookup table from this bam's R1
  # (first_of_pair) alignments, reused for both strand blocks below.
  sambamba view -f sam -F 'first_of_pair' "${bamfile}" | \
    awk -vOFS="\t" -vQ="$BAM_QNAME" -vSEQSTART="$BAM_SEQSTART" -vSEQ="$BAM_SEQ" \
    '{print $Q,$SEQSTART,$SEQSTART+length($SEQ)-1}' > "${tmp_r1_lookup}"

  # Paired-end read R2 on forward (+) strand.
  sambamba view -f sam -F 'mapping_quality >= '${mapq}' and second_of_pair and mate_is_reverse_strand' "${bamfile}" | \
    awk -vOFS="\t" -vQ="$BAM_QNAME" -vCHR="$BAM_CHR" -vSEQSTART="$BAM_SEQSTART" -vMAPQ="$BAM_MAPQ" -vTLEN="$BAM_TLEN" -vSEQ="$BAM_SEQ" -vL="$INSERTION_LENGTH" -vTAG="$tag" \
    'FNR==NR {r1_start[$1]=$2; r1_end[$1]=$3; next}
     {
       rs = ($Q in r1_start) ? r1_start[$Q] : "NA"
       re = ($Q in r1_end) ? r1_end[$Q] : "NA"
       print $Q,$CHR,$SEQSTART,$SEQSTART+length($SEQ)-1,"+",$MAPQ,substr($SEQ,1,L),$SEQSTART,$SEQSTART+(L-1),rs,re,$TLEN,TAG
     }' "${tmp_r1_lookup}" - >> "${out}"

  # Paired-end read R2 on reverse (-) strand.
  sambamba view -f sam -F 'mapping_quality >= '${mapq}' and second_of_pair and reverse_strand' "${bamfile}" | \
    awk -vOFS='\t' -vQ="$BAM_QNAME" -vCHR="$BAM_CHR" -vSEQSTART="$BAM_SEQSTART" -vMAPQ="$BAM_MAPQ" -vTLEN="$BAM_TLEN" -vSEQ="$BAM_SEQ" -vL="$INSERTION_LENGTH" -vTAG="$tag" \
    'FNR==NR {r1_start[$1]=$2; r1_end[$1]=$3; next}
     {
       rs = ($Q in r1_start) ? r1_start[$Q] : "NA"
       re = ($Q in r1_end) ? r1_end[$Q] : "NA"
       print $Q,$CHR,$SEQSTART,$SEQSTART+length($SEQ)-1,"-",$MAPQ,substr($SEQ,length($SEQ)-(L-1),length($SEQ)),$SEQSTART+length($SEQ)-L,$SEQSTART+length($SEQ)-1,rs,re,$TLEN,TAG
     }' "${tmp_r1_lookup}" - >> "${out}"
done