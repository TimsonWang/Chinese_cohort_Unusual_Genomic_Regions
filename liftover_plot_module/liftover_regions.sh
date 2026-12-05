#!/usr/bin/env bash
# =============================================================================
# liftover_regions.sh - lift region tables between GRCh38, CHM13 (hs1) and CN1
#
# Usage:
#   ./liftover_regions.sh -r <regions_dir> -c <chains_dir> -o <out_dir> [-b <liftOver_bin>] [-m <minMatch>]
#
# Inputs:
#   <regions_dir>/hg38/region_final.txt    tab-separated, 1-based inclusive:
#                                          chr  start  end  n_regions
#                                          (one file per assembly; hg38/chm13/cn1)
#   <chains_dir>/ with six UCSC chain files (see DIRECTION CONVENTIONS below)
#
# Outputs (in <out_dir>):
#   <src>_to_<dst>.tsv          lifted regions, 1-based coordinates
#   <src>_to_<dst>.unmapped.bed regions that could not be lifted
#   summary.txt                 per-direction mapping statistics
#
# Dependencies: UCSC liftOver binary (single file):
#   wget https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/liftOver && chmod +x liftOver
#
# DIRECTION CONVENTIONS (official liftOver usage: "The map.chain file has the
# OLD genome as the TARGET and the NEW genome as the QUERY", i.e. liftOver maps
# chain-target coordinates to chain-query coordinates). Directions were verified
# using chr19/21/22 chromosome-length fingerprints (distinct in each assembly):
#   hg38ToHs1.over.chain.gz              target=hg38,  query=CHM13 -> lift hg38 -> CHM13
#   hs1ToHg38.over.chain.gz              target=CHM13, query=hg38  -> lift CHM13 -> hg38
#   GRCh38.p14.over.CN1_combine.v0.6     target=hg38(NC_*), query=CN1 -> lift hg38 -> CN1
#   CN1_combine.v0.6.over.GRCh38.p14     target=CN1, query=hg38(NC_*) -> lift CN1 -> hg38
#   CHM13V2.0.over.CN1_combine.v0.6      target=CHM13, query=CN1 -> lift CHM13 -> CN1
#   CN1_combine.v0.6.over.CHM13V2.0      target=CHM13, query=CN1 -> lift CN1 -> CHM13
# NOTE: the hg38 side of the hg38<->CN1 chains uses GenBank accessions
# (NC_000001.11 etc.); hg38->CN1 input and CN1->hg38 output therefore need a
# chr1 <-> NC_000001.11 name mapping, generated below.
# =============================================================================
set -euo pipefail

usage() { sed -n '2,10p' "$0"; exit 1; }

# ---- defaults (override with flags or environment variables) ----
REGDIR=${REGDIR:-.}
CHAIN=${CHAIN:-./chains}
OUT=${OUT:-./liftover_out}
LIFTOVER=${LIFTOVER:-./bin/liftOver}
MINMATCH=${MINMATCH:-0.5}   # liftOver -minMatch; 0.95 = default strict, lower to 0.5 to track boundary drift

while getopts "r:c:o:b:m:h" opt; do
  case $opt in
    r) REGDIR=$OPTARG ;;
    c) CHAIN=$OPTARG ;;
    o) OUT=$OPTARG ;;
    b) LIFTOVER=$OPTARG ;;
    m) MINMATCH=$OPTARG ;;
    *) usage ;;
  esac
done
mkdir -p "$OUT"

HG38_TSV=$REGDIR/hg38/region_final.txt
CHM13_TSV=$REGDIR/chm13/region_final.txt
CN1_TSV=$REGDIR/cn1/region_final.txt

C_HG38_TO_CHM13=$CHAIN/hg38ToHs1.over.chain.gz
C_CHM13_TO_HG38=$CHAIN/hs1ToHg38.over.chain.gz
C_HG38_TO_CN1=$CHAIN/GRCh38.p14.over.CN1_combine.v0.6.chain.gz
C_CN1_TO_HG38=$CHAIN/CN1_combine.v0.6.over.GRCh38.p14.chain.gz
C_CHM13_TO_CN1=$CHAIN/CHM13V2.0.over.CN1_combine.v0.6.chain.gz
C_CN1_TO_CHM13=$CHAIN/CN1_combine.v0.6.over.CHM13V2.0.chain.gz

# ---- direction check: chr19/21/22 length fingerprints (distinct per assembly) ----
size2asm () { case $1 in
  46709983,50818468,58617616) echo hg38;;
  45090682,51324926,61707364) echo CHM13;;
  46633730,50276577,62832242) echo CN1;;
  *) echo UNKNOWN;; esac; }
verify_chain () {  # $1=chain  $2=expected target (input side)  $3=expected query (output side)
  local f=$1 want_t=$2 want_q=$3 t q
  t=$(zcat "$f" | awk '$1=="chain" && ($3=="chr19"||$3=="chr21"||$3=="chr22"||
      $3=="NC_000019.10"||$3=="NC_000021.9"||$3=="NC_000022.11") {print $4}' | sort -nu | paste -sd, -)
  q=$(zcat "$f" | awk '$1=="chain" && ($8=="chr19"||$8=="chr21"||$8=="chr22"||
      $8=="NC_000019.10"||$8=="NC_000021.9"||$8=="NC_000022.11") {print $9}' | sort -nu | paste -sd, -)
  t=$(size2asm "$t"); q=$(size2asm "$q")
  if [ "$t" != "$want_t" ] || [ "$q" != "$want_q" ]; then
    echo "ERROR: $f direction mismatch (target=$t query=$q, expected $want_t -> $want_q)"; exit 1
  fi
  echo "direction OK: $(basename "$f")  $t -> $q"
}
echo "== chain direction checks =="
verify_chain "$C_HG38_TO_CHM13"  hg38  CHM13
verify_chain "$C_CHM13_TO_HG38"  CHM13 hg38
verify_chain "$C_HG38_TO_CN1"    hg38  CN1
verify_chain "$C_CN1_TO_HG38"    CN1   hg38
verify_chain "$C_CHM13_TO_CN1"   CHM13 CN1
verify_chain "$C_CN1_TO_CHM13"   CN1   CHM13

# ---- chrN <-> GenBank accession mapping (GRCh38 primary chromosomes) ----
NC_MAP=$OUT/nc_map.tsv
cat > "$NC_MAP" <<'EOF'
chr1	NC_000001.11
chr2	NC_000002.12
chr3	NC_000003.12
chr4	NC_000004.12
chr5	NC_000005.10
chr6	NC_000006.12
chr7	NC_000007.14
chr8	NC_000008.11
chr9	NC_000009.12
chr10	NC_000010.11
chr11	NC_000011.10
chr12	NC_000012.12
chr13	NC_000013.11
chr14	NC_000014.9
chr15	NC_000015.10
chr16	NC_000016.10
chr17	NC_000017.11
chr18	NC_000018.10
chr19	NC_000019.10
chr20	NC_000020.11
chr21	NC_000021.9
chr22	NC_000022.11
chrX	NC_000023.11
chrY	NC_000024.11
chrM	NC_012920.1
EOF
awk '{print $2"\t"$1}' "$NC_MAP" > "$OUT/nc_map_rev.tsv"

# ---- TSV(1-based) <-> BED(0-based); BED column 4 = row index (tracks unmapped), column 5 = n_regions ----
tsv2bed () {  # $1=src_tsv $2=out_bed $3=in_namemap(optional)
  if [ -n "${3:-}" ]; then
    awk 'BEGIN{OFS="\t"} NR==FNR{m[$1]=$2; next} FNR>1{c="chr"$1; if(c in m)c=m[c]; print c,$2-1,$3,"r"FNR-1,$4}' \
      "$3" "$1" > "$2"
  else
    awk 'BEGIN{OFS="\t"} NR>1{print "chr"$1,$2-1,$3,"r"NR-1,$4}' "$1" > "$2"
  fi
}
bed2tsv () {  # $1=lifted_bed $2=out_tsv $3=out_namemap(optional)
  if [ -n "${3:-}" ]; then
    awk 'BEGIN{OFS="\t"} NR==FNR{m[$1]=$2; next} !/^#/ && NF>=3{c=$1; if(c in m)c=m[c]; sub(/^chr/,"",c); print c,$2+1,$3,$4,$5}' \
      "$3" "$1" > "$2"
  else
    awk 'BEGIN{OFS="\t"} !/^#/ && NF>=3{c=$1; sub(/^chr/,"",c); print c,$2+1,$3,$4,$5}' "$1" > "$2"
  fi
}

do_lift () {  # $1=src_tsv $2=chain $3=label $4=in_map $5=out_map
  local src=$1 chainf=$2 label=$3
  local bed="$OUT/$label.bed" unm="$OUT/$label.unmapped.bed" raw="$OUT/$label.raw.bed"
  tsv2bed "$src" "$bed" "${4:-}"
  "$LIFTOVER" -minMatch="$MINMATCH" -multiple "$bed" "$chainf" "$raw" "$unm"
  bed2tsv "$raw" "$OUT/$label.tsv" "${5:-}"
  local n_in n_out n_unm
  n_in=$(grep -vc '^#' "$bed" || true); n_out=$(grep -vc '^#' "$raw" || true)
  n_unm=$(grep -vc '^#' "$unm" || true)
  printf "%-14s input %3d -> lifted %3d, unmapped %3d\n" "$label" "$n_in" "$n_out" "$n_unm" | tee -a "$OUT/summary.txt"
  if [ "${n_unm:-0}" -gt 0 ]; then
    { echo "  unmapped regions:"; grep -v '^#' "$unm" | cut -f1-3 || true; } >> "$OUT/summary.txt"
  fi
}

echo "== liftOver (minMatch=$MINMATCH) =="
: > "$OUT/summary.txt"
do_lift "$HG38_TSV"  "$C_HG38_TO_CHM13" "hg38_to_chm13"
do_lift "$CHM13_TSV" "$C_CHM13_TO_HG38" "chm13_to_hg38"
do_lift "$HG38_TSV"  "$C_HG38_TO_CN1"   "hg38_to_cn1"   "$NC_MAP" ""
do_lift "$CN1_TSV"   "$C_CN1_TO_HG38"   "cn1_to_hg38"   ""        "$OUT/nc_map_rev.tsv"
do_lift "$CHM13_TSV" "$C_CHM13_TO_CN1"  "chm13_to_cn1"
do_lift "$CN1_TSV"   "$C_CN1_TO_CHM13"  "cn1_to_chm13"

echo "== done, output in $OUT =="
