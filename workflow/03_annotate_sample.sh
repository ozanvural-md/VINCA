#!/usr/bin/env bash
# Full single-sample run: pre-process -> sex inference -> VEP -> split-vep -> candidate filter.
# Usage: bash 03_annotate_sample.sh <SID> <full_vcf_path>      (inside the 'vep' conda env)
set -uo pipefail
ROOT="${VINCAS_ROOT:?set VINCAS_ROOT (source config/config.sh)}"
SCRIPTS="${VINCAS_SCRIPTS:?set VINCAS_SCRIPTS}"
FASTA="${VINCAS_FASTA:?set VINCAS_FASTA}"
CACHE="${VINCAS_VEP_CACHE:?set VINCAS_VEP_CACHE}"
THRESHOLDS="${VINCAS_THRESHOLDS:?set VINCAS_THRESHOLDS}"
# gnomAD: VEP only needs 6 INFO fields (AF/AC/AN/nhomalt/AF_nfe/AF_fin). The full r2.1.1 exome file is
# ~51 GB with 869 INFO fields and ~89 % of VEP time went into reading them. The slimmed copy
# (scripts/make_gnomad_slim.sh; same 17,209,972 records) gave byte-identical VEP tables and candidates.
GNOMAD="${VINCAS_GNOMAD:?set VINCAS_GNOMAD}"
[ -f "$GNOMAD" ] || { echo "  ERROR: gnomAD not found: $GNOMAD" >&2; exit 6; }
PY="${VEP_PY:-python3}"
SID="$1"; SRC="${2%$'\r'}"
mkdir -p "$ROOT/out" "$ROOT/vincas_out"
echo "######## $SID ########"
echo "  [1/4] pre-processing (chr stripping + assembly guard)..."
bash "$SCRIPTS/02_preprocess.sh" "$SID" "$SRC"; rc=$?
if [ $rc -ne 0 ]; then echo "  pre-processing failed/skipped (rc=$rc)"; exit $rc; fi
PREP="$ROOT/prepped/${SID}.vcf.gz"

# sex: chrX heterozygosity ratio (decision), chrY call count (sanity check only)
xhet=$(gzip -cd "$PREP" | grep -v "^#" | awk -F'\t' '$1=="X" && $10 ~ /^0[\/|]1/' | wc -l | tr -d ' ')
xhom=$(gzip -cd "$PREP" | grep -v "^#" | awk -F'\t' '$1=="X" && $10 ~ /^1[\/|]1/' | wc -l | tr -d ' ')
ycount=$(gzip -cd "$PREP" | grep -v "^#" | awk -F'\t' '$1=="Y"' | wc -l | tr -d ' ')
ratio=$(echo "scale=3; $xhet/($xhom+1)" | bc)
is_female=$(echo "$ratio > 0.7" | bc)
if [ "$is_female" -eq 1 ]; then SEX="female"; else SEX="male"; fi
echo "  sex: $SEX (chrX het/hom ratio=$ratio [het=$xhet hom=$xhom], Y=$ycount)"
if [ "$SEX" = "female" ] && [ "$ycount" -gt 500 ]; then echo "  WARNING: female call but Y=$ycount (mis-mapping, usually harmless)"; fi
if [ "$SEX" = "male" ] && [ "$ycount" -lt 200 ]; then echo "  WARNING: male call but Y=$ycount is low (check)"; fi

echo "  [2/4] VEP..."
# --hgvs/--check_existing/--sift/--polyphen were REMOVED: the split-vep format below has no column for
# them, so they were computed and discarded (~24 % of run time). Add the column to split-vep -f first
# if you put them back.
vep --offline --cache --dir_cache "$CACHE" --cache_version 115 --assembly GRCh37 --fasta "$FASTA" \
  -i "$PREP" -o "$ROOT/out/${SID}.vep.vcf.gz" \
  --vcf --compress_output bgzip --force_overwrite --fork 4 --no_stats \
  --symbol --canonical --mane --biotype \
  --custom file="$GNOMAD",short_name=gnomADe,format=vcf,type=exact,coords=0,fields=AF%AC%AN%nhomalt%AF_nfe%AF_fin

echo "  [3/4] split-vep..."
bcftools +split-vep "$ROOT/out/${SID}.vep.vcf.gz" \
  -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%Gene\t%SYMBOL\t%Consequence\t%CANONICAL\t%MANE_SELECT\t%gnomADe_AF\t%gnomADe_AC\t%gnomADe_nhomalt\t[%GT]\n' \
  -d -A tab 2>/dev/null > "$ROOT/out/${SID}.tsv"

echo "  [4/4] filter..."
"$PY" "$SCRIPTS/vincas_filter.py" --tsv "$ROOT/out/${SID}.tsv" \
  --xlsx "$THRESHOLDS" --sample-id "$SID" \
  --out "$ROOT/vincas_out/${SID}.candidates.tsv" --filter-pass-only --sex "$SEX"
echo "  DONE: vincas_out/${SID}.candidates.tsv"
