#!/usr/bin/env bash
# Single-sample pre-processing: strip "chr" (chr1 -> 1) + assembly guard (skip GRCh38) + normalise.
# Output: $VINCAS_ROOT/prepped/<SID>.vcf.gz (+ .tbi). Used both for single runs and the batch.
# Usage: bash 02_preprocess.sh <SID> <vcf_path>
# Exit codes: 0 = ok, 2 = file missing, 3 = GRCh38 skipped, 4 = empty output, 5 = multi-sample VCF skipped
set -uo pipefail
ROOT="${VINCAS_ROOT:?set VINCAS_ROOT (source config/config.sh)}"
FASTA="${VINCAS_FASTA:?set VINCAS_FASTA}"
MAP="${VINCAS_CHR_MAP:?set VINCAS_CHR_MAP}"
SID="$1"; SRC="${2%$'\r'}"   # trim a possible CRLF tail
mkdir -p "$ROOT/prepped"
OUT="$ROOT/prepped/${SID}.vcf.gz"

if [ ! -f "$SRC" ]; then echo "  ERROR: file not found: $SRC"; exit 2; fi

# --- multi-sample guard: the pipeline assumes one sample; >1 sample shifts [%GT] columns -> silent corruption ---
nsmp=$(bcftools query -l "$SRC" 2>/dev/null | wc -l | tr -d ' ')
if [ "${nsmp:-0}" -gt 1 ]; then
  echo "  SKIP: multi-sample VCF ($nsmp samples) - would silently break the single-sample pipeline"; exit 5
fi

# --- assembly guard: chr1 contig length + ##reference fallback ---
#  GRCh37 = 249250621, GRCh38 = 248956422. Some vendor files have no contig length
#  (##contig=<ID=1>) but carry ##reference=hg19, so both are checked.
hdr=$(bcftools view -h "$SRC" 2>/dev/null)
len=$(printf '%s\n' "$hdr" | sed -nE 's/^##contig=<ID=(chr)?1,length=([0-9]+).*/\2/p' | head -1)
if [ "$len" = "248956422" ] || printf '%s\n' "$hdr" | grep -qiE '^##reference=.*(hg38|grch38)'; then
  echo "  SKIP: GRCh38/hg38 (chr1=${len:-NA}) - wrong assembly"; exit 3
fi
if [ -n "$len" ] && [ "$len" != "249250621" ]; then
  echo "  WARNING: unexpected chr1 length ($len) - assuming GRCh37"
fi

# --- pre-processing ---
#  1) drop ALL INFO + rename chr -> plain. INFO is not used downstream (VEP re-annotates); some files
#     also carried malformed INFO cardinality that crashed "bcftools norm -m" (split_info_string).
#  2) primary chromosomes only (1-22, X, Y): mitochondria and alt/random contigs are dropped
#  3) split multiallelics + left-align + check REF against the FASTA
#  4) defensive: drop gVCF <NON_REF> symbolic alleles
bcftools annotate -x INFO --rename-chrs "$MAP" "$SRC" -Ou 2>/dev/null \
  | bcftools view -t 1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,X,Y -Ou 2>/dev/null \
  | bcftools norm -m -any -f "$FASTA" -Ou 2>/dev/null \
  | bcftools view -e 'ALT="<NON_REF>"' -Oz -o "$OUT" 2>/dev/null
tabix -f -p vcf "$OUT" 2>/dev/null

n=$(bcftools view -H "$OUT" 2>/dev/null | wc -l | tr -d ' ')
if [ "${n:-0}" -lt 1 ]; then echo "  ERROR: empty output ($OUT)"; exit 4; fi
echo "  prepped: ${SID}.vcf.gz  ($n variants, chr1=$len)"
