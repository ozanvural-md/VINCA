#!/usr/bin/env bash
# Batch driver: runs every sample of logs/worklist.tsv (written by 01_dedup_vcfs.py) through
# 03_annotate_sample.sh. Resumable (existing candidates are skipped) and fault-tolerant (a failing
# sample does not stop the batch).
# Usage:  source config/config.sh && conda activate vep && bash workflow/04_run_batch.sh [from] [to]
#   e.g.  bash 04_run_batch.sh          # all samples
#         bash 04_run_batch.sh 1 20     # only PATIENT_<1..20>
set -uo pipefail
ROOT="${VINCAS_ROOT:?set VINCAS_ROOT (source config/config.sh)}"
SCRIPTS="${VINCAS_SCRIPTS:?set VINCAS_SCRIPTS}"
OLD_PREFIX="${VINCAS_WORKLIST_PREFIX:-}"               # optional absolute prefix stored in the worklist
DATA_ROOT="${VINCAS_DATA_ROOT:-}"                      # ... rewritten to this root (portable paths)
TSV="$ROOT/logs/worklist.tsv"
SOURCE_FILTER="${VINCAS_SOURCE:-}"                     # empty = all; otherwise one source label
LOGDIR="$ROOT/logs/batch"; mkdir -p "$LOGDIR"
STATUS="$ROOT/logs/batch_status.tsv"
[ -f "$STATUS" ] || printf 'time\tcoded_id\tsource\tstatus\trc\tn_candidates\n' > "$STATUS"
FROM="${1:-1}"; TO="${2:-999999}"

total=$(($(wc -l < "$TSV")-1)); i=0
echo "=== BATCH STARTED ($(date '+%F %T')) - range: $FROM..$TO / total $total ==="
while IFS=$'\t' read -r SID source chrp mito path; do
  i=$((i+1)); path="${path%$'\r'}"
  if [ -n "$OLD_PREFIX" ] && [ -n "$DATA_ROOT" ]; then
    case "$path" in "$OLD_PREFIX"/*) path="${DATA_ROOT}${path#$OLD_PREFIX}";; esac
  fi
  num=$((10#${SID##*_}))                       # PATIENT_<n> -> n
  [ "$num" -lt "$FROM" ] && continue
  [ "$num" -gt "$TO" ] && continue
  [ -n "$SOURCE_FILTER" ] && [ "$source" != "$SOURCE_FILTER" ] && continue
  CAND="$ROOT/vincas_out/${SID}.candidates.tsv"
  SKIP="$ROOT/vincas_out/${SID}.skipped"
  if [ -f "$CAND" ]; then echo "[$num/$total] $SID - already done, skip"; continue; fi
  if [ -f "$SKIP" ]; then echo "[$num/$total] $SID - skipped before ($(cat "$SKIP"))"; continue; fi
  if [ -n "${VINCAS_DRY_RUN:-}" ]; then echo "[$num/$total] $SID ($source) - WOULD RUN (dry-run)"; continue; fi
  echo "[$num/$total] $SID ($source) running..."
  bash "$SCRIPTS/03_annotate_sample.sh" "$SID" "$path" > "$LOGDIR/${SID}.log" 2>&1; rc=$?
  ts="$(date '+%F %T')"
  if [ "$rc" -eq 3 ] || [ "$rc" -eq 5 ]; then   # GRCh38 (3) or multi-sample (5) -> permanent skip
    if [ "$rc" -eq 3 ]; then echo "hg38/wrong-assembly" > "$SKIP"; else echo "multi-sample-VCF" > "$SKIP"; fi
    st="SKIPPED"; n=0
  elif [ -f "$CAND" ]; then
    n=$(($(wc -l < "$CAND")-1)); st="done"
  else
    n=0; st="ERROR"                             # no candidates file -> retried on resume
  fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$ts" "$SID" "$source" "$st" "$rc" "$n" >> "$STATUS"
  echo "    -> $st (rc=$rc, candidates=$n)"
done < <(tail -n +2 "$TSV")
echo "=== BATCH FINISHED ($(date '+%F %T')) ==="
echo "Summary:"; tail -n +2 "$STATUS" | cut -f4 | sort | uniq -c
