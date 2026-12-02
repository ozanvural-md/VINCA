#!/usr/bin/env bash
# Re-run ONLY the candidate filter (no VEP): out/<SID>.tsv files are already annotated.
#
# Use it to test a new threshold table or LOEUF cut-off. The previous candidate set (vincas_out/) is
# NOT touched; the new set goes to a separate folder so the two can be compared with 14_compare_runs.py.
# Sex and PASS-only settings are read from the existing .meta files (not recomputed) so that each sample
# is re-filtered exactly as in its original run. Resumable.
#
# Usage: bash workflow/04b_refilter.sh [parallel]
set -uo pipefail
ROOT="${VINCAS_ROOT:?set VINCAS_ROOT (source config/config.sh)}"
SCRIPTS="${VINCAS_SCRIPTS:?set VINCAS_SCRIPTS}"
PY="${VEP_PY:-python3}"
XLSX="${VINCAS_THRESHOLDS:?set VINCAS_THRESHOLDS}"
SRC_DIR="${VINCAS_REFILTER_FROM:-$ROOT/vincas_out}"
OUTDIR="${VINCAS_OUTDIR:-$ROOT/vincas_out_new}"
PARALLEL="${1:-4}"

export VINCAS_LOEUF="${VINCAS_LOEUF:-0.45}"

mkdir -p "$OUTDIR"
echo "threshold table : $XLSX"
echo "threshold       : LOEUF_v4<$VINCAS_LOEUF"
echo "output          : $OUTDIR   ($SRC_DIR is NOT modified)"
echo "parallel        : $PARALLEL"
echo

refilter_one() {
  local META="$1"
  local SID SEX PASS
  SID=$(awk -F'\t' '$1=="sample_id"{print $2}' "$META")
  [ -n "$SID" ] || { echo "  SKIP: no sample_id -> $META"; return; }
  [ -s "$OUTDIR/${SID}.candidates.tsv" ] && return          # resumable
  [ -s "$ROOT/out/${SID}.tsv" ] || { echo "  SKIP: out/${SID}.tsv missing"; return; }
  SEX=$(grep -o 'sex=[a-z]*' "$META" | head -1 | cut -d= -f2)
  PASS=$(grep -o 'pass_only=[A-Za-z]*' "$META" | head -1 | cut -d= -f2)
  local ARGS=(--tsv "$ROOT/out/${SID}.tsv" --xlsx "$XLSX" --sample-id "$SID"
              --out "$OUTDIR/${SID}.candidates.tsv" --sex "${SEX:-unknown}")
  [ "$PASS" = "True" ] && ARGS+=(--filter-pass-only)
  "$PY" "$SCRIPTS/vincas_filter.py" "${ARGS[@]}" >/dev/null 2>&1 \
    && echo "  ok $SID" || echo "  ERROR $SID"
}

i=0
for META in "$SRC_DIR"/*.candidates.tsv.meta; do
  [ -e "$META" ] || continue
  refilter_one "$META" &
  i=$((i+1))
  [ $((i % PARALLEL)) -eq 0 ] && wait
done
wait
echo
echo "DONE: $(ls "$OUTDIR"/*.candidates.tsv 2>/dev/null | wc -l | tr -d ' ') files -> $OUTDIR"
