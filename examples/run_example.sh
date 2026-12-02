#!/usr/bin/env bash
# End-to-end demo on two SYNTHETIC VCFs (public ClinVar variants, invented genotypes).
# Needs the reference data of config/config.sh and internet access for step 06 (public gnomAD v4.1 bucket).
# Usage: source config/config.sh && conda activate vep && bash examples/run_example.sh
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export VINCAS_ROOT="$HERE/run"
export VINCAS_SCRIPTS="${VINCAS_SCRIPTS:-$HERE/../workflow}"
rm -rf "$VINCAS_ROOT"; mkdir -p "$VINCAS_ROOT/logs" "$VINCAS_ROOT/vcf"
printf 'coded_id\tsource\tchr_prefix\tmito\tpath\n' > "$VINCAS_ROOT/logs/worklist.tsv"
i=0
for f in synthetic_female synthetic_male; do
  i=$((i+1))
  bgzip -c "$HERE/$f.vcf" > "$VINCAS_ROOT/vcf/$f.vcf.gz"; tabix -f -p vcf "$VINCAS_ROOT/vcf/$f.vcf.gz"
  printf 'PATIENT_%04d\tsynthetic\tno\tnone\t%s\n' "$i" "$VINCAS_ROOT/vcf/$f.vcf.gz" >> "$VINCAS_ROOT/logs/worklist.tsv"
done
bash "$VINCAS_SCRIPTS/04_run_batch.sh"
bash "$VINCAS_SCRIPTS/run_cohort.sh"
echo
echo "Merged table: $VINCAS_ROOT/review/all_candidates.v4.tsv"
cut -f1,2,6,12,13,14,15,16 "$VINCAS_ROOT/review/all_candidates.v4.tsv" | column -t -s $'\t'
