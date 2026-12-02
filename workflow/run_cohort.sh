#!/usr/bin/env bash
# Cohort step, run AFTER the per-sample batch (04_run_batch.sh) has produced vincas_out/PATIENT_*.candidates.tsv:
#   05 hg38 liftover -> 06 gnomAD v4.1 second filter (remote tabix, cohort-wide) -> 07 hg38_variant ->
#   08 merged review table -> 09 OMIM flag -> 10 OMELET/DisPo/LOEUF_MIS -> 11 LoF/NMD confidence ->
#   12 candidate gene list -> 13 VAF flag -> 15 rules for heterozygous truncating candidates.
# Usage: source config/config.sh && conda activate vep && bash workflow/run_cohort.sh
# Re-runnable. Step 06 needs internet (public gnomAD bucket); positions are sent, no sample data.
set -uo pipefail
ROOT="${VINCAS_ROOT:?set VINCAS_ROOT (source config/config.sh)}"
S="${VINCAS_SCRIPTS:?set VINCAS_SCRIPTS}"
PY="${VEP_PY:-python3}"
cd "$ROOT" || exit 1
mkdir -p review
step () { echo; echo "=== $* ==="; date "+%H:%M:%S"; }

step "05 hg38 liftover (all candidate files)"
n=0
for f in vincas_out/*.candidates.tsv; do
  [ -e "$f" ] || continue
  "$PY" "$S/05_liftover_hg38.py" --tsv "$f" --out "${f%.tsv}.hg38.tsv"; n=$((n+1))
done
echo "--- $n candidate files lifted ---"
ls vincas_out/PATIENT_*.candidates.hg38.tsv >/dev/null 2>&1 || { echo "ERROR: no .hg38.tsv (liftover failed?)"; exit 1; }

step "06 gnomAD v4.1 second filter (cohort, remote)"
"$PY" "$S/06_gnomad_v4_cohort.py" --tsvs vincas_out/PATIENT_*.candidates.hg38.tsv || exit 1

step "07 hg38_variant"
"$PY" "$S/07_enrich.py" --tsvs vincas_out/PATIENT_*.candidates.v4.tsv || exit 1

step "08 merged cohort review table"
"$PY" "$S/08_merge_cohort.py" || exit 1
"$PY" "$S/08b_tsv2xlsx.py" review/all_candidates.v4.tsv || exit 1     # numbers typed, status colour-coded

step "09 OMIM flag"
"$PY" "$S/09_omim_flag.py" review/all_candidates.v4.xlsx \
    --gtp "${VINCAS_HPO_GTP:?}" --hpoa "${VINCAS_HPO_HPOA:?}" --suffix _omim || exit 1

step "10 gene scores (OMELET / DisPo / LOEUF_MIS)"
"$PY" "$S/10_gene_scores.py" -i review/all_candidates.v4_omim.xlsx \
    -m "${VINCAS_MEDIA2:?}" -o review/all_candidates.v4_omim_scores.xlsx || exit 1

step "11 LoF/NMD confidence (runs VEP once on unique truncating variants)"
"$PY" "$S/11_lof_nmd.py" -i review/all_candidates.v4_omim_scores.xlsx \
    -o review/all_candidates.v4.final.xlsx || exit 1

step "12 candidate gene list"
"$PY" "$S/12_candidate_genes.py" -i review/all_candidates.v4.final.xlsx \
    -o review/top_candidate_genes_v4.xlsx || exit 1

step "13 VAF flag (threshold 40)"
"$PY" "$S/13_vaf_flag.py" -i review/top_candidate_genes_v4.xlsx \
    -o review/top_candidate_genes_v4_vaf40.xlsx --prepped "$ROOT/prepped" --threshold 40 || exit 1

step "15 heterozygous truncating rules (corrected repeat-cluster rule)"
"$PY" "$S/15_het_truncating_rules.py" -i review/all_candidates.v4.final.xlsx \
    -o review/het_truncating.tsv --prepped "$ROOT/prepped" || exit 1

echo; echo "=== COHORT CHAIN DONE ==="; date "+%H:%M:%S"
