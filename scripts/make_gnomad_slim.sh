#!/usr/bin/env bash
# Slim the gnomAD exomes r2.1.1 sites VCF to the 6 INFO fields VEP uses (AF, AC, AN, nhomalt, AF_nfe, AF_fin).
# Same records, ~381 MB instead of ~51 GB; VEP output was byte-identical in our tests and ~9x faster.
# Usage: bash scripts/make_gnomad_slim.sh <gnomad.exomes.r2.1.1.sites.vcf.bgz> <out_dir>   (vep conda env)
set -euo pipefail
SRC="${1:?gnomAD r2.1.1 exomes sites VCF (bgzip + tabix index)}"
OUT="${2:?output directory}"
KEEP='^INFO/AF,INFO/AC,INFO/AN,INFO/nhomalt,INFO/AF_nfe,INFO/AF_fin'
mkdir -p "$OUT/parts"
kirp_one() {
  c="$1"; o="$4/parts/${c}.vcf.gz"
  [ -s "$o" ] && { echo "  $c already done, skip"; return 0; }
  bcftools annotate -x "$2" -r "$c" --threads 2 -Oz -o "$o.tmp" "$3" 2>/dev/null \
    && mv "$o.tmp" "$o" && echo "  $c done" \
    || { echo "  $c ERROR"; rm -f "$o.tmp"; return 1; }
}
export -f kirp_one
echo "=== slimming started $(date '+%T')"
bcftools index -s "$SRC" 2>/dev/null | cut -f1 > "$OUT/chroms.txt"
xargs -P 6 -I{} bash -c 'kirp_one "$@"' _ {} "$KEEP" "$SRC" "$OUT" < "$OUT/chroms.txt"
FILES=(); while read -r c; do FILES+=("$OUT/parts/${c}.vcf.gz"); done < "$OUT/chroms.txt"
bcftools concat --threads 4 -Oz -o "$OUT/gnomad.slim.vcf.gz.tmp" "${FILES[@]}" 2>/dev/null
mv "$OUT/gnomad.slim.vcf.gz.tmp" "$OUT/gnomad.slim.vcf.gz"
tabix -p vcf -f "$OUT/gnomad.slim.vcf.gz"
echo "=== done $(date '+%T'): $(bcftools index -n "$OUT/gnomad.slim.vcf.gz") records"
