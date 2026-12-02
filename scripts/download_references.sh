#!/usr/bin/env bash
# Downloads the public reference data used by the workflow into <dest> and checks the files against the
# versions used in the original run of this study. Total download is roughly 90 GB (VEP cache 24 GB, gnomAD 63 GB).
#
# Usage: bash scripts/download_references.sh <dest> [fasta|vepcache|gnomad|chain|hpo|all]   (default: all)
#
# Not downloaded here (place them by hand, see README):
#   - preprint files (Guez, Karczewski, Samocha et al., medRxiv 2026.03.23.26349081;
#       https://www.medrxiv.org/content/10.64898/2026.03.23.26349081v1):
#       Figure_6/data/data_loeuf_v4_clean.xlsx  and  Supplementary Dataset 2 (media-2.tsv)
#   - gnomAD v4.1 exomes: queried remotely by workflow/06_gnomad_v4_cohort.py, no download needed
set -euo pipefail
DEST="${1:?destination folder}"; WHAT="${2:-all}"
mkdir -p "$DEST"; cd "$DEST"

ENSEMBL=https://ftp.ensembl.org/pub/grch37/release-115
GNOMAD=https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1.1/vcf/exomes
HPO=https://github.com/obophenotype/human-phenotype-ontology/releases/download

sha() { if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -c1-64; else shasum -a 256 "$1" | cut -c1-64; fi; }
check() {   # file expected-sha256 label
  local got; got=$(sha "$1")
  if [ "$got" = "$2" ]; then echo "  OK   $3"; else echo "  DIFFERENT $3 (sha256 $got) - not the version used in the original run"; fi
}
get() { [ -s "$2" ] && echo "  have $2" || curl -fL --retry 3 -o "$2" "$1"; }

want() { [ "$WHAT" = all ] || [ "$WHAT" = "$1" ]; }

if want fasta; then
  echo "== GRCh37 FASTA (Ensembl release 115, primary assembly)"
  get "$ENSEMBL/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.dna.primary_assembly.fa.gz" Homo_sapiens.GRCh37.dna.primary_assembly.fa.gz
  [ -s Homo_sapiens.GRCh37.dna.primary_assembly.fa ] || gzip -dc Homo_sapiens.GRCh37.dna.primary_assembly.fa.gz > Homo_sapiens.GRCh37.dna.primary_assembly.fa
  [ -s Homo_sapiens.GRCh37.dna.primary_assembly.fa.fai ] || samtools faidx Homo_sapiens.GRCh37.dna.primary_assembly.fa 2>/dev/null || true
  check Homo_sapiens.GRCh37.dna.primary_assembly.fa 3a3872e7bdd1532fdbfbc3afd70c04ff8a12a109319ae050c91d962f32e16a4f "FASTA (decompressed)"
fi

if want vepcache; then
  echo "== Ensembl VEP cache 115, GRCh37 (indexed, ~24 GB)"
  get "$ENSEMBL/variation/indexed_vep_cache/homo_sapiens_vep_115_GRCh37.tar.gz" homo_sapiens_vep_115_GRCh37.tar.gz
  mkdir -p vep_cache
  [ -d vep_cache/homo_sapiens/115_GRCh37 ] || tar -xzf homo_sapiens_vep_115_GRCh37.tar.gz -C vep_cache
  grep -q "^assembly	GRCh37" vep_cache/homo_sapiens/115_GRCh37/info.txt && echo "  OK   VEP cache 115_GRCh37"
fi

if want gnomad; then
  echo "== gnomAD exomes r2.1.1 sites (~63 GB) -> slimmed to 6 INFO fields"
  get "$GNOMAD/gnomad.exomes.r2.1.1.sites.vcf.bgz" gnomad.exomes.r2.1.1.sites.vcf.bgz
  get "$GNOMAD/gnomad.exomes.r2.1.1.sites.vcf.bgz.tbi" gnomad.exomes.r2.1.1.sites.vcf.bgz.tbi
  [ -s gnomad_slim/gnomad.slim.vcf.gz ] || bash "$(dirname "$0")/make_gnomad_slim.sh" gnomad.exomes.r2.1.1.sites.vcf.bgz gnomad_slim
  n=$(bcftools index -n gnomad_slim/gnomad.slim.vcf.gz)
  [ "$n" = "17209972" ] && echo "  OK   gnomAD slim: $n records" || echo "  DIFFERENT gnomAD slim: $n records (original run: 17209972)"
fi

if want chain; then
  echo "== UCSC hg19ToHg38 liftOver chain"
  get https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz hg19ToHg38.over.chain.gz
  check hg19ToHg38.over.chain.gz 5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d "liftOver chain"
fi

if want hpo; then
  echo "== HPO annotations (the original run used these two releases)"
  get "$HPO/v2025-01-16/phenotype.hpoa" phenotype.hpoa
  get "$HPO/v2026-06-23/genes_to_phenotype.txt" genes_to_phenotype.txt
  check phenotype.hpoa 8180403e2f5de0d8f41890e587d95077ce7f8bb8228d5d7b29dd358b70f0938c "phenotype.hpoa (v2025-01-16)"
  check genes_to_phenotype.txt 26cb7ee00c73b5777f6e5ad43323c941e1fcef1d191592f332d7929f3ea1ab3f "genes_to_phenotype.txt (v2026-06-23)"
fi

cat <<EOF

Done. Point config/config.sh to:
  VINCAS_FASTA=$PWD/Homo_sapiens.GRCh37.dna.primary_assembly.fa
  VINCAS_VEP_CACHE=$PWD/vep_cache
  VINCAS_GNOMAD=$PWD/gnomad_slim/gnomad.slim.vcf.gz
  VINCAS_CHAIN=$PWD/hg19ToHg38.over.chain.gz
  VINCAS_HPO_GTP=$PWD/genes_to_phenotype.txt
  VINCAS_HPO_HPOA=$PWD/phenotype.hpoa
Then add the two preprint files and run scripts/build_thresholds.py (see README).
EOF
