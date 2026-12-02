# VINCAS configuration — copy to config/config.sh (git-ignored) and edit the paths.
# Every workflow script reads these environment variables; nothing is hard-coded.
#   source config/config.sh && conda activate vep

# --- working directories -------------------------------------------------------------
export VINCAS_ROOT=/path/to/workdir           # prepped/, out/, vincas_out/, review/, logs/ are created here
export VINCAS_DATA_ROOT=/path/to/raw_vcfs      # root folder that holds the patient VCFs
export VINCAS_WORKLIST_PREFIX=""               # optional: path prefix stored in an old worklist, rewritten to VINCAS_DATA_ROOT
export VINCAS_SOURCE_RULES=""      # optional: "label:text,..." -> source label when text is in the file/folder name (step 00)
export VINCAS_SOURCE_PRIORITY=""   # optional: "labelA,labelB,..." -> which file is kept for a duplicated patient (step 01)
export VINCAS_ID_REGEX=""          # optional: regex for the sample code in VCF file names (step 01); empty = file name
export VINCAS_PHI_PATTERNS=""      # optional: local file, one regex per line (sample-code formats) for tools/phi_check.py
export VINCAS_NAME_LIST=""         # optional: local file of personal names for tools/phi_check.py
export VINCAS_SCRIPTS="$(cd "$(dirname "${BASH_SOURCE[0]}")/../workflow" && pwd)"

# --- reference data (GRCh37) ---------------------------------------------------------
export VINCAS_FASTA=/path/to/ref/Homo_sapiens.GRCh37.dna.primary_assembly.fa   # Ensembl GRCh37, plain contigs (1..22,X,Y)
export VINCAS_CHR_MAP="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/chr_rename.txt"
export VINCAS_VEP_CACHE=/path/to/vep_cache     # Ensembl VEP cache 115, GRCh37 (homo_sapiens/115_GRCh37)
export VINCAS_GNOMAD=/path/to/gnomad.slim.vcf.gz          # gnomAD exomes r2.1.1, 6 INFO fields (scripts/make_gnomad_slim.sh)
export VINCAS_CHAIN=/path/to/hg19ToHg38.over.chain.gz     # UCSC liftOver chain

# --- gene-level tables ---------------------------------------------------------------
export VINCAS_THRESHOLDS=/path/to/thresholds.xlsx         # built by scripts/build_thresholds.py
export VINCAS_MEDIA2=/path/to/media-2.tsv                 # preprint Supplementary Dataset 2 (OMELET, DisPo, LOEUF_MIS score column)
export VINCAS_HPO_GTP=/path/to/genes_to_phenotype.txt     # HPO annotation release used for the OMIM flag
export VINCAS_HPO_HPOA=/path/to/phenotype.hpoa

# --- thresholds used in the original run of this study (see docs/methods.md) ----------------------
export VINCAS_LOEUF=0.45        # truncating: LOEUF_v4 < 0.45 = most constrained 17.8 % of genes
export VINCAS_COHORT_MAX=5      # original run: a variant seen in > 5 patients is flagged as a recurrent artefact (code default 7)
