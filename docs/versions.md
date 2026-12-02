# Software and data versions (original run of this study)

| Component | Version / release | Used in |
|---|---|---|
| Ensembl VEP | 116.0 (bioconda `ensembl-vep=116.0`) | 03, 11 |
| VEP cache | 115, GRCh37, indexed (`homo_sapiens_vep_115_GRCh37.tar.gz`; GENCODE 19) | 03, 11 |
| Reference genome | Ensembl GRCh37 primary assembly FASTA (release 115 folder; sha256 of the decompressed file `3a3872e7bdd1532fdbfbc3afd70c04ff8a12a109319ae050c91d962f32e16a4f`) | 02, 03, 11 |
| bcftools / htslib | 1.23.1 | 02, 03, 06, 13 |
| Python (vep env) | 3.12.13; openpyxl 3.1.5; pyliftover 0.4.1 | all Python steps |
| gnomAD exomes | r2.1.1 sites, 6 INFO fields kept (`scripts/make_gnomad_slim.sh`; 17,209,972 records) | 03 |
| gnomAD exomes | v4.1 sites, public bucket `gcp-public-data--gnomad/release/4.1/vcf/exomes` (remote tabix) | 06 |
| liftOver chain | UCSC `hg19ToHg38.over.chain.gz` (sha256 `5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d`) | 05 |
| Gene constraint | LOEUF_v4, preprint `Figure_6/data/data_loeuf_v4_clean.xlsx` (sha256 `c1169e40226f26440793c4f9fa0a1f9d2785aad09859011a6688df2d2bfd312d`) | threshold table |
| OMELET, DisPo, LOEUF_MIS | preprint Supplementary Dataset 2, `media-2.tsv` (sha256 `7c1bf2624351bb8440f448d5c18559a93ca54d06a02302b714d200d8e8ad6eb6`) | 10 |
| HPO annotations | `phenotype.hpoa` release v2025-01-16; `genes_to_phenotype.txt` release v2026-06-23 (the original run used these two different releases) | 09, 14 |

The preprint is Guez, Karczewski, Samocha et al., *Integrating 730,947 exome sequences with clinical
literature improves gene discovery*, medRxiv 2026.03.23.26349081
(<https://www.medrxiv.org/content/10.64898/2026.03.23.26349081v1>). Its code and data release is MIT
licensed (ATGU). `scripts/build_thresholds.py` rebuilds the threshold table from it.

Two environment files are provided:
- `environment/vep_env.lock.yml`: the exact conda export of the environment used (macOS, osx-64).
- `environment/vep_env.yml`: the portable minimum.
