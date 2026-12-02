# VINCA: re-annotation of archived clinical exome VCFs (truncating variants)

**VINCA** (Vertical In-house Candidate-gene Analysis) reanalyses a clinical exome cohort from Turkey, a
population with a high rate of consanguineous marriage.

1. One pooled collection of patient VCFs (GRCh37) is re-annotated with one
   current annotation stack, so they can be compared with each other and with updated databases.
2. Per-patient candidate variants are merged into one cohort table.
3. Gene-level scores are added: LOEUF, LOEUF-MIS, OMELET and Discovery Potential.

This repository covers truncating (loss-of-function) variants. The missense analysis is a separate
study and is not included.

No patient data is included. The code runs on your own VCFs. A synthetic example (public ClinVar
variants with invented genotypes) shows the whole chain.

```mermaid
flowchart LR
  A[Patient VCFs<br/>GRCh37] --> B[00-01 inventory<br/>and deduplication]
  B --> C[02 normalise<br/>bcftools]
  C --> D[03 VEP 116 / cache 115<br/>+ gnomAD r2.1.1]
  D --> E[truncating filter<br/>LOEUF / AF / nhomalt]
  E --> F[05 liftover hg38]
  F --> G[06 gnomAD v4.1<br/>second filter]
  G --> I[08 cohort merge<br/>recurrence flag]
  I --> J[09-13 OMIM, OMELET/DisPo/LOEUF-MIS,<br/>NMD, VAF, gene list]
  J --> L[15 HET truncating rules<br/>corrected repeat-cluster rule]
  E -. 04b re-filter .-> K[14 compare runs]
```

## Quick start
```bash
conda env create -f environment/vep_env.yml && conda activate vep
bash tools/install_hooks.sh                          # privacy check before every commit
bash scripts/download_references.sh /path/to/refs   # ~90 GB, checks the versions used
cp config/config.example.sh config/config.sh       # edit the paths
source config/config.sh
python3 scripts/build_thresholds.py data_loeuf_v4_clean.xlsx "$VINCAS_THRESHOLDS"
bash examples/run_example.sh                         # synthetic demo, about 1 minute
```

To run on your own data:
```bash
python3 workflow/00_vcf_inventory.py /path/to/vcfs "$VINCAS_ROOT/logs/vcf_inventory.tsv"
python3 workflow/01_dedup_vcfs.py "$VINCAS_ROOT/logs/vcf_inventory.tsv" "$VINCAS_ROOT/logs/"
bash workflow/04_run_batch.sh          # per sample: 02 preprocess -> 03 VEP -> filter (resumable)
bash workflow/run_cohort.sh            # cohort: 05 ... 13, then 15 (HET truncating rules)
```

Reference data and versions are listed in [docs/versions.md](docs/versions.md);
`scripts/download_references.sh` fetches them. The two preprint files are placed by hand; they come with the
[preprint](https://www.medrxiv.org/content/10.64898/2026.03.23.26349081v1).

Further documentation:
- [docs/methods.md](docs/methods.md): every step and threshold
- [docs/output_columns.md](docs/output_columns.md): every output column and value
- [docs/turkish_terms.md](docs/turkish_terms.md): the Turkish file, column and value names of the original
  run and their English names in this repository

## Reproducibility
- The gene threshold table is rebuilt from the public preprint file. It is identical to the table used.
- The repository scripts were re-run locally on stored data of the original cohort. See
  [docs/methods.md](docs/methods.md#reproducibility-checks) for what was compared and the results.
- `pytest tests/` runs 17 unit tests of the filter rules, the HET truncating rules and helper functions.

## Data availability and privacy
Patient VCFs and every derived table contain personal health information. They are not shared;
any access needs ethics committee approval.

`tools/phi_check.py` looks for sample identifiers, secrets, machine paths and data files. It runs in two
places:
- before every commit, through the git hook installed by `tools/install_hooks.sh`;
- on every push, together with the unit tests (`.github/workflows/checks.yml`).

## Türkçe özet
VINCA, akraba evliliğinin sık olduğu Türk klinik ekzom kohortunun yeniden analizidir. Bu depodaki kod
tek bir toplu VCF koleksiyonu üzerinde çalışır:
1. Hasta VCF'leri (GRCh37) güncel veritabanlarıyla
   (VEP 116, gnomAD r2.1.1 ve v4.1) tek tip yeniden anote edildi. Böylece güncellemelerle
   kıyaslanabilir hale geldi.
2. Hasta başına aday varyantlar tek kohort tablosunda birleştirildi.
3. Gen düzeyi skorlar eklendi: LOEUF, LOEUF-MIS, OMELET, DisPo.

Depo kesici (truncating) varyantları kapsar; missense analizi ayrı bir çalışmadır. Depoda hasta verisi
yoktur. Örnek, herkese açık ClinVar varyantlarından uydurma genotiplerle üretilmiş
sentetik VCF'lerle çalışır.

## Citation and licence
If you use this code, please cite the VINCA article (in preparation; see `CITATION.cff`). The code is
released under the MIT licence. Third-party data keep their own licences; see `THIRD_PARTY.md`.
