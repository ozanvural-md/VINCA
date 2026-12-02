# Synthetic example

`synthetic_female.vcf` (14 variants) and `synthetic_male.vcf` (10 variants) contain **public ClinVar
GRCh37 pathogenic variants (release 2026-08-16) with invented genotypes**. They do not describe any
real person. `make_synthetic_vcfs.py` regenerates them.

```bash
source config/config.sh && conda activate vep
bash examples/run_example.sh
```

The example runs the full chain (per-sample filter, liftover, gnomAD v4.1 lookup, cohort merge, OMIM,
OMELET/DisPo/LOEUF_MIS, LoF/NMD, candidate genes, VAF). It takes about 1 minute. The result is
19 candidate rows in `examples/run/review/all_candidates.v4.tsv`:
- heterozygous truncating variants in constrained genes (KMT2D, SATB2, ARID1B, SCN2A, KCNQ2, CHD7) are kept;
- homozygous truncating variants in recessive genes (PAH, CFTR, ACADM) are kept;
- the male's chrX variants (DMD, OTC) are kept as hemizygous;
- missense variants are ignored (this repository covers truncating variants only).

Step 15 writes `examples/run/review/het_truncating.tsv`. All 9 heterozygous calls with a strict LoF consequence
land in the `OMIM_GENE` basket, because the example uses well-known disease genes. The rules themselves are tested in
`tests/test_het_rules.py`.
