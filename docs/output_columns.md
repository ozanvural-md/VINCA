# Output columns and values

This page explains every column and value the workflow writes. The original run of this study used
Turkish names for some of them; [turkish_terms.md](turkish_terms.md) maps those names to the English
ones used here.

## 1. Per-sample candidates: `vincas_out/<SID>.candidates.tsv` (filter, step 03)

| Column | Meaning |
|---|---|
| `sample_id` | coded patient ID (`PATIENT_` + number) |
| `chrom`, `pos`, `ref`, `alt` | GRCh37 variant (plain contigs, normalised) |
| `ensg`, `symbol` | Ensembl gene ID and symbol (canonical transcript) |
| `flow` | `truncating`, `hemizygous_truncating` or `comp_het` (only when `--comphet` is set; off in the original run) |
| `consequence` | VEP consequence terms (`&`-separated) |
| `zygosity` | `HET`, `HOM` or `HEMI` |
| `hemizygous` | `hemi` (male X/Y or haploid call) or `diploid` |
| `loeuf` | LOEUF_v4 of the gene (threshold table) |
| `gnomad_af` | gnomAD r2.1.1 exome AF (`.` = absent) |
| `gene_class` | see the table below |
| `match_type` | how the gene was found in the threshold table: `ensg` or `symbol` |
| `warning` | warning flags, `;`-separated, `.` = none: `MNV` (multi-nucleotide call), `polymorphic` (polymorphic / segmental-duplication gene), `cluster` (comp-het alleles within 20 bp) |

`gene_class` values:

| Value | Meaning |
|---|---|
| `LoF-intolerant/dominant` | HET in a constrained gene (LOEUF_v4 < 0.45) |
| `LoF-intolerant/recessive(HOM)` | HOM in a constrained gene |
| `LoF-tolerant/recessive` | HOM in a non-constrained gene |
| `X-linked/LoF-intolerant`, `X-linked/LoF-tolerant` | hemizygous, by gene constraint |
| `comp-het/recessive(phase?)` | compound-heterozygous candidate, phase unknown |

Each file has a `.meta` sidecar: script checksum, parameters (AF limits, sex, PASS-only), thresholds,
number of candidates, number of flagged rows and the same-position deduplication count.

## 2. Liftover and gnomAD v4.1 columns (steps 05–07)

| Column | Meaning |
|---|---|
| `hg38_chrom`, `hg38_pos` | lifted position (`.` if not lifted) |
| `lift_status` | `ok`, `unmapped`, `multi` (several hits), `neg_strand` (minus-strand hit; check REF/ALT by hand), `bad_pos` |
| `hg38_variant` | `chrN-pos-ref-alt`, ready to paste into genome browsers (`.` unless `lift_status` is `ok`) |
| `v4_af`, `v4_ac`, `v4_nhomalt`, `v4_grpmax` | gnomAD v4.1 exome AF, AC, homozygote count, AF_grpmax. `v4_af` = `absent` means absent from v4; `?` means the fetch failed |
| `v4_flag` | `;`-separated: `v4_af_dom` (grpmax ≥ 1e-4, dominant / X-linked class), `v4_af_res` (grpmax ≥ 1e-2, recessive class), `v4_nhomalt` (> 2 homozygotes), `v4_fetcherr` (fetch failed; re-run 06b) |

## 3. Cohort table: `review/all_candidates.v4.tsv` / `.xlsx` (step 08)
The first columns are added in front of all candidate columns:

| Column | Meaning |
|---|---|
| `status` | cohort status (below) |
| `cohort_n` | number of patients carrying the same variant (chrom:pos:ref:alt) |
| `source` | source label of the patient's VCF (step 00; set locally) |

`status` values, in sort order:

| Value | Meaning |
|---|---|
| `CLEAN-v4absent` | lifted, absent from gnomAD v4 (strongest candidates) |
| `CLEAN-v4rare` | in v4 but below every gate |
| `CLEAN-v4pending` | v4 not applied yet (only with `VINCAS_NOV4=1`) |
| `cohort-recurrent` | the variant is in more than K patients (K = 5 in the original run). Likely a recurrent sequencing or mapping artefact; overrides every other status |
| `v4-frequent` | flagged by `v4_flag` |
| `v4-fetch-failed` | gnomAD v4 could not be fetched |
| `lift-unmapped`, `lift-neg_strand` | not lifted to hg38 |

## 4. Gene-level layers (steps 09–11), added to the cohort table

| Column | Meaning |
|---|---|
| `omim` | `YES` = gene has an OMIM disease in HPO annotations; `NO` = no OMIM disease |
| `omim_phenotype` | up to 5 OMIM disease names |
| `omelet_xgb`, `omelet_xgb_pct` | OMELET_XGB score and its genome-wide percentile (preprint Supplementary Dataset 2) |
| `dispo_pct` | Discovery Potential percentile (constrained but little characterised) |
| `loeuf_mis` | LOEUF_MIS (missense + pLoF constraint); information only, not a filter |
| `lof_confidence` | NMD class (below) |
| `lof_action` | `keep` · `low-priority` (NMD escape or weak LoF) · `review` (exon unknown) |

`lof_confidence` values:

| Value | Meaning |
|---|---|
| `NMD-triggering` | NMD expected: canonical splice, or premature stop in a non-last exon |
| `NMD-escape-last-exon` | NMD escape: last exon |
| `NMD-escape-single-exon` | NMD escape: single-exon gene |
| `weak-start-lost`, `weak-splice-+5` | weak loss-of-function |
| `exon-unknown` | exon number not found |

## 5. Candidate gene list: `review/top_candidate_genes_v4[_vaf40].xlsx` (steps 12–13)
A row is kept when:
- `status` starts with CLEAN;
- `omim` = NO;
- `lof_action` = keep;
- `warning` = `.`.

**Sheet `candidate_genes`** (one row per gene):

| Column | Meaning |
|---|---|
| `n_patients` | patients |
| `n_variants` | distinct variants |
| `n_truncating`, `n_hemi` | rows by flow |
| `n_HET`, `n_HOM` | rows by zygosity |
| `omelet_xgb_pct`, `dispo_pct` | gene scores |
| `loeuf_min` | lowest LOEUF in the rows |
| `gene_class` | two most common classes |
| `patients` | patient IDs |
| `n_low_vaf(<40)` | variants with VAF < 40 % |

**Sheet `variant_detail`** (one row per variant): the candidate columns plus:

| Column | Meaning |
|---|---|
| `vaf_pct` | alt / (ref + alt) from FORMAT/AD of the pre-processed VCF |
| `dp_vcf` | ref + alt depth |
| `vaf_warning` | see below |

`vaf_warning` values:

| Value | Meaning |
|---|---|
| `.` | VAF at or above the threshold |
| `mosaic/artefact-suspected` | VAF below the threshold: possible mosaicism or artefact |
| `variant-not-found` | variant not found in the VCF |
| `no-AD` | no AD field |
| `no-VCF` | VCF missing |

## 6. Heterozygous truncating rules: `review/het_truncating.tsv` (step 15)
One row per HET call with a strict LoF consequence.

| Column | Meaning |
|---|---|
| `basket` | `A_KNOWN_GENE` (known monoallelic gene, not in OMIM) · `B_NEW_GENE` (constrained new gene with phenotype support) · `B_AWAITING_PHENOTYPE` (same, phenotype missing or weak) · `C_RECESSIVE_SINGLE_HET` (single HET in a recessive gene with phenotype support: look for a second allele) · `NMD_ESCAPE` (NMD escape) · `OMIM_GENE` (OMIM disease gene) · `ELIMINATED` (eliminated) |
| `priority_score` | sum of the score components (methods section 13); higher first |
| `vaf_pct`, `dp_vcf` | from the row, or from the pre-processed VCF when `--prepped` is given |
| `gene_path`, `gene_note` | gene model A / B / C / `-` and its evidence |
| `cohort_people` | people carrying this exact variant |
| `gene_people` | people with a clean HET truncating call in this gene |
| `pheno_fit` | `high` (score ≥ 0.7) · `medium` (≥ 0.55) · `low` · `none` |
| `reasons` | why the row was eliminated (`;`-separated) |
| `flags` | warnings that do not eliminate: VAF unknown, complex adjacent indel, consanguinity proxy high |

## 7. Logs (`logs/`, local only)

| File | Content |
|---|---|
| `vcf_inventory.tsv` | inventory: source, top folder, chr prefix, mito contig, FILTER values, example GT, assembly hint, readable, path |
| `worklist.tsv` | worklist: `coded_id`, `source`, `chr_prefix`, `mito`, `path` |
| `duplicates.tsv` | duplicates: number of versions and sources per patient |
| `batch_status.tsv` | batch log: time, ID, source, status (`done`, `SKIPPED`, `ERROR`), return code, number of candidates |

Files that contain paths stay local. They are excluded by `.gitignore`.
