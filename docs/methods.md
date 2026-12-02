# Methods: VCF re-annotation, cohort merge and gene-level scores (truncating variants)

This document describes how one pooled collection of clinical exome VCFs (GRCh37) was analysed for
**truncating (loss-of-function) variants**. The VCFs were re-annotated with one current annotation stack
so that they could be compared on equal terms, with each other and with updated databases. The
per-patient candidates were then merged into one cohort table and gene-level scores were added. Each step
below names the script that implements it.

- Exact versions: [versions.md](versions.md)

**Not in this repository:** the missense analysis (a separate study) and clinical review.

## 1. Inventory and deduplication: `00_vcf_inventory.py`, `01_dedup_vcfs.py`
The inventory lists every VCF file with its source label, chr prefix, mitochondrial contig name,
assembly hint and readability.

The sample code is parsed from the file name with a local pattern (`VINCAS_ID_REGEX`; without it, the
file name itself is the code). When a patient has several files, one is kept by
source priority. Source labels and their order are set locally (`VINCAS_SOURCE_RULES`,
`VINCAS_SOURCE_PRIORITY`); without them the label is the top-level folder name. The kept file gets a coded running ID
(`PATIENT_` + number). The worklist that links each code to its file stays with the study team and is never published.
Output tables carry only the code.

## 2. Pre-processing: `02_preprocess.sh`
- **Single-sample guard.** Multi-sample VCFs are skipped, because they would shift the genotype columns.
- **Assembly guard.** GRCh38 files are skipped. Detection uses the chr1 contig length or `##reference`.
- **Clean-up.** All INFO fields are dropped (VEP re-annotates everything). `chr` prefixes are removed and
  only chromosomes 1–22, X and Y are kept.
- **Normalisation.** `bcftools norm -m -any -f GRCh37.fa` splits multiallelic sites, left-aligns indels
  and checks REF against the FASTA. gVCF `<NON_REF>` alleles are removed.

## 3. Sex inference: `03_annotate_sample.sh`
Sex is inferred from the ratio of heterozygous to homozygous chrX calls: female when het/(hom+1) > 0.7.
The chrY call count is only a sanity warning. The inferred sex decides whether male chrX/Y calls are
treated as hemizygous.

## 4. Re-annotation with VEP: `03_annotate_sample.sh`
Ensembl VEP 116.0 runs offline with cache 115 (GRCh37) and `--symbol --canonical --mane --biotype`.

gnomAD exomes r2.1.1 is added as an exact-match custom track. Only six fields are kept: AF, AC, AN,
nhomalt, AF_nfe and AF_fin (see `scripts/make_gnomad_slim.sh`).

`bcftools +split-vep` then writes one row per transcript consequence: CHROM, POS, REF, ALT, FILTER, Gene,
SYMBOL, Consequence, CANONICAL, MANE_SELECT, gnomAD AF/AC/nhomalt and GT.

## 5. Truncating candidate filter: `vincas_filter.py`
The filter keeps PASS calls on the MANE Select or Ensembl canonical transcript. GRCh37 has no MANE, so
in practice this means the canonical transcript.

**Truncating consequences:** frameshift, stop_gained, stop_lost, start_lost, splice donor/acceptor and
splice_donor_5th_base.

**Gene constraint** (LOEUF_v4, section 6):

| Zygosity | Gene | gnomAD AF |
|---|---|---|
| HET | LOEUF_v4 < 0.45 (dominant) | < 1e-4 |
| HOM | any gene (recessive) | < 1e-2 |

Variants whose gene has no LOEUF_v4 value are not collected.

**gnomAD count gates.** A variant is dropped when nhomalt > 2. HET candidates are also dropped when
there are more than 2 heterozygous carriers (AC − 2·nhomalt).

**Hemizygous mode** (male X/Y, or a haploid GT): the variant is kept when AF < 1e-2, and only the
nhomalt gate applies. gnomAD nhomalt counts hemizygous males on chrX, and heterozygous carriers are
expected in X-linked recessive disease.

**Flags (rows are not removed):**
- multi-nucleotide calls (`MNV`);
- highly polymorphic or segmental-duplication genes (`polymorphic`): mucins, olfactory receptors,
  ANKRD36, NBPF and similar.

**Other rules:**
- One candidate is kept per (chrom, pos, gene).
- Compound heterozygosity is off by default: without phasing it was too noisy.
- Every output has a `.meta` sidecar with the script checksum, parameters, thresholds and counts.

## 6. Gene threshold table: `scripts/build_thresholds.py`
LOEUF_v4 comes from Guez, Karczewski, Samocha et al. (medRxiv 2026.03.23.26349081), file
`Figure_6/data/data_loeuf_v4_clean.xlsx` (19,058 genes kept).

LOEUF_v4 < 0.45 selects the most constrained 17.8 % of genes. The threshold was chosen without looking
at outcomes.

The script reproduces the values of the table used in the original run exactly.

## 7. hg38 liftover: `05_liftover_hg38.py`
Coordinates are lifted with the UCSC hg19ToHg38 chain (pyliftover). No row is dropped:
- `unmapped`: no hg38 position found;
- `neg_strand`: the hit is on the minus strand (check REF/ALT by hand);
- `multi`: there are several hits.

## 8. gnomAD v4.1 second filter: `06_gnomad_v4_cohort.py`
Every unique lifted position in the cohort is queried once against the public gnomAD v4.1 exome VCFs.
Queries use remote tabix, one per chromosome. Only positions are sent, never sample data.

Each candidate gets AF, AC, nhomalt and AF_grpmax. Candidates are **flagged, not removed**, when:
- grpmax ≥ 1e-4 for dominant or X-linked classes;
- grpmax ≥ 1e-2 for recessive classes;
- nhomalt > 2.

The raw heterozygote-count gate is not used. v4 has about six times the samples of v2, so a gate tuned
on v2 would flag ultra-rare variants.

Long remote streams can fail silently. The fetch is therefore chunked and retried. A chromosome that
still fails is marked `v4_fetcherr`, never "absent".

Two helper scripts fill only the v4 columns of rows that were not fetched:
- `06b_v4_fill_missing.py` re-fetches them.
- `06c_v4_fill_from_file.py` reads a raw fetch made on another machine (useful when the local network
  blocks the bucket) and applies the same fetch and flag functions.

## 9. hg38 variant column: `07_enrich.py`
Adds a paste-ready `hg38_variant` (chr-pos-ref-alt) column.

## 10. Cohort merge: `08_merge_cohort.py`, `08b_tsv2xlsx.py`
All per-sample tables are merged. Each row gets a `status`:

| Status | Meaning |
|---|---|
| `CLEAN-v4absent` | absent from gnomAD v4 |
| `CLEAN-v4rare` | in v4 but below the gates |
| `v4-frequent` | flagged by v4 |
| `v4-fetch-failed` | v4 fetch failed |
| `lift-*` | not lifted to hg38 |
| `cohort-recurrent` | the same variant occurs in more than K patients (K = 5 in the original run) |

`cohort-recurrent` marks a likely recurrent sequencing or mapping artefact, even when the variant is rare in
gnomAD. It overrides the other statuses.

Nothing is deleted; `cohort_n` stays as a column.

All columns and values are explained in [output_columns.md](output_columns.md).

## 11. Gene-level layers: `09`–`13`
- **`09_omim_flag.py`:** marks OMIM disease genes from HPO `genes_to_phenotype` and `phenotype.hpoa`.
  Adds `omim` (YES/NO) and the disease names.
- **`10_gene_scores.py`:** adds four columns from Supplementary Dataset 2: OMELET_XGB, its percentile,
  the Discovery Potential percentile, and LOEUF_MIS (missense + pLoF constraint; information only, not a
  filter). Genes are matched on Ensembl ID first, then symbol. The scores are used for ranking only.
- **`11_lof_nmd.py`:** VEP runs once on the unique truncating variants to get exon numbers. Each variant
  gets an NMD class and an action:

  | Variant | NMD class |
  |---|---|
  | canonical splice, or PTC in a non-last exon | NMD expected |
  | PTC in the last exon or a single-exon gene | NMD escape |
  | start_lost or +5 splice | weak |

  Actions: `keep`, `low-priority`, `review`.
- **`12_candidate_genes.py`:** keeps rows with status CLEAN, OMIM NO, LoF action `keep` and no artefact
  flag. Genes are ranked by number of patients, then OMELET percentile.
- **`13_vaf_flag.py`:** computes the allele fraction from FORMAT/AD of the pre-processed VCF. VAF < 40 %
  is flagged as possible mosaicism or artefact.

## 12. Comparing runs: `04b_refilter.sh`, `14_compare_runs.py`
The annotated per-sample tables (`out/*.tsv`) are kept, so the filter can be re-run with a new threshold
table or cut-off without re-running VEP. The old candidate set is never overwritten.

`14_compare_runs.py` compares two runs:
- candidates per patient and in total;
- unique genes, and genes gained or lost;
- how many known dominant genes (HPO) are caught;
- optional genes to follow.

## 13. Rules for heterozygous truncating candidates: `15_het_truncating_rules.py`
Most rare heterozygous truncating calls are either artefacts or inherited, not de novo. Before parental
testing, the step therefore asks four questions of every HET call with a strict LoF consequence
(stop_gained, frameshift, canonical ±1/2 splice).

This step selects no new candidates. It sorts HET calls that have already passed the truncating filter
(step 5, LOEUF_v4 < 0.45). The LOEUF cut-offs below (0.6, 0.35, 0.20) are a second, stricter sorting
and do not replace 0.45. With a gene table they apply to that table's LOEUF, which is not on the same
scale as LOEUF_v4; without one they apply to the row's LOEUF_v4.

**1. Is it a real loss-of-function call?** The call is eliminated when any of these holds:
- the gene belongs to an artefact-prone family, or has a paralog with ≥ 90 % identity;
- the gene has a coding repeat or poly-Q region;
- the call is in a **repeat/alignment cluster**: within 60 bp of the same gene, ≥ 3 people carry
  ≥ 3 different indels;
- two indels of the same sample within 30 bp **restore the reading frame** together (net length a
  multiple of 3). If they do not, the call is only flagged for IGV;
- VAF is outside 35–65 %, or DP < 10.

NMD escape (step 11) goes to its own basket.

**2. Is it really rare?**
- gnomAD AF ≤ 2e-6 or absent, checked against r2.1.1 AF and v4.1 grpmax.
- One carrier in the cohort. Recurrence eliminates the call: carriers in one family (`--family-map`)
  point to an inherited variant; otherwise it is recurrence across the cohort.

**3. Does the gene fit a model?**

| Model | Meaning | Rule |
|---|---|---|
| A | known monoallelic gene | G2P definitive/strong/moderate, and LOEUF < 0.6 or sHet ≥ 0.05 |
| B | constrained new gene | LOEUF < 0.35 with ≥ 10 expected LoF, or sHet ≥ 0.1 |
| C | recessive gene | single HET |

The G2P, sHet, expected-LoF and paralog columns come from an optional gene table (`--gene-table`).
Without it, only the row's LOEUF is used. OMIM disease genes form a separate basket.

**4. Is de novo plausible?** The number of rare homozygous calls a person carries is a consanguinity
proxy. People in the top 25 % are flagged, and the recessive model is tried first.

**Baskets:**

| Basket | Content |
|---|---|
| `A_KNOWN_GENE` | model A, no elimination reason |
| `B_NEW_GENE` | model B with phenotype support (`--phenotype`) |
| `B_AWAITING_PHENOTYPE` | model B without phenotype support |
| `C_RECESSIVE_SINGLE_HET` | model C with phenotype support |
| `NMD_ESCAPE` | NMD escape |
| `OMIM_GENE` | OMIM disease gene |
| `ELIMINATED` | eliminated |

**Priority score** (higher first):

| Component | Points |
|---|---|
| LOEUF ≤ 0.20 / ≤ 0.35 | +2 / +1 |
| sHet ≥ 0.30 | +1 |
| VAF 40–60 % with DP ≥ 20 | +1 |
| consanguinity flag | −2 |
| people with a clean HET truncating call in the gene: 1 / 2 / ≥ 3 | +1 / 0 / −2 |

**Corrected repeat-cluster rule.** The original run counted every call when looking for clusters.
Low-VAF calls, which are often artefacts themselves, could then form a cluster and remove a clean call
next to them. Now calls with a known VAF below 30 % do not count towards a cluster; calls with unknown VAF still count.
`--cluster-min-vaf 0` reproduces the original rule. Both behaviours are covered by unit tests.

**How this differs from the original run.** Person, family and phenotype links are optional inputs
keyed by coded IDs (`--person-map`, `--family-map`, `--phenotype`). Apart from the corrected cluster
rule, NMD escape uses the exon-based class of step 11 and the priority score has fewer components.

## Reproducibility checks
- **Threshold table:** rebuilt from the public preprint file; identical to the table used.
- **Truncating filter:** re-run on the stored VEP tables of an evenly spaced sample of patients. It
  reproduces the original truncating candidates byte for byte.
- **Full per-sample chain** (pre-processing, VEP, split-vep, filter): re-run with the repository scripts
  on stored patient data. The annotation table and the truncating candidates are identical to the
  original (columns this workflow no longer adds were left out of the comparison).
- `tests/` (17 unit tests) and `examples/run_example.sh` (two synthetic VCFs, full chain, 19 rows) pass.
- **English names:** the original run used Turkish file, column and value names
  ([turkish_terms.md](turkish_terms.md)). The checks above were made with those names. The English
  version was then run next to the Turkish one on the example data; after renaming, every output was
  identical.
