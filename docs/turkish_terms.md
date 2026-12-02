# Turkish terms of the original run

The original run of this study wrote Turkish file names, column names and values. This repository uses
English names; the logic is the same. The tables below map each original term to its English name, so
that outputs of the original run can be read next to outputs of this repository.

## Files, folders, sheets and IDs

| Original run | This repository |
|---|---|
| coded patient ID `HASTA_` + number | `PATIENT_` + number |
| `inceleme/` | `review/` |
| `tum_adaylar.v4.tsv` / `.xlsx` | `all_candidates.v4.tsv` / `.xlsx` |
| `tum_adaylar.no_v4.tsv` | `all_candidates.no_v4.tsv` |
| `tum_adaylar.v4_omim.xlsx` | `all_candidates.v4_omim.xlsx` |
| `tum_adaylar.v4_omim_skor.xlsx` | `all_candidates.v4_omim_scores.xlsx` |
| `tum_adaylar.v4.final.xlsx` | `all_candidates.v4.final.xlsx` |
| `en_guclu_aday_genler_v4[_vaf40].xlsx` | `top_candidate_genes_v4[_vaf40].xlsx` |
| sheets `aday_genler`, `varyant_detay` | `candidate_genes`, `variant_detail` |
| sheet `adaylar` (step 08b) | `candidates` |
| `het_kesici.tsv` | `het_truncating.tsv` |
| `vincas_out_yeni/` | `vincas_out_new/` |
| `logs/vcf_envanter.tsv` | `logs/vcf_inventory.tsv` |
| `logs/islenecek_vcfler.tsv` | `logs/worklist.tsv` |
| `logs/mukerrer_rapor.tsv` | `logs/duplicates.tsv` |
| `logs/batch_durum.tsv` | `logs/batch_status.tsv` |
| threshold table sheet `v4_geniş_birleşik_19372` | `LOEUF_v4` |

## Columns

| Original run | This repository |
|---|---|
| `durum` | `status` |
| `kohort_n` | `cohort_n` |
| `kaynak` | `source` |
| `uyari` | `warning` |
| `omim_fenotip` | `omim_phenotype` |
| `lof_guven` | `lof_confidence` |
| `lof_aksiyon` | `lof_action` |
| `n_hasta`, `n_varyant`, `hastalar` | `n_patients`, `n_variants`, `patients` |
| `n_dusuk_vaf(<40)` | `n_low_vaf(<40)` |
| `vaf_uyari` | `vaf_warning` |
| worklist `anon_id` | `coded_id` |
| duplicates `versiyon_sayisi`, `kaynaklar`, `tutulan_kaynak` | `n_versions`, `sources`, `kept_source` |
| batch log `zaman`, `durum`, `n_aday` | `time`, `status`, `n_candidates` |
| `.meta` keys `tarih`, `filtre_script`, `gen_listesi`, `girdi_tsv`, `parametreler`, `sabit_esikler`, `aday_sayisi`, `uyari_isaretli`, `ayni_poz_dedup` | `date`, `filter_script`, `gene_table`, `input_tsv`, `parameters`, `fixed_thresholds`, `n_candidates`, `flagged`, `same_position_dedup` |

## Values

| Column | Original run | This repository |
|---|---|---|
| `gene_class` | `LoF-intoleransli/dominant` | `LoF-intolerant/dominant` |
| | `LoF-intoleransli/resesif(HOM)` | `LoF-intolerant/recessive(HOM)` |
| | `LoF-toleransli/resesif` | `LoF-tolerant/recessive` |
| | `X-linked/LoF-intoleransli`, `X-linked/LoF-toleransli` | `X-linked/LoF-intolerant`, `X-linked/LoF-tolerant` |
| | `comp-het/resesif(faz?)` | `comp-het/recessive(phase?)` |
| `warning` | `polimorfik`, `kume` | `polymorphic`, `cluster` |
| `v4_af` | `yok` | `absent` |
| `status` | `TEMIZ-v4yok` | `CLEAN-v4absent` |
| | `TEMIZ-v4nadir` | `CLEAN-v4rare` |
| | `TEMIZ-v4beklemede` | `CLEAN-v4pending` |
| | `kohort-tekrar` | `cohort-recurrent` |
| | `v4-SIK` | `v4-frequent` |
| | `v4-cekilemedi` | `v4-fetch-failed` |
| `omim` | `VAR`, `YOK` | `YES`, `NO` |
| `lof_confidence` | `NMD-tetikler` | `NMD-triggering` |
| | `NMD-kacisi-son-ekson`, `NMD-kacisi-tek-ekson` | `NMD-escape-last-exon`, `NMD-escape-single-exon` |
| | `zayif-start-lost`, `zayif-splice-+5` | `weak-start-lost`, `weak-splice-+5` |
| | `exon-bilinmiyor` | `exon-unknown` |
| `lof_action` | `tut`, `dusuk-oncelik`, `gozden-gecir` | `keep`, `low-priority`, `review` |
| `vaf_warning` | `mozaik/artefakt-suphesi` | `mosaic/artefact-suspected` |
| | `varyant-bulunamadi`, `AD-yok`, `vcf-yok` | `variant-not-found`, `no-AD`, `no-VCF` |
| `basket` | `A_BILINEN_GEN`, `B_YENI_GEN`, `B_FENOTIP_BEKLIYOR` | `A_KNOWN_GENE`, `B_NEW_GENE`, `B_AWAITING_PHENOTYPE` |
| | `C_RESESIF_TEK_HET`, `NMD_KACAGI`, `OMIM_GENI`, `ELENDI` | `C_RECESSIVE_SINGLE_HET`, `NMD_ESCAPE`, `OMIM_GENE`, `ELIMINATED` |
| `pheno_fit` | `yuksek`, `orta`, `dusuk`, `yok` | `high`, `medium`, `low`, `none` |
| inventory `chr_prefix` / `mito` | `var` / `yok` | `yes` / `no`, `none` |
| batch log status | `tamam`, `ATLANDI`, `HATA` | `done`, `SKIPPED`, `ERROR` |

## Options and settings

| Original run | This repository |
|---|---|
| `08_merge_cohort.py --kohort-max`, `VINCAS_KOHORT_MAX` | `--cohort-max`, `VINCAS_COHORT_MAX` |
| `12_candidate_genes.py --min-hasta` | `--min-patients` |
| `13_vaf_flag.py --esik` | `--threshold` |
| `04_run_batch.sh` `VINCAS_KAYNAK` | `VINCAS_SOURCE` |
