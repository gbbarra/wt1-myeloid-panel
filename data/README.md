# Input files

The study data cannot be shared, because they are patient-level records protected by the Brazilian General Data
Protection Law (LGPD) and by the terms of the ethics approval. The folder `synthetic/` holds invented data with the
same columns, written by `make_synthetic.py`, so that the code can be run end to end. The synthetic samples are not
patients, and their results do not reproduce the article.

## samples.csv (one row per sample)

| Column | Content |
|---|---|
| sample_id | Study code |
| specimen | `BM` bone marrow or `PB` peripheral blood |
| sequencer | Sequencer used for the run |
| sex, age | Sex and age in years |
| requisition_group | `AML`, `MDS`, `MPN`, `CMML` or `Unspecified` (myeloid neoplasm without subtype) |
| aml_requisition | 1 if the requisition named AML (reference standard 1), else 0 |
| blast_pct | Blast percentage of a separate request collected up to 15 days before or after the panel, from the myelogram or flow cytometry when available and otherwise from the blood smear review, on either specimen type; empty if none |
| blast_same_specimen | 1 if the blast count was on the same specimen type as the panel, 0 if not; empty if no count |
| flow_done | 1 if flow cytometry was on record, else 0 |
| flow_suggests_aml | 1 if the written conclusion of the flow cytometry suggested AML, 0 if not; empty if no flow cytometry |
| karyotype_n_abnormalities | Number of cytogenetic abnormalities |
| treated_mds_mpn | 1 if the sample was taken during treatment of MDS or MPN, else 0 |
| aml_defining_lesion | 1 if the panel found an AML-defining lesion (*NPM1*, in-frame bZIP *CEBPA*, a recurrent fusion or biallelic *TP53*), else 0 |
| tp53_biallelic_only | 1 if biallelic *TP53* was the only AML-defining lesion, else 0 |
| n_tier12 | Number of Tier 1/2 variants |
| rna_total_reads | Total reads of the RNA library |
| run_order | Optional: rank of the run date (used only in the reference-gene check) |

## counts.csv (one row per sample)

Raw read counts of the 5 expression targets (`WT1`, `BAALC`, `MECOM`, `MYC`, `SMC1A`) and of the 5 control genes
(`PUM1`, `PSMB2`, `TRIM27`, `FBXW2`, `EIF2B1`), as reported by the panel software.

## variants.csv (one row per DNA Tier 1/2 variant)

`sample_id`, `gene` and `vaf` (variant allele fraction, 0 to 1).
