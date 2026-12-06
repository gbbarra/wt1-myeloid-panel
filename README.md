# WT1 expression from a routine myeloid panel to make AML unlikely: analysis code

Code for the article "*WT1* Expression from a Routine Myeloid Panel to Make Acute Myeloid Leukemia Unlikely:
A Preliminary Study". It runs every step of the analysis, from the choice of reference genes to the diagnostic-accuracy
statistics. The patient data are not included (see `data/README.md`); invented data with the same columns are
provided so that the code can be run end to end.

## Why synthetic data

The study used patient-level clinical and genomic records. They cannot be shared, because they are protected by the
Brazilian General Data Protection Law (LGPD) and by the terms of the ethics approval. The folder `data/synthetic/`
therefore holds invented data with the same columns as the study data. They serve to show how each step of the
analysis works and to let anyone run the code end to end. Their values are random, so the results do not reproduce
the article, and some may look extreme (for example, an AUC of 1.00). When the code runs on these files, the output
starts with a notice saying so. To obtain real results, run the code on your own data with the columns described in
`data/README.md`.

## Steps

| Step | Script | What it does |
|---|---|---|
| 1 | `R/01_genorm.R` | Ranks the 5 candidate reference genes with geNorm (stepwise exclusion by the M value, pairwise variation V) with the ctrlGene and NormqPCR packages, as in the article, and checks the M values with the original formula |
| 2 | `R/02_deseq2_normalization.R` | Estimates DESeq2 median-of-ratios size factors on the chosen reference genes only and writes log2(normalized reads + 1) of the 5 targets, plus the constant of each reference gene for normalizing new samples |
| 3 | `python/analysis.py` | Question 1: AUC of each target by specimen and reference standard, with bootstrap CIs, and the gain of the second-best target over the best. Question 2: Youden cut-off truncated to 2 decimals, sensitivity, specificity, predictive values (Wilson CIs) and likelihood ratios (log-method CIs) without an AML-defining lesion, 5-fold cross-validation of the cut-off repeated 20 times, sensitivity analyses (including the blast count on the same specimen type as the panel) and the AML requisitions corroborated on record by the blast count or by flow cytometry. Question 3: DeLong test against the blast count, AUC gain of adding the target to the blast percentage and to the full panel result (unpenalized logistic regression, bootstrap CI with both models refitted) and likelihood-ratio test. Also the association check of the reference-gene candidates (Benjamini-Hochberg) |

## Running

```bash
Rscript R/00_install_packages.R                   # once: DESeq2, NormqPCR and ctrlGene
pip install -r requirements.txt                   # once: Python packages
python data/make_synthetic.py data/synthetic      # already done; rewrites the synthetic files
bash run_all.sh                                   # or: bash run_all.sh path/to/your/data
```

Results are written to `results/` (`results.txt`, `results.json`, and the CSV files of each step).

All random draws use fixed seeds, and the samples are sorted by `sample_id` before the analyses, so the output is
identical on every run with the same data.

## Software

- R 4.3.3 with DESeq2 1.42.0 (Bioconductor); geNorm with ctrlGene 1.0.1 (CRAN archive) and NormqPCR 1.60.0
  (Bioconductor) on R 4.6.2
- Python 3.11 with the versions in `requirements.txt`

## License

MIT (see `LICENSE`).
