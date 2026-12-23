# Project NEO research status

## Current milestone: dataset audit and exploratory sequence benchmark

The current integrated dataset contains 1,601 assay rows for 842 unique peptide epitopes from 36 publications. Treating every assay row as an independent example would inflate the apparent sample size.

At the epitope level, 302 epitopes have only positive assay labels, 385 have only negative labels, and 155 have both positive and negative assay records. The 155 conflicting epitopes were excluded from the binary benchmark. “Unlabeled” in the machine-readable report refers to the absence of a single unambiguous binary label, not missing assay observations.

## Exploratory benchmark

`src/sequence_baseline.py` creates one record per epitope and evaluates a small logistic regression model from amino-acid composition, peptide length, and positions 1–10. It reports publication-held-out and parent-protein-held-out results, plus a length-only comparator. Repeated epitopes that cross a publication boundary are purged from training for the publication-held-out fold.

The current internal estimates are high (protein-held-out AUROC 0.979; AP 0.977), while a length-only comparator has AUROC 0.674 and AP 0.560. These values must **not** be presented as validated neoantigen prediction performance. Positive and negative labels come from heterogeneous assays and study-specific candidate selection. The benchmark uses a small curated slice of one database, lacks assay harmonization, and has no external dataset. It also does not establish HLA presentation, T-cell recognition in patients, safety, or therapeutic benefit.

The high metrics are a reason to investigate possible curation and label artifacts. They are not evidence of a breakthrough. A more rigorous next benchmark needs an independent dataset or an explicit assay-specific target, pre-registered inclusion rules, careful HLA context, and grouping by both study and parent protein where feasible. It should also include simple sequence and publication baselines, calibration, uncertainty intervals, and a final untouched external test set.

## Generated files

- `data/processed/readiness_by_epitope.csv`
- `data/processed/readiness_by_publication.csv`
- `data/processed/readiness_by_assay_method.csv`
- `reports/model_readiness_report.json`
- `data/processed/sequence_baseline_epitopes.csv`
- `data/processed/sequence_baseline_oof_predictions.csv`
- `data/processed/sequence_baseline_protein_oof_predictions.csv`
- `data/processed/sequence_baseline_length_oof_predictions.csv`
- `reports/sequence_baseline_report.json`

All analysis so far is computational and uses existing published records. No biological experiments or patient/animal interventions were performed.
