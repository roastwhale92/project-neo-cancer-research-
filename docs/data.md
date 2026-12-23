# Data setup and provenance

NEO code does not include the local CEDAR exports or derived processed tables. The current local analysis was built from CEDAR/IEDB records. Obtain data directly from [CEDAR](https://cedar.iedb.org/) and review its current terms and citation requirements before use or redistribution.

Place the source exports expected by the integration script in `data/raw/`:

- `melanoma_epitopes.csv`
- `melanoma_tcell_assays.csv`

Then run `python -m src.data_integrator` from the repository root. Outputs are written under `data/processed/` and `reports/`; these locations are ignored by Git.

Other scripts may require `data/processed/melanoma_integrated_assays.csv`. Generate it from the raw exports first. Do not use generated output reports as source data.

## Reproducibility record

For each dataset snapshot, record the provider, retrieval date, query/filters, source filenames, source checksums, and any provider-specific citation or license information in a local provenance note. Before publishing a derived dataset, review the provider terms and applicable privacy and ethics requirements. No patient-identifiable data should be committed.

The assay-task categories in NEO are preliminary keyword-based triage labels. Review the original assay method and endpoint before using them as model labels.
