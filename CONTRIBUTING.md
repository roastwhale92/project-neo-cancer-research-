# Contributing to Project NEO

Thanks for helping improve NEO. The project is exploratory computational research; contributions should make its data handling, evaluation, or scientific interpretation more reproducible.

## Before opening a pull request

1. Open an issue for substantial changes so the research question and intended endpoint are clear.
2. Keep HLA binding/presentation and T-cell recognition outcomes separate unless a justified analysis explicitly combines them.
3. Preserve original labels and source identifiers. Document every transformation.
4. Prevent data leakage: group related peptides, publications, patients, or parent proteins as appropriate to the claim.
5. Compare proposed models with a simple baseline and report uncertainty and limitations.
6. Add or update tests for code changes. Use synthetic or appropriately redistributable data in tests.
7. Run `python -m pytest -q` before submitting.

## Data and privacy

Do not commit patient-level or otherwise sensitive data, access tokens, credentials, private files, or raw database downloads. Check the source provider’s terms before redistributing any data. Prefer scripts that retrieve public data and instructions that let users obtain it from the source.

## Pull request description

Explain the research question, data source and license, endpoint definition, split strategy, baseline, metrics, and known limitations. Avoid claims of clinical utility unless supported by appropriate independent evidence.
