# Project NEO

**Neoantigen Evaluation and Optimization** is an open computational research project investigating how well evidence from cancer mutations, peptide sequences, HLA presentation, and immune assays can help prioritize candidate neoantigens.

NEO is an exploratory research codebase. Its outputs are not medical advice, clinical predictions, or evidence that a candidate is safe or effective. The current models are research baselines and have not been externally validated.

## Research questions

NEO separates the evidence chain into distinct questions:

1. Is a mutation present in the tumor and absent from matched normal tissue?
2. Is the altered transcript or protein expressed?
3. Can antigen processing produce the candidate peptide?
4. Can the peptide be presented by a particular HLA molecule?
5. Can T cells recognize the presented peptide?
6. Do structure-based features add measurable value to those predictions?

Evidence for one stage does not establish the next. For example, predicted HLA binding is not proof of T-cell recognition.

## Current status

The current code includes data validation and integration, publication and assay audits, an epitope-level readiness audit, and an exploratory sequence baseline. The local CEDAR-derived dataset contains 1,601 assay records for 842 epitopes. It has heterogeneous assay outcomes and conflicting positive/negative observations, so the sequence baseline is not a validated neoantigen predictor.

See [research roadmap](reports/neo_research_roadmap.md) and [research status](reports/research_status.md). Detailed locally generated reports and datasets are not required to run the project and are excluded from Git by default.

## Quick start

Requires Python 3.10 or newer.

```powershell
py -3 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

Run the audits and baseline from the repository root:

```powershell
python -m src.model_readiness
python -m src.assay_task_audit
python -m src.sequence_baseline
python -m pytest -q
```

The data-driven commands expect the locally obtained CEDAR exports and integrated table under `data/`. Those files are not included in the public repository. See [data setup](docs/data.md) for provenance and reproducibility notes.

## Repository layout

```text
src/       Analysis and data-processing modules
tests/     Unit tests using synthetic data
docs/      Data and contribution guidance
reports/   Curated project notes (generated/private reports are ignored)
data/      Local input and generated data (ignored by Git)
```

## Scientific practice

- Keep binding, presentation, and T-cell response endpoints distinct.
- Preserve source labels and publication identifiers.
- Avoid splitting repeated peptides or records from one study across train and test sets.
- Compare against simple baselines and established tools.
- Use independent external data for final performance claims.
- Report limitations and uncertainty; do not describe exploratory metrics as clinical performance.

## Contributing

Issues and pull requests are welcome. Please read [CONTRIBUTING.md](CONTRIBUTING.md) before contributing. Do not commit identifiable human data, credentials, private records, or unreviewed source-database exports.

## License

Code is licensed under the MIT License; see [LICENSE](LICENSE). Dataset terms remain governed by their original providers. See [data documentation](docs/data.md).
