# Project NEO — research roadmap

**Goal:** Build a reproducible computational system that ranks cancer-specific peptide candidates by evidence relevant to immune recognition. NEO is a research tool; a model score is not proof that a peptide is safe, therapeutically useful, or recognized in a patient.

## Biological chain and what each stage can establish

| Stage | Scientific question | Evidence and computational work | What a positive result does not establish |
|---|---|---|---|
| 1. Mutation validity | Is a variant somatic and present in the tumor? | Tumor/normal sequencing, variant calling, purity and clonality, matched records | Expression or immune visibility |
| 2. Mutant protein expression | Is the altered transcript/protein produced? | RNA expression, transcript context, variant allele fraction; possibly proteomics | Peptide processing or presentation |
| 3. Peptide generation | Can processing yield the candidate peptide? | Proteasomal cleavage/TAP and processing predictors, transcript/protein context | HLA binding |
| 4. HLA presentation | Can the peptide bind and be displayed by the patient’s HLA? | HLA typing, binding and eluted-ligand predictors (for example NetMHCpan/MHCflurry), immunopeptidomics | T-cell recognition |
| 5. T-cell recognition | Does a relevant T-cell response occur? | Assay-specific response measurements and TCR/pMHC evidence | Clinical benefit |
| 6. Structure | Does a structural model add useful evidence? | Peptide–HLA or TCR–pMHC structural predictions, with confidence and controls | Functional recognition by itself |

## Project status

The current CEDAR-derived melanoma slice has assay records and peptide sequences, but it does not supply a complete matched tumor/normal mutation-to-expression-to-HLA-to-T-cell chain. Its labels are assay observations, with 155 epitopes having both positive and negative records. The current sequence-only classifier therefore remains a methodological baseline, not an end-to-end neoantigen predictor. See `research_status.md` and `sequence_baseline_report.json`.

## Work plan

### A. Establish trustworthy data definitions

1. Preserve original assay labels and metadata; do not collapse all evidence into one “immunogenic” truth without a defined target.
2. Map assay methods and response definitions. Keep binding, presentation, and T-cell response tasks separate.
3. Deduplicate at peptide, epitope, publication, and parent-protein levels; retain links to source records.
4. Create an explicit evidence hierarchy and report conflicts rather than silently resolving them.

### B. Build stage-specific baselines

1. **Presentation baseline:** use curated peptide–HLA binding/eluted-ligand data with allele-aware splits and standard metrics.
2. **T-cell response baseline:** use assay-specific response data, avoid mixing incompatible assay endpoints, and use publication/patient/peptide-grouped splits.
3. Compare simple baselines and established tools before proposing a new model. NEO’s contribution must be a measurable improvement, better calibration, or better generalization under a fair benchmark.

### C. Combine evidence only after individual stages are evaluated

Test whether expression, processing, presentation, and immune-recognition features add value beyond a transparent baseline. Evaluate ablations and calibration. The primary claim should be tied to a pre-specified target and held-out data.

### D. Validate generalization

Use nested grouped validation during development and reserve a genuinely independent external cohort for final evaluation. Group related peptides and studies to reduce leakage. Report AUROC and AUPRC where appropriate, calibration, uncertainty intervals, performance by HLA allele and assay type, and the number of independent studies/patients. Do not tune on the final external set.

### E. Treat structure as supporting evidence

AlphaFold-family methods may generate hypotheses about protein or molecular-complex structure. Structural confidence and model limitations must be reported. A plausible structure cannot establish peptide processing, natural presentation, or T-cell recognition. Structural features should enter a predictor only if they improve a held-out benchmark beyond sequence and established presentation features.

## Immediate next milestone

Create a data dictionary and assay-task map for the existing 1,601 records. Identify which records are actual T-cell response assays versus binding/presentation evidence, summarize HLA allele completeness and peptide length by assay type, and design a clean task-specific split. Do this before interpreting the high sequence-only cross-validation scores.

## External resources

- CEDAR / IEDB resource: https://cedar.iedb.org/
- TESLA benchmark paper and data availability: https://pmc.ncbi.nlm.nih.gov/articles/PMC7652061/ (benchmark data are linked by the paper at Synapse)
- NetMHCpan 4.1 paper: https://academic.oup.com/nar/article/48/W1/W449/5837056
- TCR:pMHC structure prediction study and generalization caveat: https://pmc.ncbi.nlm.nih.gov/articles/PMC9859041/
- Neoantigen prediction review: https://pmc.ncbi.nlm.nih.gov/articles/PMC11167095/
