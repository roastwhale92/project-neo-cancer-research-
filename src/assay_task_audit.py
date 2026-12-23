"""Summarize field coverage and assay-task mix without collapsing endpoints."""

from pathlib import Path
import json

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
INPUT = ROOT / "data" / "processed" / "melanoma_integrated_assays.csv"
OUT = ROOT / "data" / "processed"
REPORTS = ROOT / "reports"


def task_group(method, measured):
    text = " ".join("" if pd.isna(v) else str(v).lower() for v in (method, measured))
    if any(x in text for x in ("multimer", "tetramer", "dextramer", "tcr recognition")):
        return "T-cell recognition / multimer binding"
    if any(x in text for x in ("elispot", "elisa", "ics", "intracellular", "chromium", "cytotoxic", "cytokine", "biological activity", "bioassay")):
        return "Functional T-cell response assay"
    if any(x in text for x in ("mhc binding", "affinity", "dissociation", "stability")):
        return "MHC binding / stability"
    if any(x in text for x in ("mass spectrometry", "eluted ligand", "immunopeptid")):
        return "Natural presentation / immunopeptidomics"
    return "Other / needs manual review"


def main():
    df = pd.read_csv(INPUT)
    method = "assay_method" if "assay_method" in df.columns else "Assay | Method"
    measured = "response_measured" if "response_measured" in df.columns else "Assay | Response measured"
    df["assay_task_group"] = [task_group(a, b) for a, b in zip(df[method], df[measured])]

    fields = []
    for col in df.columns:
        series = df[col]
        fields.append({
            "field": col,
            "dtype": str(series.dtype),
            "non_missing": int(series.notna().sum()),
            "missing": int(series.isna().sum()),
            "unique_non_missing": int(series.nunique(dropna=True)),
            "example_values": [str(x) for x in series.dropna().astype(str).drop_duplicates().head(3)],
        })
    dictionary = pd.DataFrame(fields)
    task_summary = (df.groupby("assay_task_group", dropna=False)
                    .agg(records=("epitope_iri", "size"),
                         epitopes=("epitope_iri", "nunique"),
                         publications=("pmid", "nunique"),
                         methods=(method, "nunique"))
                    .reset_index().sort_values("records", ascending=False))
    method_summary = (df.groupby([method, measured], dropna=False)
                      .agg(records=("epitope_iri", "size"),
                           epitopes=("epitope_iri", "nunique"),
                           publications=("pmid", "nunique"),
                           positive=("outcome", lambda s: int(s.fillna("").astype(str).str.lower().str.startswith("positive").sum())),
                           negative=("outcome", lambda s: int(s.fillna("").astype(str).str.lower().eq("negative").sum())))
                      .reset_index().sort_values("records", ascending=False))
    class_summary = (df.groupby(["assay_task_group", "MHC Restriction | Class"], dropna=False)
                     .agg(records=("epitope_iri", "size"),
                          epitopes=("epitope_iri", "nunique"),
                          allele_names=("MHC Restriction | Name", "nunique"))
                     .reset_index().sort_values("records", ascending=False))
    report = {
        "records": int(len(df)),
        "columns": int(len(df.columns) - 1),
        "classification_note": "Task groups are keyword-based triage labels and require manual review; original assay method and response fields are preserved.",
        "coverage": {c: {"non_missing": int(df[c].notna().sum()), "missing": int(df[c].isna().sum()), "unique": int(df[c].nunique(dropna=True))} for c in ["epitope_iri", "epitope_sequence", "mutation", "pmid", "assay_method", "response_measured", "outcome", "MHC Restriction | Name", "MHC Restriction | Class", "Related Object | Molecule Parent IRI", "subjects_tested", "subjects_positive", "response_frequency"] if c in df.columns},
        "task_group_counts": {str(r["assay_task_group"]): int(r["records"]) for _, r in task_summary.iterrows()},
    }
    OUT.mkdir(parents=True, exist_ok=True)
    REPORTS.mkdir(parents=True, exist_ok=True)
    dictionary.to_csv(OUT / "data_dictionary.csv", index=False)
    task_summary.to_csv(OUT / "assay_task_summary.csv", index=False)
    method_summary.to_csv(OUT / "assay_method_endpoint_summary.csv", index=False)
    class_summary.to_csv(OUT / "assay_task_hla_summary.csv", index=False)
    with (REPORTS / "assay_task_audit.json").open("w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
