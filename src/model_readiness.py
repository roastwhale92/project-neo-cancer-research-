"""Audit whether the current CEDAR slice can support a first model.

This module reports dataset structure only. It does not train or validate a
biological predictor; assay rows are not independent observations.
"""

from pathlib import Path
import json

import pandas as pd


ROOT = Path(__file__).resolve().parent.parent
INPUT_FILE = ROOT / "data" / "processed" / "melanoma_integrated_assays.csv"
REPORT_DIR = ROOT / "reports"
OUTPUT_DIR = ROOT / "data" / "processed"


def _outcome_group(value):
    value = "" if pd.isna(value) else str(value).strip().lower()
    if value.startswith("positive"):
        return "Positive"
    if value == "negative":
        return "Negative"
    return "Other/Unknown"


def _rate_table(frame, column):
    counts = pd.crosstab(frame[column], frame["outcome_group"])
    for label in ("Positive", "Negative", "Other/Unknown"):
        if label not in counts.columns:
            counts[label] = 0
    counts["records"] = counts.sum(axis=1)
    counts["positive_rate"] = counts["Positive"] / counts["records"]
    return counts.reset_index().sort_values("records", ascending=False)


def analyze_readiness():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(f"Dataset not found: {INPUT_FILE}")

    df = pd.read_csv(INPUT_FILE)
    required = ["epitope_iri", "pmid", "outcome", "assay_method"]
    missing = [column for column in required if column not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns: {missing}")

    df["outcome_group"] = df["outcome"].map(_outcome_group)
    df["pmid_clean"] = df["pmid"].fillna("").astype(str).str.strip()
    df["assay_method_clean"] = (
        df["assay_method"].fillna("Unknown").astype(str).str.strip()
    )
    df.loc[df["assay_method_clean"].eq(""), "assay_method_clean"] = "Unknown"

    epitope_rows = []
    for epitope, group in df.dropna(subset=["epitope_iri"]).groupby("epitope_iri"):
        labels = set(group.loc[group["outcome_group"].isin(["Positive", "Negative"]), "outcome_group"])
        epitope_rows.append({
            "epitope_iri": epitope,
            "assay_records": len(group),
            "positive_records": int(group["outcome_group"].eq("Positive").sum()),
            "negative_records": int(group["outcome_group"].eq("Negative").sum()),
            "other_records": int(group["outcome_group"].eq("Other/Unknown").sum()),
            "publication_count": int(group.loc[group["pmid_clean"].ne(""), "pmid_clean"].nunique()),
            "label_conflict": len(labels) > 1,
            "epitope_label": ("Positive" if labels == {"Positive"} else
                              "Negative" if labels == {"Negative"} else
                              "Conflicting" if len(labels) > 1 else "Unlabeled"),
        })
    epitopes = pd.DataFrame(epitope_rows)

    publication_rates = _rate_table(
        df[df["pmid_clean"].ne("")].assign(publication_id=lambda x: x["pmid_clean"]),
        "publication_id",
    )
    method_rates = _rate_table(df, "assay_method_clean")
    outcome_counts = df["outcome_group"].value_counts().to_dict()
    epitope_counts = epitopes["epitope_label"].value_counts().to_dict()

    report = {
        "purpose": "Descriptive readiness audit; not model performance or a biological prediction.",
        "assay_records": int(len(df)),
        "unique_epitopes": int(len(epitopes)),
        "unique_publications": int(df.loc[df["pmid_clean"].ne(""), "pmid_clean"].nunique()),
        "assay_outcome_counts": {key: int(value) for key, value in outcome_counts.items()},
        "epitope_label_counts": {key: int(value) for key, value in epitope_counts.items()},
        "epitopes_with_conflicting_positive_negative_assays": int(epitopes["label_conflict"].sum()),
        "epitopes_with_multiple_publications": int((epitopes["publication_count"] > 1).sum()),
        "epitopes_with_no_binary_labeled_assay": int(epitopes["epitope_label"].eq("Unlabeled").sum()),
        "interpretation": [
            "Assay-level rates are descriptive because repeated assays and papers are clustered.",
            "A first predictive benchmark should use one clearly defined label per epitope and group splits by publication.",
            "Feature availability and independent external validation still need review before model claims.",
        ],
    }

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    publication_rates.to_csv(OUTPUT_DIR / "readiness_by_publication.csv", index=False)
    method_rates.to_csv(OUTPUT_DIR / "readiness_by_assay_method.csv", index=False)
    epitopes.to_csv(OUTPUT_DIR / "readiness_by_epitope.csv", index=False)
    with (REPORT_DIR / "model_readiness_report.json").open("w", encoding="utf-8") as file:
        json.dump(report, file, indent=2)

    print("\n========== NEO MODEL READINESS AUDIT ==========")
    print(f"Assay records: {report['assay_records']}")
    print(f"Unique epitopes: {report['unique_epitopes']}")
    print(f"Unique publications: {report['unique_publications']}")
    print(f"Assay outcome counts: {report['assay_outcome_counts']}")
    print(f"Epitope-level label counts: {report['epitope_label_counts']}")
    print(f"Conflicting epitopes: {report['epitopes_with_conflicting_positive_negative_assays']}")
    print("\nTOP 10 PUBLICATIONS BY ASSAY COUNT")
    print(publication_rates.head(10).to_string(index=False))
    print("\nASSAY METHOD OUTCOME RATES")
    print(method_rates.to_string(index=False))
    print("\nFiles created: readiness_by_publication.csv, readiness_by_assay_method.csv, readiness_by_epitope.csv, model_readiness_report.json")


if __name__ == "__main__":
    analyze_readiness()
