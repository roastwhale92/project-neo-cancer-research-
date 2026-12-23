
from pathlib import Path
import json
import pandas as pd
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent

INPUT_FILE = ROOT / "data" / "processed" / "melanoma_integrated_assays.csv"
REPORT_DIR = ROOT / "reports"
OUTPUT_DIR = ROOT / "data" / "processed"


def normalize_mhc_class(value):
    if pd.isna(value):
        return "Unknown"

    value = str(value).strip().upper()

    if value in {"I", "CLASS I", "MHC CLASS I"}:
        return "Class I"

    if value in {"II", "CLASS II", "MHC CLASS II"}:
        return "Class II"

    return "Unknown"


def analyze_hla():

    if not INPUT_FILE.exists():
        raise FileNotFoundError(INPUT_FILE)

    REPORT_DIR.mkdir(exist_ok=True)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(INPUT_FILE)

    required = [
        "MHC Restriction | Class",
        "MHC Restriction | Name",
        "outcome",
        "assay_method",
        "pmid"
    ]

    missing = [c for c in required if c not in df.columns]

    if missing:
        raise ValueError(f"Missing columns: {missing}")

    df["mhc_class_normalized"] = (
        df["MHC Restriction | Class"].apply(normalize_mhc_class)
    )

    positive_labels = {
        "Positive",
        "Positive-Low",
        "Positive-High",
        "Positive-Intermediate"
    }

    negative_labels = {"Negative"}

    df["outcome_group"] = df["outcome"].apply(
        lambda x: (
            "Positive-category" if x in positive_labels
            else "Negative" if x in negative_labels
            else "Other/Unknown"
        )
    )

    # Outcome counts by MHC class
    outcome_table = pd.crosstab(
        df["mhc_class_normalized"],
        df["outcome_group"]
    )

    print("\n========== NEO HLA ANALYZER ==========")

    print("\nOUTCOMES BY MHC CLASS")
    print(outcome_table.to_string())

    # Assay method distribution
    method_table = pd.crosstab(
        df["mhc_class_normalized"],
        df["assay_method"].fillna("Unknown")
    )

    print("\nASSAY METHODS BY MHC CLASS")
    print(method_table.to_string())

    # HLA restriction frequency
    hla_frequency = (
        df["MHC Restriction | Name"]
        .dropna()
        .value_counts()
        .head(20)
    )

    print("\nTOP 20 HLA RESTRICTIONS")
    print(hla_frequency.to_string())

    # Publication coverage
    publication_counts = (
        df.groupby("mhc_class_normalized")["pmid"]
        .nunique()
    )

    print("\nUNIQUE PUBLICATIONS BY MHC CLASS")
    print(publication_counts.to_string())

    # Save detailed analysis
    outcome_table.to_csv(
        OUTPUT_DIR / "hla_outcome_analysis.csv"
    )

    method_table.to_csv(
        OUTPUT_DIR / "hla_method_analysis.csv"
    )

    hla_frequency.to_csv(
        OUTPUT_DIR / "hla_frequency.csv"
    )

    report = {
        "total_assay_records": len(df),
        "outcome_counts_by_mhc": outcome_table.to_dict(),
        "method_counts_by_mhc": method_table.to_dict(),
        "top_hla_restrictions": hla_frequency.to_dict(),
        "unique_publications_by_mhc": publication_counts.to_dict()
    }

    with open(
        REPORT_DIR / "hla_analysis_report.json",
        "w",
        encoding="utf-8"
    ) as file:
        json.dump(report, file, indent=4, default=str)

    print("\nFiles created:")
    print("data/processed/hla_outcome_analysis.csv")
    print("data/processed/hla_method_analysis.csv")
    print("data/processed/hla_frequency.csv")
    print("reports/hla_analysis_report.json")

    print("\n======================================")


if __name__ == "__main__":
    analyze_hla()
