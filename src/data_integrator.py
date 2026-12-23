
import json
from pathlib import Path

import pandas as pd


RAW_DIR = Path("data/raw")
PROCESSED_DIR = Path("data/processed")
REPORT_DIR = Path("reports")


EPITOPE_FILE = RAW_DIR / "melanoma_epitopes.csv"
TCELL_FILE = RAW_DIR / "melanoma_tcell_assays.csv"


def load_cedar_csv(path):
    """Load CEDAR's two-row CSV header format."""

    if not path.exists():
        raise FileNotFoundError(f"Missing file: {path}")

    df = pd.read_csv(
        path,
        header=[0, 1],
        dtype=str,
        keep_default_na=True
    )

    # Convert multi-level headers into readable column names.
    df.columns = [
        f"{str(group).strip()} | {str(name).strip()}"
        for group, name in df.columns
    ]

    return df


def clean_text(series):
    """Normalize whitespace without changing biological values."""

    return series.astype("string").str.strip().replace("", pd.NA)


def integrate_datasets():

    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
    REPORT_DIR.mkdir(parents=True, exist_ok=True)

    print("\n========== NEO DATA INTEGRATOR ==========")

    # Load both original datasets.
    epitopes = load_cedar_csv(EPITOPE_FILE)
    assays = load_cedar_csv(TCELL_FILE)

    print(f"Epitope records: {len(epitopes)}")
    print(f"T-cell assay records: {len(assays)}")

    # Identify the matching columns.
    epitope_key = "Epitope ID | CEDAR IRI"
    assay_key = "Epitope | CEDAR IRI"

    if epitope_key not in epitopes.columns:
        raise ValueError("Epitope CEDAR IRI column missing.")

    if assay_key not in assays.columns:
        raise ValueError("Assay Epitope CEDAR IRI column missing.")

    # Normalize identifiers.
    epitopes[epitope_key] = clean_text(epitopes[epitope_key])
    assays[assay_key] = clean_text(assays[assay_key])

    # Verify that the epitope table has unique identifiers.
    if epitopes[epitope_key].isna().any():
        raise ValueError("Epitope table contains missing identifiers.")

    if epitopes[epitope_key].duplicated().any():
        raise ValueError("Duplicate epitope identifiers detected.")

    # Select useful epitope information.
    epitope_columns = [
        epitope_key,
        "Epitope | Name",
        "Epitope | Mutation",
        "Related Object | Epitope Relation",
        "Related Object | Name",
        "Related Object | Species"
    ]

    for column in epitope_columns:
        if column not in epitopes.columns:
            raise ValueError(f"Missing epitope column: {column}")

    epitope_subset = epitopes[epitope_columns].copy()

    # Rename fields to avoid confusing them with assay fields.
    epitope_subset = epitope_subset.rename(columns={
        epitope_key: "epitope_iri",
        "Epitope | Name": "epitope_sequence",
        "Epitope | Mutation": "mutation",
        "Related Object | Epitope Relation": "epitope_relation",
        "Related Object | Name": "source_antigen",
        "Related Object | Species": "source_species"
    })

    # Keep the original assay-level observations.
    assay_subset = assays.copy()

    assay_subset = assay_subset.rename(columns={
        assay_key: "epitope_iri",
        "Assay ID | CEDAR IRI": "assay_iri",
        "Reference | CEDAR IRI": "reference_iri",
        "Reference | PMID": "pmid",
        "Reference | Title": "publication_title",
        "Assay | Method": "assay_method",
        "Assay | Response measured": "response_measured",
        "Assay | Qualitative Measurement": "outcome",
        "Assay | Number of Subjects Tested": "subjects_tested",
        "Assay | Number of Subjects Positive": "subjects_positive",
        "Assay | Response Frequency (%)": "response_frequency"
    })

    # Match each assay to its epitope.
    merged = assay_subset.merge(
        epitope_subset,
        on="epitope_iri",
        how="left",
        validate="many_to_one",
        indicator=True
    )

    matched_count = int(
        (merged["_merge"] == "both").sum()
    )

    unmatched_count = int(
        (merged["_merge"] == "left_only").sum()
    )

    # Preserve unmatched observations for investigation.
    unmatched = merged[
        merged["_merge"] == "left_only"
    ].copy()

    # Remove the technical merge indicator.
    merged = merged.drop(columns=["_merge"])

    # Preserve every outcome category separately.
    outcome_counts = (
        merged["outcome"]
        .fillna("Missing")
        .value_counts()
        .to_dict()
    )

    # Count unique identifiers and publications.
    unique_epitopes = int(
        merged["epitope_iri"].nunique()
    )

    unique_publications = int(
        merged["reference_iri"].nunique()
    )

    # Count mutation annotations.
    mutation_count = int(
        merged["mutation"].notna().sum()
    )

    # Export integrated records.
    merged.to_csv(
        PROCESSED_DIR / "melanoma_integrated_assays.csv",
        index=False
    )

    # Export unmatched records separately.
    unmatched.to_csv(
        REPORT_DIR / "unmatched_assays.csv",
        index=False
    )

    # Build a reproducible summary.
    report = {
        "epitope_records": len(epitopes),
        "assay_records": len(assays),
        "matched_assays": matched_count,
        "unmatched_assays": unmatched_count,
        "unique_epitopes_with_assays": unique_epitopes,
        "unique_publications": unique_publications,
        "mutation_annotations_on_assay_rows": mutation_count,
        "outcome_counts": {
            str(key): int(value)
            for key, value in outcome_counts.items()
        }
    }

    with (
        REPORT_DIR / "integration_report.json"
    ).open("w", encoding="utf-8") as file:
        json.dump(report, file, indent=4)

    print("\n========== INTEGRATION REPORT ==========")

    for key, value in report.items():
        print(f"{key}: {value}")

    print("\nFiles created:")
    print("data/processed/melanoma_integrated_assays.csv")
    print("reports/integration_report.json")
    print("reports/unmatched_assays.csv")

    print("\n========================================")


if __name__ == "__main__":
    integrate_datasets()
