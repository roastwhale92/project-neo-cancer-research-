from pathlib import Path
import json
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent

INPUT_FILE = ROOT / "data" / "processed" / "melanoma_integrated_assays.csv"
OUTPUT_DIR = ROOT / "data" / "processed"
REPORT_DIR = ROOT / "reports"


def find_epitope_column(df):
    """Find an epitope identifier or peptide sequence column."""

    columns = list(df.columns)

    # Prefer a stable epitope identifier.
    id_candidates = [
        c for c in columns
        if "epitope" in c.lower()
        and ("id" in c.lower() or "identifier" in c.lower() or "iri" in c.lower())
    ]

    if id_candidates:
        return id_candidates[0]

    # Fall back to a peptide sequence column.
    sequence_candidates = [
        c for c in columns
        if "sequence" in c.lower()
        and ("epitope" in c.lower() or "peptide" in c.lower())
    ]

    if sequence_candidates:
        return sequence_candidates[0]

    raise ValueError(
        "Could not identify an epitope ID or peptide sequence column. "
        f"Available columns: {columns}"
    )


def normalize_mhc_class(value):
    if pd.isna(value):
        return "Unknown"

    value = str(value).strip().upper()

    if value in {"I", "CLASS I", "MHC CLASS I"}:
        return "Class I"

    if value in {"II", "CLASS II", "MHC CLASS II"}:
        return "Class II"

    return "Unknown"


def analyze_publications():

    if not INPUT_FILE.exists():
        raise FileNotFoundError(
            f"Dataset not found: {INPUT_FILE}"
        )

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    REPORT_DIR.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(INPUT_FILE)

    required = [
        "pmid",
        "outcome",
        "MHC Restriction | Class",
        "assay_method"
    ]

    missing = [c for c in required if c not in df.columns]

    if missing:
        raise ValueError(f"Missing required columns: {missing}")

    epitope_column = find_epitope_column(df)

    # Normalize publication identifiers.
    df["pmid"] = df["pmid"].astype("string").str.strip()
    df["pmid"] = df["pmid"].replace("", pd.NA)

    # Normalize MHC class.
    df["mhc_class_normalized"] = (
        df["MHC Restriction | Class"].apply(normalize_mhc_class)
    )

    # Normalize outcome labels.
    df["outcome_normalized"] = (
        df["outcome"].astype("string").str.strip()
    )

    positive_labels = {
        "Positive",
        "Positive-Low",
        "Positive-High",
        "Positive-Intermediate"
    }

    df["outcome_group"] = df["outcome_normalized"].apply(
        lambda x: (
            "Positive-category" if x in positive_labels
            else "Negative" if x == "Negative"
            else "Other/Unknown"
        )
    )

    # Exclude rows without a publication ID from publication grouping.
    published = df.dropna(subset=["pmid"]).copy()

    # Count records, epitopes, outcomes, and MHC classes per publication.
    publication_summary = (
        published.groupby("pmid")
        .agg(
            assay_records=("pmid", "size"),
            unique_epitopes=(epitope_column, "nunique"),
            positive_records=(
                "outcome_group",
                lambda x: (x == "Positive-category").sum()
            ),
            negative_records=(
                "outcome_group",
                lambda x: (x == "Negative").sum()
            ),
            other_records=(
                "outcome_group",
                lambda x: (x == "Other/Unknown").sum()
            ),
            class_I_records=(
                "mhc_class_normalized",
                lambda x: (x == "Class I").sum()
            ),
            class_II_records=(
                "mhc_class_normalized",
                lambda x: (x == "Class II").sum()
            ),
            unknown_mhc_records=(
                "mhc_class_normalized",
                lambda x: (x == "Unknown").sum()
            ),
            unique_assay_methods=("assay_method", "nunique")
        )
        .reset_index()
        .sort_values("assay_records", ascending=False)
    )

    # Identify epitopes associated with more than one publication.
    epitope_publications = (
        published.dropna(subset=[epitope_column])
        .groupby(epitope_column)
        .agg(
            publication_count=("pmid", "nunique"),
            publication_ids=(
                "pmid",
                lambda x: ", ".join(sorted(x.unique()))
            ),
            assay_records=("pmid", "size")
        )
        .reset_index()
    )

    multi_publication = (
        epitope_publications[
            epitope_publications["publication_count"] > 1
        ]
        .sort_values(
            ["publication_count", "assay_records"],
            ascending=False
        )
    )

    # Overall statistics.
    total_publications = int(published["pmid"].nunique())
    total_records = int(len(df))
    missing_pmid_records = int(df["pmid"].isna().sum())

    publication_class_coverage = (
        published.groupby("pmid")["mhc_class_normalized"]
        .agg(lambda x: sorted(set(x)))
    )

    both_classes = int(
        publication_class_coverage.apply(
            lambda x: "Class I" in x and "Class II" in x
        ).sum()
    )

    # Save CSV outputs.
    publication_summary.to_csv(
        OUTPUT_DIR / "publication_summary.csv",
        index=False
    )

    multi_publication.to_csv(
        OUTPUT_DIR / "multi_publication_epitopes.csv",
        index=False
    )

    report = {
        "total_assay_records": total_records,
        "records_without_pmid": missing_pmid_records,
        "unique_publications": total_publications,
        "publications_with_both_mhc_classes": both_classes,
        "epitope_column_used": epitope_column,
        "epitopes_in_multiple_publications": int(
            len(multi_publication)
        ),
        "largest_publications": (
            publication_summary.head(10)
            .to_dict(orient="records")
        )
    }

    with open(
        REPORT_DIR / "publication_analysis_report.json",
        "w",
        encoding="utf-8"
    ) as file:
        json.dump(report, file, indent=4, default=str)

    print("\n========== NEO PUBLICATION ANALYZER ==========")

    print(f"\nEpitope column used: {epitope_column}")
    print(f"Total assay records: {total_records}")
    print(f"Unique publications: {total_publications}")
    print(f"Records without PMID: {missing_pmid_records}")

    print(
        "\nPublications containing both MHC Class I and Class II: "
        f"{both_classes}"
    )

    print("\nTOP 10 PUBLICATIONS BY ASSAY RECORDS")
    print(publication_summary.head(10).to_string(index=False))

    print(
        "\nEpitopes appearing in multiple publications: "
        f"{len(multi_publication)}"
    )

    if not multi_publication.empty:
        print("\nMULTI-PUBLICATION EPITOPES")
        print(multi_publication.head(20).to_string(index=False))

    print("\nFiles created:")
    print("data/processed/publication_summary.csv")
    print("data/processed/multi_publication_epitopes.csv")
    print("reports/publication_analysis_report.json")

    print("\n==============================================")


if __name__ == "__main__":
    analyze_publications()