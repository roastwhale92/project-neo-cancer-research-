
from pathlib import Path
import json
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent

INPUT_FILE = ROOT / "data" / "processed" / "melanoma_integrated_assays.csv"
OUTPUT_FILE = ROOT / "data" / "processed" / "epitope_evidence.csv"
REPORT_FILE = ROOT / "reports" / "evidence_report.json"


def analyze_evidence():
    print("\n========== NEO EVIDENCE ANALYZER ==========")

    if not INPUT_FILE.exists():
        raise FileNotFoundError(f"Dataset not found: {INPUT_FILE}")

    df = pd.read_csv(INPUT_FILE)

    required = ["epitope_iri", "outcome", "pmid", "assay_method"]

    missing = [column for column in required if column not in df.columns]

    if missing:
        raise ValueError(f"Missing required columns: {missing}")

    # Normalize assay outcomes.
    df["outcome_clean"] = (
        df["outcome"].fillna("Unknown").astype(str).str.strip().str.lower()
    )

    df["is_positive"] = df["outcome_clean"].str.startswith("positive")
    df["is_negative"] = df["outcome_clean"].eq("negative")

    results = []

    for epitope_id, group in df.groupby("epitope_iri", dropna=True):

        total = len(group)
        positive = int(group["is_positive"].sum())
        negative = int(group["is_negative"].sum())
        other = total - positive - negative

        publications = group["pmid"].dropna().astype(str).nunique()
        methods = group["assay_method"].dropna().astype(str).nunique()

        positive_rate = positive / total if total else 0

        # Descriptive score only; not a biological prediction.
        evidence_score = (
            positive_rate * 50
            + min(publications, 10) * 3
            + min(methods, 5) * 2
        )

        sequences = (
            group["epitope_sequence"].dropna().astype(str).unique()
            if "epitope_sequence" in group.columns
            else []
        )

        mutations = (
            group["mutation"].dropna().astype(str).unique()
            if "mutation" in group.columns
            else []
        )

        results.append({
            "epitope_iri": epitope_id,
            "epitope_sequence": sequences[0] if len(sequences) else None,
            "mutation": "; ".join(mutations),
            "total_assays": total,
            "positive_assays": positive,
            "negative_assays": negative,
            "other_assays": other,
            "positive_rate": round(positive_rate, 4),
            "unique_publications": publications,
            "unique_assay_methods": methods,
            "evidence_score": round(evidence_score, 2),
            "conflicting_outcomes": positive > 0 and negative > 0,
        })

    result_df = pd.DataFrame(results)

    result_df = result_df.sort_values(
        ["evidence_score", "total_assays"],
        ascending=[False, False]
    )

    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    REPORT_FILE.parent.mkdir(parents=True, exist_ok=True)

    result_df.to_csv(OUTPUT_FILE, index=False)

    report = {
        "assay_records_analyzed": len(df),
        "unique_epitopes_analyzed": len(result_df),
        "epitopes_with_conflicting_outcomes": int(
            result_df["conflicting_outcomes"].sum()
        ),
        "epitopes_with_multiple_publications": int(
            (result_df["unique_publications"] > 1).sum()
        ),
        "epitopes_with_no_positive_assays": int(
            (result_df["positive_assays"] == 0).sum()
        ),
        "score_explanation": (
            "Descriptive research-evidence score, not a validated "
            "biological or clinical prediction."
        )
    }

    with open(REPORT_FILE, "w", encoding="utf-8") as file:
        json.dump(report, file, indent=4)

    print(f"Assay records analyzed: {len(df)}")
    print(f"Unique epitopes analyzed: {len(result_df)}")
    print(
        "Conflicting outcomes: "
        f"{report['epitopes_with_conflicting_outcomes']}"
    )
    print(
        "Epitopes with multiple publications: "
        f"{report['epitopes_with_multiple_publications']}"
    )

    print("\n========== TOP 10 EVIDENCE RECORDS ==========")
    print(result_df.head(10).to_string(index=False))

    print("\nFiles created:")
    print(OUTPUT_FILE.relative_to(ROOT))
    print(REPORT_FILE.relative_to(ROOT))


if __name__ == "__main__":
    analyze_evidence()
