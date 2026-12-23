
from pathlib import Path
import json
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
INPUT = ROOT / "data" / "processed" / "melanoma_integrated_assays.csv"
OUTPUT = ROOT / "reports" / "publication_audit.json"


def main():
    df = pd.read_csv(INPUT)

    required = ["epitope_iri", "pmid", "outcome"]
    missing = [c for c in required if c not in df.columns]

    if missing:
        raise ValueError(f"Missing columns: {missing}")

    df["pmid_clean"] = (
        df["pmid"].fillna("").astype(str).str.strip()
    )

    grouped = df.groupby("epitope_iri", dropna=True)

    records = []

    for epitope, group in grouped:
        publications = sorted(
            set(group["pmid_clean"]) - {""}
        )

        records.append({
            "epitope_iri": epitope,
            "assay_count": len(group),
            "publication_count": len(publications),
            "publication_ids": publications,
            "missing_pmid_assays": int(
                (group["pmid_clean"] == "").sum()
            )
        })

    audit = pd.DataFrame(records)

    report = {
        "total_assay_rows": len(df),
        "unique_epitopes": len(audit),
        "assays_without_pmid": int(
            (df["pmid_clean"] == "").sum()
        ),
        "epitopes_with_one_publication": int(
            (audit["publication_count"] == 1).sum()
        ),
        "epitopes_with_multiple_publications": int(
            (audit["publication_count"] > 1).sum()
        ),
        "epitopes_without_publication_id": int(
            (audit["publication_count"] == 0).sum()
        ),
        "multi_publication_examples": (
            audit[audit["publication_count"] > 1]
            .sort_values("publication_count", ascending=False)
            .to_dict(orient="records")
        )
    }

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)

    with open(OUTPUT, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=4)

    print("\n========== NEO PUBLICATION AUDIT ==========")

    for key, value in report.items():
        if key != "multi_publication_examples":
            print(f"{key}: {value}")

    print("\n========== MULTI-PUBLICATION EXAMPLES ==========")

    for item in report["multi_publication_examples"][:10]:
        print(f"\nEpitope: {item['epitope_iri']}")
        print(f"Assays: {item['assay_count']}")
        print(f"Publications: {item['publication_ids']}")

    print(f"\nReport saved: {OUTPUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
