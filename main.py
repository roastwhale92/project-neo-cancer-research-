
import pandas as pd

from src.data_validator import (
    validate_dataset,
    print_report
)


def main():

    # Synthetic test data, not patient data.
    dataset = pd.DataFrame({
        "peptide": [
            "SIINFEKL",
            "GILGFVFTL",
            "NLVPMVATV",
            "INVALID123",
            "SIINFEKL"
        ],
        "label": [
            "positive",
            "negative",
            "positive",
            "unknown",
            "positive"
        ]
    })

    print("NEO Research Engine v0.1")
    print("Running dataset validation...")

    report = validate_dataset(dataset)

    print_report(report)


if __name__ == "__main__":
    main()
