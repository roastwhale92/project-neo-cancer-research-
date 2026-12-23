
from dataclasses import dataclass, asdict
from typing import Any
import pandas as pd


VALID_LABELS = {
    "positive",
    "negative",
    "unknown"
}

AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")


@dataclass
class ValidationReport:
    total_rows: int
    missing_values: int
    duplicate_rows: int
    invalid_sequences: int
    invalid_labels: int
    quality_score: float
    warnings: list[str]


def validate_sequence(sequence: Any) -> bool:
    """Validate a peptide sequence."""

    if not isinstance(sequence, str):
        return False

    sequence = sequence.strip().upper()

    if not sequence:
        return False

    return all(char in AMINO_ACIDS for char in sequence)


def validate_dataset(df: pd.DataFrame) -> ValidationReport:
    """Validate a research dataset."""

    required_columns = {"peptide", "label"}

    # Check required columns first.
    missing_columns = required_columns - set(df.columns)

    if missing_columns:
        raise ValueError(
            f"Missing required columns: {sorted(missing_columns)}"
        )

    # Reject empty datasets.
    if df.empty:
        raise ValueError("Dataset is empty.")

    warnings = []

    missing_values = int(df.isna().sum().sum())
    duplicate_rows = int(df.duplicated().sum())

    invalid_sequences = int(
        (~df["peptide"].apply(validate_sequence)).sum()
    )

    labels = (
        df["label"]
        .astype("string")
        .str.strip()
        .str.lower()
    )

    invalid_labels = int(
        (~labels.isin(VALID_LABELS)).sum()
    )

    if missing_values:
        warnings.append("Dataset contains missing values.")

    if duplicate_rows:
        warnings.append("Dataset contains duplicate rows.")

    if invalid_sequences:
        warnings.append("Some peptide sequences are invalid.")

    if invalid_labels:
        warnings.append("Some labels are not recognized.")

    checks = [
        missing_values == 0,
        duplicate_rows == 0,
        invalid_sequences == 0,
        invalid_labels == 0
    ]

    quality_score = round(
        sum(checks) / len(checks) * 100, 2
    )

    return ValidationReport(
        total_rows=len(df),
        missing_values=missing_values,
        duplicate_rows=duplicate_rows,
        invalid_sequences=invalid_sequences,
        invalid_labels=invalid_labels,
        quality_score=quality_score,
        warnings=warnings
    )


def print_report(report: ValidationReport):
    """Display the validation report."""

    print("\n========== NEO DATA VALIDATION ==========")

    for key, value in asdict(report).items():
        print(f"{key.replace('_', ' ').title()}: {value}")

    print("=========================================\n")
