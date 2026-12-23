
import pandas as pd
import pytest

from src.data_validator import (
    validate_sequence,
    validate_dataset
)


def test_valid_sequence():
    assert validate_sequence("SIINFEKL") is True


def test_invalid_sequence():
    assert validate_sequence("INVALID123") is False


def test_empty_sequence():
    assert validate_sequence("") is False


def test_invalid_amino_acid():
    assert validate_sequence("ABCXYZ") is False


def test_valid_dataset():
    df = pd.DataFrame({
        "peptide": ["SIINFEKL", "GILGFVFTL"],
        "label": ["positive", "negative"]
    })

    report = validate_dataset(df)

    assert report.total_rows == 2
    assert report.quality_score == 100


def test_duplicate_detection():
    df = pd.DataFrame({
        "peptide": ["SIINFEKL", "SIINFEKL"],
        "label": ["positive", "positive"]
    })

    report = validate_dataset(df)

    assert report.duplicate_rows == 1


def test_invalid_label_detection():
    df = pd.DataFrame({
        "peptide": ["SIINFEKL"],
        "label": ["maybe"]
    })

    report = validate_dataset(df)

    assert report.invalid_labels == 1


def test_missing_values():
    df = pd.DataFrame({
        "peptide": ["SIINFEKL", None],
        "label": ["positive", None]
    })

    report = validate_dataset(df)

    assert report.missing_values == 2


def test_empty_dataset():
    df = pd.DataFrame(columns=["peptide", "label"])

    with pytest.raises(ValueError):
        validate_dataset(df)


def test_missing_columns():
    df = pd.DataFrame({
        "sequence": ["SIINFEKL"]
    })

    with pytest.raises(ValueError):
        validate_dataset(df)
