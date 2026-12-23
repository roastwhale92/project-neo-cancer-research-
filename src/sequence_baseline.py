"""Exploratory peptide-composition baseline with publication-held-out CV.

This is a methodological benchmark for this curated dataset, not an
immunogenicity product or a clinical/biological claim. Ambiguously labelled
epitopes are excluded from the binary target. Each test fold holds out all
epitopes observed in its publication; epitopes spanning publications are
purged from training for that fold.
"""

from pathlib import Path
import json

import numpy as np
import pandas as pd
from sklearn.dummy import DummyClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.dummy import DummyClassifier
from sklearn.metrics import (accuracy_score, average_precision_score,
                             balanced_accuracy_score, brier_score_loss,
                             roc_auc_score)
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


ROOT = Path(__file__).resolve().parent.parent
INPUT_FILE = ROOT / "data" / "processed" / "melanoma_integrated_assays.csv"
OUTPUT_DIR = ROOT / "data" / "processed"
REPORT_DIR = ROOT / "reports"
AA = "ACDEFGHIKLMNPQRSTVWY"


def sequence_features(sequence):
    sequence = str(sequence).strip().upper()
    length = len(sequence)
    counts = {f"aa_{aa}": sequence.count(aa) / length for aa in AA}
    counts["length"] = length
    for position in range(1, 11):
        counts[f"pos{position}_length_ge_{position}"] = int(length >= position)
        for aa in AA:
            counts[f"pos{position}_{aa}"] = int(length >= position and sequence[position - 1] == aa)
    return counts


def run_benchmark():
    df = pd.read_csv(INPUT_FILE)
    required = ["epitope_iri", "epitope_sequence", "outcome", "pmid"]
    missing = [column for column in required if column not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns: {missing}")

    df["outcome_clean"] = df["outcome"].fillna("").astype(str).str.strip().str.lower()
    df["binary"] = np.where(df["outcome_clean"].str.startswith("positive"), 1,
                            np.where(df["outcome_clean"].eq("negative"), 0, np.nan))
    df["pmid_clean"] = df["pmid"].fillna("").astype(str).str.strip()
    protein_col = "Related Object | Molecule Parent IRI"
    if protein_col not in df.columns:
        protein_col = "Related Object | Molecule Parent"
    if protein_col not in df.columns:
        protein_col = None
    df = df.dropna(subset=["epitope_iri", "epitope_sequence"])
    df["epitope_sequence"] = df["epitope_sequence"].astype(str).str.strip().str.upper()

    rows = []
    for epitope, group in df.groupby("epitope_iri"):
        seqs = sorted(set(group["epitope_sequence"]) - {"", "NAN"})
        labels = set(group["binary"].dropna().astype(int))
        pubs = sorted(set(group.loc[group["pmid_clean"].ne(""), "pmid_clean"]))
        proteins = sorted(set(group[protein_col].dropna().astype(str).str.strip()) - {""}) if protein_col else []
        if len(seqs) != 1 or not seqs or not set(seqs[0]).issubset(set(AA)):
            continue
        label = next(iter(labels)) if len(labels) == 1 else np.nan
        row = {"epitope_iri": epitope, "sequence": seqs[0], "label": label,
               "publication_ids": pubs, "publication_count": len(pubs),
               "protein_ids": proteins, "protein_count": len(proteins),
               "assays": len(group), "positive_assays": int((group["binary"] == 1).sum()),
               "negative_assays": int((group["binary"] == 0).sum()),
               "conflicting": len(labels) > 1}
        row.update(sequence_features(seqs[0]))
        rows.append(row)
    all_epitopes = pd.DataFrame(rows)
    labeled = all_epitopes.dropna(subset=["label"]).copy()
    labeled["label"] = labeled["label"].astype(int)

    # Assign a single deterministic group to each eligible epitope. Multi-paper
    # epitopes are retained only if they fit one held-out test paper; they are
    # purged from training in any fold where they cross the test boundary.
    labeled = labeled[labeled["publication_count"] >= 1].reset_index(drop=True)
    primary_group = labeled["publication_ids"].map(lambda ids: ids[0])
    n_groups = int(primary_group.nunique())
    n_splits = min(5, n_groups)
    feature_cols = [c for c in labeled.columns if c.startswith("aa_") or c == "length" or c.startswith("pos")]
    X = labeled[feature_cols].astype(float)
    y = labeled["label"].to_numpy()
    group_values = primary_group.to_numpy()

    predictions = []
    fold_rows = []
    if n_splits >= 2 and len(np.unique(y)) == 2:
        splitter = GroupKFold(n_splits=n_splits)
        for fold, (train_idx, test_idx) in enumerate(splitter.split(X, y, group_values), 1):
            test_pubs = set(group_values[test_idx])
            test_epitopes = set(labeled.iloc[test_idx]["epitope_iri"])
            # Exclude cross-publication epitopes from training if any of their
            # publications occur in the test group.
            keep_train = []
            for idx in train_idx:
                pubs = set(labeled.iloc[idx]["publication_ids"])
                keep_train.append(not bool(pubs & test_pubs))
            train_idx = train_idx[np.asarray(keep_train, dtype=bool)]
            if len(np.unique(y[train_idx])) < 2:
                continue
            model = make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000, class_weight="balanced", random_state=13))
            model.fit(X.iloc[train_idx], y[train_idx])
            prob = model.predict_proba(X.iloc[test_idx])[:, 1]
            pred = (prob >= 0.5).astype(int)
            for idx, p, pr in zip(test_idx, prob, pred):
                predictions.append({"epitope_iri": labeled.iloc[idx]["epitope_iri"], "fold": fold,
                                    "label": int(y[idx]), "probability_positive": float(p), "prediction": int(pr),
                                    "test_publication": group_values[idx], "sequence": labeled.iloc[idx]["sequence"]})
            fold_rows.append({"fold": fold, "test_publication_groups": len(test_pubs),
                              "train_epitopes": int(len(train_idx)), "test_epitopes": int(len(test_idx)),
                              "train_positive": int(y[train_idx].sum()), "test_positive": int(y[test_idx].sum())})

    pred_df = pd.DataFrame(predictions)
    # Stronger generalization check: hold out parent proteins. For proteins
    # represented by several epitopes, all stay in one fold. Keep only entries
    # with exactly one annotated parent protein to avoid ambiguous grouping.
    protein_df = labeled[labeled["protein_count"].eq(1)].copy().reset_index(drop=True)
    protein_groups = protein_df["protein_ids"].map(lambda ids: ids[0])
    protein_preds = []
    protein_folds = []
    protein_splits = min(5, int(protein_groups.nunique()))
    if protein_splits >= 2 and protein_df["label"].nunique() == 2:
        PX = protein_df[feature_cols].astype(float)
        py = protein_df["label"].to_numpy()
        pg = protein_groups.to_numpy()
        for fold, (train_idx, test_idx) in enumerate(GroupKFold(n_splits=protein_splits).split(PX, py, pg), 1):
            model = make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000, class_weight="balanced", random_state=13))
            model.fit(PX.iloc[train_idx], py[train_idx])
            prob = model.predict_proba(PX.iloc[test_idx])[:, 1]
            for idx, p in zip(test_idx, prob):
                protein_preds.append({"epitope_iri": protein_df.iloc[idx]["epitope_iri"], "fold": fold,
                                      "parent_protein": pg[idx], "label": int(py[idx]), "probability_positive": float(p),
                                      "sequence": protein_df.iloc[idx]["sequence"]})
            protein_folds.append({"fold": fold, "train_epitopes": int(len(train_idx)), "test_epitopes": int(len(test_idx)),
                                  "test_parent_proteins": int(len(set(pg[test_idx])))})
    protein_pred_df = pd.DataFrame(protein_preds)
    if len(protein_pred_df) and protein_pred_df["label"].nunique() == 2:
        protein_y = protein_pred_df["label"]
        protein_p = protein_pred_df["probability_positive"]
        protein_metrics = {"evaluated_epitopes": int(len(protein_pred_df)),
                           "positive_prevalence": float(protein_y.mean()),
                           "roc_auc": float(roc_auc_score(protein_y, protein_p)),
                           "average_precision": float(average_precision_score(protein_y, protein_p)),
                           "prevalence_average_precision_baseline": float(protein_y.mean()),
                           "brier_score": float(brier_score_loss(protein_y, protein_p))}
    else:
        protein_metrics = {"evaluated_epitopes": int(len(protein_pred_df)), "note": "Insufficient class variation for protein-grouped CV."}

    # Length-only comparator using the same protein-held-out partitions.
    length_preds = []
    if protein_splits >= 2 and protein_df["label"].nunique() == 2:
        LX = protein_df[["length"]].astype(float)
        ly = protein_df["label"].to_numpy()
        lg = protein_groups.to_numpy()
        for fold, (train_idx, test_idx) in enumerate(GroupKFold(n_splits=protein_splits).split(LX, ly, lg), 1):
            model = make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000, class_weight="balanced", random_state=13))
            model.fit(LX.iloc[train_idx], ly[train_idx])
            probs = model.predict_proba(LX.iloc[test_idx])[:, 1]
            for idx, probability in zip(test_idx, probs):
                length_preds.append({"fold": fold, "label": int(ly[idx]), "probability_positive": float(probability)})
    length_pred_df = pd.DataFrame(length_preds)
    if len(length_pred_df) and length_pred_df["label"].nunique() == 2:
        length_y = length_pred_df["label"]
        length_p = length_pred_df["probability_positive"]
        length_metrics = {"roc_auc": float(roc_auc_score(length_y, length_p)),
                          "average_precision": float(average_precision_score(length_y, length_p)),
                          "brier_score": float(brier_score_loss(length_y, length_p))}
    else:
        length_metrics = {"note": "Insufficient class variation."}
    if not pred_df.empty:
        yy = pred_df["label"].to_numpy()
        pp = pred_df["probability_positive"].to_numpy()
        yh = pred_df["prediction"].to_numpy()
        eligible = pred_df.groupby("test_publication")["label"].agg(["size", "sum"])
        eligible = eligible[(eligible["sum"] > 0) & (eligible["sum"] < eligible["size"])]
        balanced = pred_df[pred_df["test_publication"].isin(eligible.index)]
        if len(balanced) and balanced["label"].nunique() == 2:
            balanced_metrics = {
                "publications_with_both_labels": int(len(eligible)),
                "epitopes": int(len(balanced)),
                "positive_prevalence": float(balanced["label"].mean()),
                "sequence_roc_auc": float(roc_auc_score(balanced["label"], balanced["probability_positive"])),
                "sequence_average_precision": float(average_precision_score(balanced["label"], balanced["probability_positive"])),
                "publication_only_average_precision": float(average_precision_score(
                    balanced["label"], balanced["test_publication"].map(
                        pred_df.groupby("test_publication")["label"].mean()).to_numpy())),
            }
        else:
            balanced_metrics = {"publications_with_both_labels": int(len(eligible)), "note": "No pooled both-class publication subset."}
        metrics = {
            "evaluated_epitopes": int(len(pred_df)),
            "roc_auc": float(roc_auc_score(yy, pp)) if len(np.unique(yy)) == 2 else None,
            "average_precision": float(average_precision_score(yy, pp)),
            "balanced_accuracy_at_0_5": float(balanced_accuracy_score(yy, yh)),
            "accuracy_at_0_5": float(accuracy_score(yy, yh)),
            "brier_score": float(brier_score_loss(yy, pp)),
            "positive_prevalence": float(np.mean(yy)),
            "dummy_prevalence_average_precision": float(np.mean(yy)),
            "balanced_publication_subset": balanced_metrics,
        }
    else:
        metrics = {"evaluated_epitopes": 0, "note": "Insufficient eligible groups or class variation for grouped CV."}

    report = {
        "purpose": "Exploratory sequence-composition baseline; no clinical or vaccine prediction claim.",
        "source": str(INPUT_FILE.relative_to(ROOT)),
        "all_valid_sequence_epitopes": int(len(all_epitopes)),
        "unique_binary_labeled_epitopes": int(len(labeled)),
        "conflicting_epitopes_excluded": int(all_epitopes["conflicting"].sum()),
        "unlabeled_epitopes_excluded": int(all_epitopes["label"].isna().sum()),
        "conflicting_label_epitopes_excluded": int(all_epitopes["conflicting"].sum()),
        "unique_publication_groups": n_groups,
        "cv_method": "5-fold GroupKFold by deterministic primary PMID; cross-publication epitopes purged from training when they overlap a test PMID.",
        "features": "Amino-acid composition, peptide length, and residue identity at positions 1-10.",
        "models": "Class-balanced logistic regression; prevalence baseline reported for average precision.",
        "folds": fold_rows,
        "metrics": metrics,
        "protein_grouped_cv": {
            "group_field": protein_col,
            "eligible_epitopes_with_one_parent_protein": int(len(protein_df)),
            "parent_protein_groups": int(protein_groups.nunique()),
            "folds": protein_folds,
            "metrics": protein_metrics,
            "length_only_comparator_metrics": length_metrics,
        },
        "limitations": [
            "IEDB assay labels reflect assay-specific observations and are not a single universal immunogenicity truth.",
            "Sequence-only features omit HLA context, processing, expression, assay conditions, and patient context.",
            "This internal retrospective benchmark is small and publication-biased; it does not establish generalization to new cancers or patients.",
        ],
    }
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    all_epitopes.to_csv(OUTPUT_DIR / "sequence_baseline_epitopes.csv", index=False)
    pred_df.to_csv(OUTPUT_DIR / "sequence_baseline_oof_predictions.csv", index=False)
    protein_pred_df.to_csv(OUTPUT_DIR / "sequence_baseline_protein_oof_predictions.csv", index=False)
    length_pred_df.to_csv(OUTPUT_DIR / "sequence_baseline_length_oof_predictions.csv", index=False)
    with (REPORT_DIR / "sequence_baseline_report.json").open("w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
    print("\n========== NEO SEQUENCE BASELINE ==========")
    print(json.dumps(report, indent=2))
    print("Files: data/processed/sequence_baseline_epitopes.csv, data/processed/sequence_baseline_oof_predictions.csv, reports/sequence_baseline_report.json")


if __name__ == "__main__":
    run_benchmark()
