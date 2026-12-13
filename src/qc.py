import numpy as np
import pandas as pd


def validate_and_clean_omics(
    df: pd.DataFrame,
    meta_cols=("feature_id", "gene_symbol"),
    min_nonzero_fraction: float = 0.5,
) -> tuple[pd.DataFrame, dict]:
    """Validate schema, filter sparse/low-QC features, and impute missing values."""
    missing_meta = [c for c in meta_cols if c not in df.columns]
    if missing_meta:
        raise ValueError(f"Missing required metadata columns: {missing_meta}")

    sample_cols = [c for c in df.columns if c not in meta_cols]
    initial_count = len(df)

    # Deduplicate by feature_id
    df_clean = df.drop_duplicates(subset=["feature_id"]).copy()

    # Filter features with insufficient non-zero / non-null detections across samples
    valid_detections = (df_clean[sample_cols].fillna(0) > 0).sum(axis=1)
    min_required = int(np.ceil(len(sample_cols) * min_nonzero_fraction))
    df_clean = df_clean[valid_detections >= min_required].copy()

    # Row-wise median imputation for remaining partial missing entries
    row_medians = df_clean[sample_cols].median(axis=1)
    for col in sample_cols:
        df_clean[col] = df_clean[col].fillna(row_medians)

    qc_report = {
        "initial_features": initial_count,
        "retained_features": len(df_clean),
        "removed_low_qc_features": initial_count - len(df_clean),
        "sample_columns": sample_cols,
    }
    return df_clean.reset_index(drop=True), qc_report
