import numpy as np
import pandas as pd


def _row_zscore(row: pd.Series) -> np.ndarray:
    """Compute sample z-score (ddof=1) using pure NumPy."""
    vals = row.to_numpy(dtype=float)
    std = vals.std(ddof=1)
    if std > 0:
        return (vals - vals.mean()) / std
    return np.zeros_like(vals)


def normalize_omics_matrix(
    df: pd.DataFrame,
    sample_cols: list[str],
    pseudocount: float = 1.0,
) -> pd.DataFrame:
    """Apply log2 transformation, sample-wise median centering, and z-score scaling."""
    norm_df = df.copy()

    # 1. Log2 transformation to stabilize variance in mass-spec / expression intensities
    log_data = np.log2(norm_df[sample_cols].clip(lower=0) + pseudocount)

    # 2. Sample-wise median centering (corrects loading/instrument batch shifts)
    sample_medians = log_data.median(axis=0)
    global_median = sample_medians.median()
    centered = log_data.sub(sample_medians, axis=1).add(global_median)

    # 3. Feature-wise Z-score standardization for ML model readiness
    z_scored = centered.apply(_row_zscore, axis=1, result_type="expand")
    z_scored.columns = [f"{c}_zscore" for c in sample_cols]

    # Compute differential fold-change (Treatment vs Control) if columns follow naming convention
    ctrl_cols = [c for c in sample_cols if "ctrl" in c.lower()]
    treat_cols = [c for c in sample_cols if "treat" in c.lower()]
    if ctrl_cols and treat_cols:
        norm_df["log2_fold_change"] = (
            centered[treat_cols].mean(axis=1) - centered[ctrl_cols].mean(axis=1)
        ).round(4)

    return pd.concat(
        [
            norm_df[["feature_id", "gene_symbol"]],
            centered.round(4),
            z_scored.round(4),
            norm_df[["log2_fold_change"]],
        ],
        axis=1,
    )