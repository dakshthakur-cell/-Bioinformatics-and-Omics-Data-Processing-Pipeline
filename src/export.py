import json
import sqlite3
from pathlib import Path
import pandas as pd


def export_pipeline_outputs(
    omics_df: pd.DataFrame,
    fasta_df: pd.DataFrame,
    qc_report: dict,
    output_dir: str = "output",
) -> dict:
    """Export ML-ready feature tables to CSV, SQLite database, and JSON QC summary."""
    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    csv_file = out_path / "ml_ready_omics_features.csv"
    db_file = out_path / "bioinformatics_pipeline.db"
    qc_file = out_path / "qc_summary.json"

    omics_df.to_csv(csv_file, index=False)

    with sqlite3.connect(db_file) as conn:
        omics_df.to_sql("normalized_omics_features", conn, if_exists="replace", index=False)
        fasta_df.to_sql("parsed_sequences", conn, if_exists="replace", index=False)

    with open(qc_file, "w", encoding="utf-8") as fh:
        json.dump(qc_report, fh, indent=2)

    return {
        "csv_path": str(csv_file),
        "sqlite_path": str(db_file),
        "qc_json_path": str(qc_file),
    }
