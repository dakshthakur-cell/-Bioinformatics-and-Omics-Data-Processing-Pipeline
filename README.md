# Bioinformatics & Omics Data-Processing Pipeline

A modular Python ETL and preprocessing pipeline to ingest, validate, normalize, and export biological sequence (FASTA), gene expression, and proteomics/mass-spectrometry tabular datasets for downstream statistical analysis and machine learning workflows.

## Architecture
- `src/ingest.py` — Parses FASTA biological sequences and tabular gene expression / mass-spectrometry intensity matrices.
- `src/qc.py` — Validates schemas, handles missing/zero-inflated values, filters low-quality features, and flags statistical outliers.
- `src/normalize.py` — Applies log2 transformation, sample-wise median/quantile scaling, and z-score standardization.
- `src/export.py` — Exports ML-ready feature tables to CSV and SQLite relational tables with summary QC metrics.
- `main.py` — End-to-end CLI runner executing all pipeline stages on sample datasets.

## Quickstart
```bash
pip install -r requirements.txt
python main.py
```
