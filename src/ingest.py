import pandas as pd
from pathlib import Path


def parse_fasta(fasta_path: str) -> pd.DataFrame:
    """Parse a FASTA file into a structured DataFrame with sequence statistics."""
    records = []
    header, seq_chunks = None, []

    with open(fasta_path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    seq = "".join(seq_chunks)
                    records.append(_build_seq_record(header, seq))
                header = line[1:]
                seq_chunks = []
            else:
                seq_chunks.append(line)
        if header is not None:
            seq = "".join(seq_chunks)
            records.append(_build_seq_record(header, seq))

    return pd.DataFrame(records)


def _build_seq_record(header: str, seq: str) -> dict:
    seq_upper = seq.upper()
    length = len(seq_upper)
    hydrophobic = sum(seq_upper.count(aa) for aa in "AILMFWV")
    return {
        "record_id": header.split()[0],
        "description": header,
        "sequence": seq_upper,
        "length": length,
        "hydrophobic_ratio": round(hydrophobic / length, 4) if length else 0.0,
    }


def load_omics_matrix(csv_path: str) -> pd.DataFrame:
    """Load tabular expression or mass-spectrometry intensity matrix."""
    path = Path(csv_path)
    if not path.exists():
        raise FileNotFoundError(f"Omics input file not found: {csv_path}")
    return pd.read_csv(path)
