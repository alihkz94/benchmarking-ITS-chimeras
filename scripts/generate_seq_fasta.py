#!/usr/bin/env python
"""
Generate separate FASTA files for MOCK 1 and MOCK 2 batches from seq Excel file.
Headers include sequence ID and abundance (size). Sequences are single-line and
sorted by abundance (descending).
"""

import argparse
import os

import pandas as pd


def _build_abundance_table(df, seq_col, mock_col, mock2_col):
    """Return a dataframe with MOCK and MOCK_2 abundance columns."""
    if mock_col in df.columns and mock2_col in df.columns:
        return df

    if "SampleID" not in df.columns or "Abundance" not in df.columns:
        raise ValueError(
            "Missing abundance columns. Expected either PACBvs__MOCK/PACBvs__MOCK_2 "
            "or SampleID/Abundance columns."
        )

    required = ["SeqID", seq_col, "SampleID", "Abundance"]
    missing = [col for col in required if col not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns: {missing}")

    pivot = (
        df[required]
        .pivot_table(
            index=["SeqID", seq_col],
            columns="SampleID",
            values="Abundance",
            aggfunc="sum",
            fill_value=0,
        )
        .reset_index()
    )

    if mock_col not in pivot.columns or mock2_col not in pivot.columns:
        raise ValueError(
            f"SampleID values must include {mock_col} and {mock2_col}. "
            f"Found: {sorted([c for c in pivot.columns if c not in ['SeqID', seq_col]])}"
        )

    return pivot


def generate_fasta_files(excel_file, sheet_name, output_dir, seq_col, mock_col, mock2_col):
    """Generate FASTA files for MOCK and MOCK_2 batches."""
    print(f"Reading Excel file: {excel_file}")
    df = pd.read_excel(excel_file, sheet_name=sheet_name)
    df = _build_abundance_table(df, seq_col, mock_col, mock2_col)

    os.makedirs(output_dir, exist_ok=True)

    # MOCK 1
    print("\nProcessing MOCK 1 batch...")
    mock1_file = os.path.join(output_dir, "MOCK_1_batch.fasta")
    mock1_data = df[df[mock_col] > 0].copy()
    mock1_data = mock1_data.sort_values(by=mock_col, ascending=False)

    with open(mock1_file, "w") as f:
        for _, row in mock1_data.iterrows():
            seq_id = row["SeqID"]
            abundance = int(row[mock_col])
            sequence = str(row[seq_col]).strip()
            header = f">{seq_id};size={abundance}"
            f.write(f"{header}\n")
            f.write(f"{sequence}\n")

    print(f"  Created {mock1_file} with {len(mock1_data)} sequences")

    # MOCK 2
    print("Processing MOCK 2 batch...")
    mock2_file = os.path.join(output_dir, "MOCK_2_batch.fasta")
    mock2_data = df[df[mock2_col] > 0].copy()
    mock2_data = mock2_data.sort_values(by=mock2_col, ascending=False)

    with open(mock2_file, "w") as f:
        for _, row in mock2_data.iterrows():
            seq_id = row["SeqID"]
            abundance = int(row[mock2_col])
            sequence = str(row[seq_col]).strip()
            header = f">{seq_id};size={abundance}"
            f.write(f"{header}\n")
            f.write(f"{sequence}\n")

    print(f"  Created {mock2_file} with {len(mock2_data)} sequences")


def main():
    parser = argparse.ArgumentParser(description="Generate MOCK FASTA files from seq Excel")
    parser.add_argument(
        "--excel",
        default="/media/ali/HDD1/Leho_chimera/seq/PACBvs__Mock_chimeras.xlsx",
        help="Path to the Excel file",
    )
    parser.add_argument("--sheet", default="ITS", help="Sheet name")
    parser.add_argument("--seq-col", default="Sequence", help="Sequence column name")
    parser.add_argument("--mock-col", default="PACBvs__MOCK", help="MOCK abundance column")
    parser.add_argument("--mock2-col", default="PACBvs__MOCK_2", help="MOCK_2 abundance column")
    parser.add_argument(
        "--output-dir",
        default="/media/ali/HDD1/Leho_chimera/seq",
        help="Output directory for FASTA files",
    )

    args = parser.parse_args()
    generate_fasta_files(
        args.excel,
        args.sheet,
        args.output_dir,
        args.seq_col,
        args.mock_col,
        args.mock2_col,
    )
    print("\nDone.")


if __name__ == "__main__":
    main()
