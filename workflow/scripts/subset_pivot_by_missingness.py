#!/usr/bin/env python3

import os
import argparse
import numpy as np
import pandas as pd
import pyarrow.parquet as pq


def parse_args():
    parser = argparse.ArgumentParser(
        description="Subset pivot file based on completeness (non-NA fraction) across donor columns."
    )
    parser.add_argument(
        "--input", type=str, required=True, help="Path to the full pivot Parquet file"
    )
    parser.add_argument(
        "--output_files",
        type=str,
        nargs="+",
        required=True,
        help="List of output file paths corresponding to thresholds",
    )
    parser.add_argument(
        "--thresholds",
        type=float,
        nargs="+",
        required=True,
        help="List of thresholds (fraction of non-NA values required per CCI row)",
    )
    return parser.parse_args()


def validate(df, input_path):
    if df.shape[1] < 2:
        raise ValueError(
            f"❌ Input file must have at least 2 columns (CCI + donors). Got: {df.columns.tolist()}"
        )
    if df.empty:
        raise ValueError(f"❌ Input file '{input_path}' is empty.")


def main():
    args = parse_args()

    if len(args.thresholds) != len(args.output_files):
        raise ValueError(
            f"❌ Number of thresholds ({len(args.thresholds)}) does not match number of output files ({len(args.output_files)})."
        )

    print(f"📂 Reading input file: {args.input}")
    df = pd.read_parquet(args.input)
    validate(df, args.input)

    # cci_col = df.columns[0]
    donor_cols = df.columns[1:]

    print(f"🧪 Detected {len(donor_cols)} donor columns")
    print(f"📊 Total CCI rows: {df.shape[0]}")

    for thresh, out_path in zip(args.thresholds, args.output_files):
        out_dir = os.path.dirname(out_path)
        os.makedirs(out_dir, exist_ok=True)

        # Calculate completeness (non-NA fraction) per row
        completeness = df[donor_cols].notna().mean(axis=1)
        df_filtered = df.loc[completeness >= thresh]

        if df_filtered.empty:
            print(f"⚠️  Threshold {thresh:.2f}: No rows passed filter — skipping.")
            continue

        df_filtered.to_parquet(out_path)

        metadata_path = os.path.join(out_dir, "metadata.txt")
        with open(metadata_path, "w") as meta_out:
            meta_out.write(f"threshold: {thresh:.2f}\n")
            meta_out.write(f"cci_retained: {df_filtered.shape[0]}\n")
            meta_out.write(f"total_cci: {df.shape[0]}\n")
            meta_out.write(f"donors: {len(donor_cols)}\n")
            meta_out.write(f"input_file: {args.input}\n")

        print(f"✅ Saved {df_filtered.shape[0]} rows to {out_path}")


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print(f"❌ ERROR: {e}")
        exit(1)
