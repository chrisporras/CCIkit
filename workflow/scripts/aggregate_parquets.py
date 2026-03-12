#!/usr/bin/env python3

import pandas as pd
from pathlib import Path
import argparse

parser = argparse.ArgumentParser(description="Aggregate LIANA donor parquet files.")
parser.add_argument("--input_dir", required=True, help="Directory containing donor subdirectories with .parquet files")
parser.add_argument("--output_path", required=True, help="Path to save the aggregated parquet file")
args = parser.parse_args()

input_dir = Path(args.input_dir)
all_dfs = []

# 🔍 Look for .parquet files one level down (e.g., input_dir/donor123/donor123.parquet)
for file in sorted(input_dir.glob("*/*.parquet")):
    donor = file.stem
    try:
        df = pd.read_parquet(file)
        if df.empty:
            continue
        df["donor"] = donor
        df["cci"] = df["source"] + ":" + df["ligand_complex"] + "->" + df["target"] + ":" + df["receptor_complex"]
        all_dfs.append(df)
    except Exception as e:
        print(f"⚠️ Skipping {file.name}: {e}")

# ✅ Combine and write output
if all_dfs:
    combined = pd.concat(all_dfs, ignore_index=True)
    combined.to_parquet(args.output_path, index=False)
    print(f"✅ Aggregated parquet written to {args.output_path}")
else:
    print("⚠️ No valid data found to aggregate.")
