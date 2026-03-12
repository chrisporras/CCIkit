import pandas as pd
import os
from glob import glob
import argparse


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input_dir", required=True, help="Path to dream/per_contrast directory"
    )
    parser.add_argument(
        "--threshold", required=True, help="Missing data threshold (e.g. 0.95)"
    )
    parser.add_argument(
        "--score_column", required=True, help="Score column (e.g. magnitude_rank)"
    )
    parser.add_argument(
        "--output_dir", required=True, help="Directory to write merged file"
    )
    return parser.parse_args()


def extract_contrast_from_path(path):
    return os.path.basename(os.path.dirname(path))


def main():
    args = parse_args()
    pattern = os.path.join(args.input_dir, "*", f"dream_*_{args.score_column}.parquet")

    parquet_files = glob(pattern)
    results = []

    for path in parquet_files:
        if "_quadratic" in path or "_donor_summary" in path:
            continue
        contrast = extract_contrast_from_path(path)
        df = pd.read_parquet(path)
        df["contrast"] = contrast
        results.append(df)

    if not results:
        raise ValueError("No matching parquet files found.")

    merged = pd.concat(results, ignore_index=True)

    output_file = os.path.join(
        args.output_dir,
        f"dream_merged_toptables_{args.threshold}_{args.score_column}.parquet",
    )
    merged.to_parquet(output_file, index=False)
    print(f"✅ Merged to: {output_file}")


if __name__ == "__main__":
    main()
