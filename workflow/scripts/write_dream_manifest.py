import argparse
import pandas as pd
import os
from glob import glob


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--input_dir", required=True)
    p.add_argument("--output", required=True)
    return p.parse_args()


def extract_metadata(path):
    df = pd.read_parquet(path, columns=["threshold", "score_column"])
    return {
        "contrast": os.path.basename(path).split("_")[1],
        "regression_mode": "quadratic" if "quadratic" in path else "linear",
        "threshold": df["threshold"].iloc[0],
        "score_column": df["score_column"].iloc[0],
        "path": path,
    }


def extract_donor_summary(path):
    df = pd.read_csv(path)
    row = df.iloc[0].to_dict()
    row["donor_summary_path"] = path
    return row


def main():
    args = parse_args()

    toptables = glob(os.path.join(args.input_dir, "per_contrast", "*", "*.parquet"))
    summaries = glob(
        os.path.join(args.input_dir, "per_contrast", "*", "*_donor_summary.csv")
    )

    records = [
        extract_metadata(f) for f in toptables if "quadratic" not in f
    ]  # or include if needed
    summary_records = [extract_donor_summary(f) for f in summaries]

    df_meta = pd.DataFrame(records)
    df_summary = pd.DataFrame(summary_records)

    # Merge by contrast, score_column, and threshold for alignment
    merged = pd.merge(
        df_meta, df_summary, on=["contrast", "score_column", "threshold"], how="outer"
    )

    merged.to_csv(args.output, index=False)


if __name__ == "__main__":
    main()
