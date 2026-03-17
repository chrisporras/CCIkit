#!/usr/bin/env python3

import argparse
import pandas as pd


def chunk(lst, n):
    for i in range(0, len(lst), n):
        yield lst[i:i+n]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input_csv", required=True)
    parser.add_argument("--column", required=True)
    parser.add_argument("--batch_size", type=int, default=10)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    df = pd.read_csv(args.input_csv)
    donors = df[args.column].dropna().astype(str).drop_duplicates().tolist()

    with open(args.output, "w") as f:
        for batch in chunk(donors, args.batch_size):
            f.write(",".join(batch) + "\n")

    print(f"Wrote {len(donors)} donors to batched file: {args.output}")


if __name__ == "__main__":
    main()