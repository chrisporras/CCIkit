# check_missing_donors.py

import os
import argparse
import pandas as pd
from pathlib import Path
import yaml


def load_expected_donors(config_path):
    with open(config_path) as f:
        config = yaml.safe_load(f)
    return set(config["donors"])


def get_completed_donors(results_dir):
    result_dir = Path(results_dir)
    return set(f.stem for f in result_dir.glob("*.parquet"))


def find_missing_donors(expected, completed):
    return sorted(expected - completed)


def main(config_path, results_dir, output_report):
    expected = load_expected_donors(config_path)
    completed = get_completed_donors(results_dir)
    missing = find_missing_donors(expected, completed)

    df = pd.DataFrame(missing, columns=["MissingDonors"])
    df.to_csv(output_report, index=False)
    print(f"Found {len(missing)} donors without completed results.")
    print(f"Report written to {output_report}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Check for missing donor results.")
    parser.add_argument("--config", required=True, help="Path to config.yaml")
    parser.add_argument("--results_dir", required=True, help="Directory containing donor result .parquet files")
    parser.add_argument("--output", default="missing_donors_report.csv", help="Output CSV report")
    args = parser.parse_args()

    main(args.config, args.results_dir, args.output)
