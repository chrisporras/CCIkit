# diagnose_missing_donors.py

import os
import re
import argparse
import yaml
import pandas as pd
from pathlib import Path


def load_config_donors(config_path):
    with open(config_path) as f:
        config = yaml.safe_load(f)
    return config["donors"]


def scan_runlogs(donor, result_dir):
    runlog_path = result_dir / f"{donor}.runlog.txt"
    if runlog_path.exists():
        with open(runlog_path, "r", errors="ignore") as f:
            text = f.read()
        if "Error processing donor" in text:
            return "Runlog: Error processing donor"
        elif "Traceback" in text:
            trace = text.split("Traceback")[-1].splitlines()[:5]
            return "Runlog Traceback: " + " | ".join(trace)
        elif "Skipping donor" in text:
            return "Runlog: Skipped due to low cell count"
        else:
            return "Runlog: Unknown issue"
    else:
        return None  # No runlog


def scan_lsf_logs(index, log_dir):
    err_log = next(log_dir.glob(f"liana_err.*.{index}"), None)
    out_log = next(log_dir.glob(f"liana_out.*.{index}"), None)
    for log in [err_log, out_log]:
        if log and log.exists():
            with open(log, "r", errors="ignore") as f:
                text = f.read()
            if "Error processing donor" in text:
                return f"LSF Log: Error processing donor at index {index}"
            elif "Traceback" in text:
                trace = text.split("Traceback")[-1].splitlines()[:5]
                return f"LSF Traceback: {' | '.join(trace)}"
            elif "Skipping donor" in text:
                return f"LSF: Skipped donor {index}"
            else:
                return f"LSF: Unknown issue for donor index {index}"
    return "No log found"


def main(config_path, result_dir_path, log_dir_path, report_out):
    donors = load_config_donors(config_path)
    result_dir = Path(result_dir_path)
    log_dir = Path(log_dir_path)

    records = []
    for index, donor in enumerate(donors, start=1):
        donor_result = result_dir / f"{donor}.parquet"
        if donor_result.exists():
            continue  # Skip successful

        runlog_status = scan_runlogs(donor, result_dir)
        if runlog_status:
            error = runlog_status
        else:
            error = scan_lsf_logs(index, log_dir)

        records.append({"Donor": donor, "JobIndex": index, "Issue": error})

    df = pd.DataFrame(records)
    df.to_csv(report_out, index=False)
    print(f"Written diagnostic report for {len(df)} missing donors to {report_out}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Diagnose missing donors from LIANA pipeline"
    )
    parser.add_argument("--config", required=True, help="Path to config.yaml")
    parser.add_argument(
        "--result_dir", required=True, help="Path to result parquet directory"
    )
    parser.add_argument("--log_dir", required=True, help="Path to LSF logs directory")
    parser.add_argument(
        "--output", default="missing_donor_diagnostics.csv", help="Output report path"
    )
    args = parser.parse_args()

    main(args.config, args.result_dir, args.log_dir, args.output)
