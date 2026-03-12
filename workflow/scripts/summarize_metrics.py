#!/usr/bin/env python3

import pandas as pd
from pathlib import Path
import sys

# Read input and output paths from command-line arguments
# Usage: summarize_metrics.py <output_status_path> <metrics_dir>

if len(sys.argv) != 3:
    print("Usage: summarize_metrics.py <output_status_path> <metrics_dir>")
    sys.exit(1)

output_status_path = sys.argv[1]
metrics_dir = Path(sys.argv[2])

# Infer donor IDs from metrics_dir contents
donor_metrics_files = sorted(metrics_dir.glob("*/*.metrics.csv"))
donors = sorted({f.parent.name for f in donor_metrics_files})

status = []
for donor in donors:
    metrics_path = metrics_dir / donor / f"{donor}.metrics.csv"
    if not metrics_path.exists():
        status.append((donor, "missing"))
        continue
    try:
        df = pd.read_csv(metrics_path)
        if df.empty:
            status.append((donor, "empty"))
            continue
        row = df.iloc[0]
        skipped = str(row.get("donor_skipped", "false")).strip().lower() == "true"
        status.append((row["donor"], "skipped" if skipped else "done"))
    except Exception:
        status.append((donor, "error"))

summary = pd.DataFrame(status, columns=["donor", "status"])
summary.to_csv(output_status_path, index=False)
print(f"✅ Wrote summary to {output_status_path}")