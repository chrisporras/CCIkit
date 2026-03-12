import pandas as pd
from pathlib import Path
import pyarrow.parquet as pq
import yaml

# Load config.yaml
with open("config.yaml") as f:
    config = yaml.safe_load(f)

donors = set(config["donors"])
result_dir = Path(config["results_dir"]) / config["sample_label"] / config["cell_label"]

status = []

for donor in sorted(donors):
    parquet = result_dir / f"{donor}.parquet"
    log = result_dir / f"{donor}.log"

    if not parquet.exists():
        status.append((donor, "missing"))
        continue

    try:
        metadata = pq.read_metadata(parquet)
        md = metadata.metadata or {}
        if b"donor_skipped" in md and md[b"donor_skipped"] == b"true":
            status.append((donor, "skipped"))
        else:
            status.append((donor, "done"))
    except Exception:
        status.append((donor, "error"))

summary_df = pd.DataFrame(status, columns=["Donor", "Status"])
summary_df.to_csv("liana_donor_status_summary.csv", index=False)
print(summary_df["Status"].value_counts())
