import pandas as pd
import warnings

# Suppress deprecation and future warnings
warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", message="pkg_resources is deprecated")

# Edit these for your file and desired batch size
donor_csv = "/sc/arion/projects/psychAD/cci/250711_rerun_cci/data/metadata/psychad_subid_list.csv"
batch_size = 10
out_file = (
    "/sc/arion/projects/psychAD/cci/250711_rerun_cci/data/metadata/donor_batches.txt"
)

# Load donor IDs
df = pd.read_csv(donor_csv)
donors = df["SubID"].tolist()
n = len(donors)

with open(out_file, "w") as f:
    for i in range(0, n, batch_size):
        batch = donors[i : i + batch_size]
        f.write(",".join(str(d) for d in batch) + "\n")

print(f"Wrote {((n-1)//batch_size)+1} batches to {out_file}")
