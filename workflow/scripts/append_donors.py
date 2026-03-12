import pandas as pd
import yaml

# Load donor list
csv_path = "/sc/arion/projects/psychAD/cci/250711_rerun_cci/data/psychad_subid_list.csv"
df = pd.read_csv(csv_path)
donors = df["SubID"].dropna().unique().tolist()

# Load and update config.yaml
config_path = "/sc/arion/projects/psychAD/cci/250711_rerun_cci/config.yaml"

with open(config_path, "r") as f:
    config = yaml.safe_load(f)

config["donors"] = sorted(donors)

# Write back to file
with open(config_path, "w") as f:
    yaml.dump(config, f, default_flow_style=False)

config["donors"][:5]  # Preview first 5 donor IDs to confirm update
