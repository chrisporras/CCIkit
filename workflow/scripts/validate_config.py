#!/usr/bin/env python3

import sys
import yaml
from pathlib import Path

# === Load config.yaml ===
if len(sys.argv) < 2:
    print("Usage: python validate_config.py <config.yaml>")
    sys.exit(1)

config_path = Path(sys.argv[1])
if not config_path.exists():
    print(f"❌ Config file not found: {config_path}")
    sys.exit(1)

with open(config_path) as f:
    config = yaml.safe_load(f)

# === Required keys ===
required_keys = [
    "sample_label",
    "cell_label",
    "data_dir",
    "results_dir",
    "h5ad_file",
    "donor_file",
    # "metadata_file",
    # "contrasts",
]

missing_keys = [key for key in required_keys if key not in config]
if missing_keys:
    print(f"❌ Missing required config keys: {', '.join(missing_keys)}")
    sys.exit(1)

# === Path checks ===
data_dir = Path(config["data_dir"])
results_dir = Path(config["results_dir"])
h5ad_file = data_dir / config["h5ad_file"]
# metadata_file = Path(config["metadata_file"])

errors = []

if not data_dir.exists():
    errors.append(f"data_dir not found: {data_dir}")
if not results_dir.exists():
    errors.append(f"results_dir not found: {results_dir}")
if not h5ad_file.exists():
    errors.append(f"h5ad_file not found: {h5ad_file}")
# if not metadata_file.exists():
#     errors.append(f"metadata_file not found: {metadata_file}")

# === Donor list ===
# donors = config.get("donors", [])
# if not isinstance(donors, list) or not donors:
#     errors.append("donors must be a non-empty list")

# === Contrasts ===
# contrasts = config.get("contrasts", [])
# if not isinstance(contrasts, list) or not contrasts:
#     errors.append("contrasts must be a non-empty list")

# === Optional but type-checked keys ===
if "score_column" in config and not isinstance(config["score_column"], str):
    errors.append("score_column must be a string")

if "n_cores" in config and not isinstance(config["n_cores"], int):
    errors.append("n_cores must be an integer")

if "regression_mode" in config:
    if config["regression_mode"] not in ["linear", "quadratic"]:
        errors.append("regression_mode must be either 'linear' or 'quadratic'")

if "dream_subset_threshold" in config:
    try:
        float(config["dream_subset_threshold"])
    except ValueError:
        errors.append("dream_subset_threshold must be a number")

if "completeness_thresholds" in config:
    if not isinstance(config["completeness_thresholds"], list) or not all(
        isinstance(x, (int, float)) for x in config["completeness_thresholds"]
    ):
        errors.append("completeness_thresholds must be a list of numbers")

# === Report results ===
if errors:
    print("❌ Config validation failed:")
    for e in errors:
        print(f" - {e}")
    sys.exit(1)

# print("✅ Config validation passed.")
