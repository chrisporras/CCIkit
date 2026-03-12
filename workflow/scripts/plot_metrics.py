#!/usr/bin/env python3

import sys
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path

# Usage: plot_metrics.py <input_summary_csv> <output_barplot> <output_heatmap>
if len(sys.argv) != 4:
    print("Usage: plot_metrics.py <input_summary_csv> <output_barplot> <output_heatmap>")
    sys.exit(1)

summary_path = Path(sys.argv[1])
barplot_path = Path(sys.argv[2])
heatmap_path = Path(sys.argv[3])

# === Load the summary CSV ===
df = pd.read_csv(summary_path)

# === Barplot: Number of CCIs per Donor ===
plt.figure(figsize=(14, 4))
df_sorted = df.sort_values("n_cci", ascending=False)
sns.barplot(x="donor", y="n_cci", data=df_sorted, palette="viridis")
plt.xticks([], [])  # Hide donor names for clarity
plt.title("Number of CCIs per Donor")
plt.ylabel("# CCIs")
plt.xlabel("Donors")
plt.tight_layout()
plt.savefig(barplot_path)
plt.close()
print(f"✅ Saved barplot to {barplot_path}")

# === Heatmap: Normalized metrics (CCI, runtime, memory) ===
metrics = df[["n_cci", "runtime_sec", "peak_memory_mb"]].copy()
metrics.index = df["donor"]
metrics_norm = (metrics - metrics.min()) / (metrics.max() - metrics.min())

plt.figure(figsize=(10, 10))
sns.heatmap(metrics_norm.T, cmap="YlGnBu", cbar=True, linewidths=0.5)
plt.title("Normalized Metrics per Donor (CCI, Runtime, Memory)")
plt.xlabel("Donors")
plt.ylabel("Metric")
plt.tight_layout()
plt.savefig(heatmap_path)
plt.close()
print(f"✅ Saved heatmap to {heatmap_path}")
