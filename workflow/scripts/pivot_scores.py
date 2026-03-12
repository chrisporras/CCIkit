import pandas as pd
import numpy as np
import argparse

parser = argparse.ArgumentParser(
    description="Pivot LIANA score matrix by donor and CCI"
)
parser.add_argument(
    "--input_path", required=True, help="Combined parquet file from all donors"
)
parser.add_argument("--output_path", required=True, help="Path to save pivoted matrix")
parser.add_argument(
    "--score_column", required=True, help="Score column to pivot (e.g. magnitude_rank)"
)

args = parser.parse_args()
df = pd.read_parquet(args.input_path)

# Apply -log10 transform if magnitude_rank is selected
score = args.score_column
if score == "magnitude_rank":
    df[score] = -np.log10(df[score])  # avoid log(0)

pivot = df.pivot_table(index="cci", columns="donor", values=score)
pivot.reset_index().to_parquet(args.output_path, index=False)
