#!/usr/bin/env python3

import argparse
import os
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from anndata import AnnData

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", message="pkg_resources is deprecated")


def parse_values(values_arg=None, values_file=None):
    values = []

    if values_arg:
        values.extend([x.strip() for x in values_arg.split(",") if x.strip()])

    if values_file:
        with open(values_file) as f:
            for line in f:
                line = line.strip()
                if line:
                    values.extend([x.strip() for x in line.split(",") if x.strip()])

    values = list(dict.fromkeys(values))
    return values


def sanitize_filename(x):
    return str(x).replace("/", "_").replace(" ", "_")


def save_subset(
    adata,
    split_label,
    split_value,
    output_dir,
    min_cells=5,
    overwrite=False,
    copy_uns=True,
):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    out_file = output_dir / f"{sanitize_filename(split_value)}.h5ad"

    if out_file.exists() and not overwrite:
        print(f"[skip] {split_value}: output exists -> {out_file}")
        return

    obs_col = adata.obs[split_label].astype(str)
    mask = obs_col == str(split_value)
    indices = np.where(mask.to_numpy())[0]

    if len(indices) < min_cells:
        print(f"[skip] {split_value}: only {len(indices)} cells (< {min_cells})")
        return

    print(f"[info] extracting {split_value}: {len(indices)} cells")

    obs = adata.obs.iloc[indices].copy()
    var = adata.var.copy()
    X = adata.X[indices, :]

    adata_sub = AnnData(X=X, obs=obs, var=var)

    if copy_uns:
        try:
            adata_sub.uns = dict(adata.uns)
        except Exception:
            print(f"[warn] could not copy .uns for {split_value}")

    adata_sub.write_h5ad(out_file)
    print(f"[done] wrote {out_file} ({adata_sub.n_obs} cells x {adata_sub.n_vars} genes)")


def main():
    parser = argparse.ArgumentParser(description="Split AnnData into one h5ad per obs value")
    parser.add_argument("--input", required=True, help="Input h5ad file")
    parser.add_argument("--output_dir", required=True, help="Directory for split h5ad files")
    parser.add_argument("--split_label", required=True, help="obs column to split on, e.g. SubID")
    parser.add_argument(
        "--values",
        default=None,
        help="Comma-separated values to extract, e.g. donor1,donor2",
    )
    parser.add_argument(
        "--values_file",
        default=None,
        help="Text file with one or more comma-separated values per line",
    )
    parser.add_argument("--min_cells", type=int, default=5)
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--copy_uns", action="store_true")
    args = parser.parse_args()

    values = parse_values(args.values, args.values_file)
    if not values:
        raise ValueError("No values provided. Use --values or --values_file.")

    if not os.path.exists(args.input):
        raise FileNotFoundError(f"Input h5ad not found: {args.input}")

    print(f"[info] opening {args.input} in backed mode")
    adata = sc.read_h5ad(args.input, backed="r")

    if args.split_label not in adata.obs.columns:
        raise ValueError(
            f"split_label '{args.split_label}' not found in obs columns: {list(adata.obs.columns)}"
        )

    print(f"[info] splitting on obs['{args.split_label}']")
    print(f"[info] requested values: {len(values)}")

    present_values = set(adata.obs[args.split_label].astype(str).unique())
    missing = [v for v in values if str(v) not in present_values]
    if missing:
        print(f"[warn] {len(missing)} values not found; first few: {missing[:10]}")

    for value in values:
        if str(value) not in present_values:
            continue
        save_subset(
            adata=adata,
            split_label=args.split_label,
            split_value=value,
            output_dir=args.output_dir,
            min_cells=args.min_cells,
            overwrite=args.overwrite,
            copy_uns=args.copy_uns,
        )


if __name__ == "__main__":
    main()