import warnings

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", message="pkg_resources is deprecated")

import scanpy as sc
import os
import argparse
import numpy as np


def save_slice(adata, split_value, split_label, output_dir, min_cells=5):
    out_file = os.path.join(output_dir, f"{split_value}.h5ad")
    if os.path.exists(out_file):
        print(f"Output already exists for {split_value}, skipping.")
        return

    if split_value not in adata.obs[split_label].cat.categories:
        print(f"{split_value} not found in {split_label}. Skipping.")
        return

    mask = adata.obs[split_label] == split_value
    indices = np.where(mask.to_numpy())[0]
    obs = adata.obs.iloc[indices].copy()
    var = adata.var.copy()
    expr_X = adata.X[indices, :]
    adata_sub = sc.AnnData(X=expr_X, obs=obs, var=var)

    if adata_sub.n_obs < min_cells:
        print(f"Skipping {split_value} (fewer than {min_cells} cells)")
        return

    os.makedirs(output_dir, exist_ok=True)
    adata_sub.write_h5ad(out_file)
    print(f"Saved {out_file} ({adata_sub.n_obs} cells x {adata_sub.n_vars} genes)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Split AnnData by donor or channel")
    parser.add_argument("--input", required=True, help="Input h5ad file")
    parser.add_argument("--output_dir", required=True, help="Output directory")
    parser.add_argument(
        "--donor_id", required=True, help="Comma-separated donor IDs (e.g. H977,H123)"
    )
    parser.add_argument(
        "--split_label",
        required=True,
        choices=["SubID", "Channel"],
        help="Column to split on (SubID or Channel)",
    )
    parser.add_argument(
        "--subid_label",
        default="SubID",
        help="obs column with donor IDs (default: SubID)",
    )
    parser.add_argument(
        "--channel_label",
        default="Channel",
        help="obs column with channel labels (default: Channel)",
    )
    parser.add_argument(
        "--min_cells", type=int, default=5, help="Minimum cell threshold"
    )
    args = parser.parse_args()

    adata = sc.read_h5ad(args.input, backed="r")

    donor_ids = [d.strip() for d in args.donor_id.split(",") if d.strip()]

    if args.split_label == args.subid_label:
        for donor_id in donor_ids:
            print(f"Splitting by {args.subid_label} for donor {donor_id}")
            save_slice(
                adata=adata,
                split_value=donor_id,
                split_label=args.subid_label,
                output_dir=args.output_dir,
                min_cells=args.min_cells,
            )
    elif args.split_label == args.channel_label:
        channels = adata.obs[args.channel_label].cat.categories
        for donor_id in donor_ids:
            print(f"Splitting by {args.channel_label} for donor {donor_id}")
            matched_channels = [ch for ch in channels if donor_id in ch]
            if not matched_channels:
                print(f"No channels found containing donor_id substring: {donor_id}")
            for channel in matched_channels:
                save_slice(
                    adata=adata,
                    split_value=channel,
                    split_label=args.channel_label,
                    output_dir=args.output_dir,
                    min_cells=args.min_cells,
                )
    else:
        raise ValueError(f"Unknown split_label: {args.split_label}")
