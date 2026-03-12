#!/usr/bin/env python3
import argparse
import math
import sys
from typing import Optional

import numpy as np
import pandas as pd


def eprint(*args, **kwargs):
    print(*args, file=sys.stderr, **kwargs)


def parse_args():
    p = argparse.ArgumentParser(
        description="Filter LIANA aggregated parquet by rank thresholds, donor coverage, and CCI variance; output CCI×donor lr_means matrix."
    )
    # I/O
    p.add_argument(
        "--input", required=True, help="Path to LIANA aggregated .parquet file."
    )
    p.add_argument(
        "--output",
        required=True,
        help="Path to write filtered pivot .parquet (CCI×donor).",
    )

    # Column names (override if your file uses different headers)
    p.add_argument(
        "--col-cci",
        default="cci",
        help="Column name for CCI identifier. [default: cci]",
    )
    p.add_argument(
        "--col-donor",
        default="donor",
        help="Column name for donor identifier. [default: donor]",
    )
    p.add_argument(
        "--col-mag-rank",
        default="magnitude_rank",
        help="Column name for magnitude rank. [default: magnitude_rank]",
    )
    p.add_argument(
        "--col-spec-rank",
        default="specificity_rank",
        help="Column name for specificity rank. [default: specificity_rank]",
    )
    p.add_argument(
        "--col-lr-means",
        default="lr_means",
        help="Column name for lr_means values. [default: lr_means]",
    )

    # Rank thresholds
    p.add_argument(
        "--max-mag-rank",
        type=float,
        default=0.05,
        help="Keep rows with magnitude_rank <= this threshold. [default: 0.05]",
    )
    p.add_argument(
        "--max-spec-rank",
        type=float,
        default=None,
        help=(
            "If provided, keep rows with specificity_rank <= this threshold. "
            "If omitted/None, specificity_rank is ignored."
        ),
    )


    # Donor coverage requirements (either absolute or proportion). If both are given, min_donors takes precedence.
    p.add_argument(
        "--min-donors",
        type=int,
        default=10,
        help="Minimum number of donors a CCI must be high-confidence in. Overrides --min-prop.",
    )
    p.add_argument(
        "--min-prop",
        type=float,
        default=0.05,
        help="Minimum proportion of total donors (ceil applied) a CCI must be high-confidence in. [default: 0.05]",
    )
    p.add_argument(
        "--total-donors",
        type=int,
        default=None,
        help="Total donors for --min-prop calculation; if omitted, inferred from input.",
    )

    # Variance filter on pivoted CCI×donor matrix (computed with pandas var, skipna=True)
    p.add_argument(
        "--min-cci-var",
        type=float,
        default=0.01,
        help="Drop CCIs with variance < this value. Set to 0 to keep all. [default: 0.01]",
    )

    # Optional extras
    p.add_argument(
        "--write-summary",
        default=None,
        help="Optional path to write a small .json summary of counts.",
    )
    p.add_argument(
        "--engine",
        default="pyarrow",
        choices=["pyarrow", "fastparquet"],
        help="Parquet engine to use. [default: pyarrow]",
    )

    return p.parse_args()


def compute_min_donor_count(
    df: pd.DataFrame,
    donor_col: str,
    min_donors: Optional[int],
    min_prop: float,
    total_donors: Optional[int],
) -> int:
    if min_donors is not None and min_donors > 0:
        return int(min_donors)

    if total_donors is None:
        total_donors = int(df[donor_col].nunique())
    # ceil to ensure “at least this proportion”
    return int(math.ceil(min_prop * total_donors))


def main():
    args = parse_args()

    needed_cols = [
        args.col_cci,
        args.col_donor,
        args.col_mag_rank,
        args.col_lr_means,
    ]
    if args.max_spec_rank is not None:
        needed_cols.append(args.col_spec_rank)


    eprint(f"Reading: {args.input}")
    try:
        liana = pd.read_parquet(args.input, columns=needed_cols)
    except Exception as ex:
        eprint(f"ERROR: Failed to read parquet or missing columns {needed_cols}: {ex}")
        raise

    # Sanity checks
    for c in needed_cols:
        if c not in liana.columns:
            raise KeyError(f"Required column '{c}' not found in input.")

    eprint(
        f"Loaded {len(liana):,} rows with "
        f"{liana[args.col_donor].nunique():,} donors and "
        f"{liana[args.col_cci].nunique():,} CCIs."
    )

    # Step 1: rank filter (per row = per donor×CCI observation)
    # mag_thr = float(args.max_mag_rank)
    # spec_thr = float(args.max_spec_rank)

    # rank_mask = (liana[args.col_mag_rank] <= mag_thr) & (
    #     liana[args.col_spec_rank] <= spec_thr
    # )
    
    mag_thr = float(args.max_mag_rank)
    spec_thr = args.max_spec_rank  # may be None

    if spec_thr is None:
        # Only magnitude filter
        rank_mask = (liana[args.col_mag_rank] <= mag_thr)
        eprint(f"Rank filter (mag <= {mag_thr}) with NO specificity filter.")
    else:
        rank_mask = (
            (liana[args.col_mag_rank] <= mag_thr) &
            (liana[args.col_spec_rank] <= spec_thr)
        )
        eprint(
            f"Rank filter (mag <= {mag_thr}, spec <= {spec_thr}) "
        )

    rank_filtered = liana.loc[rank_mask].copy()
    eprint(
        f"Rank filter (mag<= {mag_thr}, spec<= {spec_thr}) retained {len(rank_filtered):,} rows "
        f"({rank_filtered[args.col_donor].nunique():,} donors across {rank_filtered[args.col_cci].nunique():,} CCIs)."
    )

    # Step 2: donor coverage per CCI (unique donors that pass the rank filter)
    min_donor_count = compute_min_donor_count(
        df=liana,
        donor_col=args.col_donor,
        min_donors=args.min_donors,
        min_prop=args.min_prop,
        total_donors=args.total_donors,
    )
    eprint(
        f"Threshold: CCI must pass rank filter in at least {min_donor_count} donors."
    )

    donors_per_cci = (
        rank_filtered.groupby(args.col_cci)[args.col_donor]
        .nunique()
        .sort_values(ascending=False)
    )
    valid_ccis = donors_per_cci[donors_per_cci >= min_donor_count].index
    eprint(f"{len(valid_ccis):,} CCIs meet the donor coverage requirement.")

    if len(valid_ccis) == 0:
        eprint(
            "WARNING: No CCIs passed donor coverage. Writing an empty parquet with zero rows."
        )
        # create empty frame with index=CCI and donor columns (none known), still write
        empty = pd.DataFrame(index=pd.Index([], name=args.col_cci))
        empty.to_parquet(args.output, engine=args.engine)
        if args.write_summary:
            pd.Series(
                {
                    "input_rows": len(liana),
                    "rank_filtered_rows": len(rank_filtered),
                    "valid_ccis": 0,
                    "donors_in_input": int(liana[args.col_donor].nunique()),
                    "donors_in_rank_filtered": int(
                        rank_filtered[args.col_donor].nunique()
                    ),
                    "min_donor_count": int(min_donor_count),
                    "written_rows": 0,
                    "written_cols": 0,
                }
            ).to_json(args.write_summary)
        return

    # Step 3: from the ORIGINAL df, extract lr_means for valid CCIs (keep all donors for those CCIs)
    lr_means_df = liana.loc[
        liana[args.col_cci].isin(valid_ccis) & (~liana[args.col_lr_means].isna()),
        [args.col_cci, args.col_donor, args.col_lr_means],
    ]
    eprint(f"Rows with lr_means for valid CCIs: {len(lr_means_df):,}")

    # Step 4: pivot to CCI × donor matrix
    eprint("Pivoting to CCI×donor matrix...")
    dream_input = lr_means_df.pivot_table(
        index=args.col_cci, columns=args.col_donor, values=args.col_lr_means
    )

    # Step 5: variance filter (optional)
    min_var = float(args.min_cci_var)
    if min_var > 0:
        cci_var = dream_input.var(axis=1, skipna=True)
        low_var_ccis = cci_var[cci_var < min_var].index
        eprint(
            f"{len(low_var_ccis):,} CCIs have variance < {min_var}; they will be dropped."
        )
        dream_input = dream_input.drop(index=low_var_ccis)
    else:
        eprint("Variance filtering disabled (min_cci_var <= 0).")

    # Write
    eprint(
        f"Writing matrix with {dream_input.shape[0]:,} CCIs × {dream_input.shape[1]:,} donors to {args.output}"
    )

    dream_input.to_parquet(args.output, engine=args.engine)

    if args.write_summary:
        summary = pd.Series(
            {
                "input_rows": len(liana),
                "rank_filtered_rows": len(rank_filtered),
                "valid_ccis": int(len(valid_ccis)),
                "donors_in_input": int(liana[args.col_donor].nunique()),
                "donors_in_rank_filtered": int(rank_filtered[args.col_donor].nunique()),
                "min_donor_count": int(min_donor_count),
                "written_rows": int(dream_input.shape[0]),
                "written_cols": int(dream_input.shape[1]),
                "min_cci_var": float(min_var),
                "max_mag_rank": float(mag_thr),
                "max_spec_rank": (
                    float(spec_thr) if spec_thr is not None else None
                ),
            }
        )
        summary.to_json(args.write_summary)
        eprint(f"Wrote summary to {args.write_summary}")


if __name__ == "__main__":
    main()

# #!/usr/bin/env python
# import argparse
# import pandas as pd


# def parse_args():
#     p = argparse.ArgumentParser(
#         description="Filter LIANA aggregated parquet by score thresholds"
#     )
#     p.add_argument("--input", required=True, help="Path to aggregated parquet file.")
#     p.add_argument("--output", required=True, help="Path for filtered parquet output.")
#     p.add_argument(
#         "--filter-columns",
#         nargs="+",
#         required=True,
#         help="List of score column names to filter on (e.g. magnitude_rank specificity_rank).",
#     )
#     p.add_argument(
#         "--filter-thresholds",
#         nargs="+",
#         required=True,
#         type=float,
#         help="List of threshold values, in same order as columns (e.g. 0.2 0.2).",
#     )
#     return p.parse_args()


# def main():
#     args = parse_args()
#     if len(args.filter_columns) != len(args.filter_thresholds):
#         raise ValueError("Must provide the same number of columns and thresholds")

#     # Load parquet
#     df = pd.read_parquet(args.input)

#     # Filter sequentially
#     # for col, thr in zip(args.filter_columns, args.filter_thresholds):
#     #     if col not in df.columns:
#     #         raise KeyError(f"Column '{col}' not found in dataframe")
#     #     df = df[df[col] < thr]

#     mag_rank_thresh = 0.05
#     spec_rank_thresh = 0.05

#     # Total number of donors
#     total_donors = 1493

#     # Set proportion threshold (e.g. 1%, 5%, 10%)
#     min_prop = 0.05  # means at least 1% of donors

#     # Convert to absolute number of donors (ceil to be safe)
#     min_donor_count = int(np.ceil(min_prop * total_donors))
#     print(f"Threshold: CCI must be highly ranked in at least {min_donor_count} donors")

#     # Step 1: Select high-confidence CCIs based on rank (across all donors)
#     rank_filtered = liana[
#         (liana["magnitude_rank"] <= mag_rank_thresh)
#         & (liana["specificity_rank"] <= spec_rank_thresh)
#     ]

#     # Step 2: Identify CCIs that are high-confidence in ≥10 donors
#     cci_counts = rank_filtered["cci"].value_counts()
#     valid_ccis = cci_counts[cci_counts >= min_donor_count].index

#     # Step 3: From *original full LIANA df*, extract lr_means for those CCIs
#     lr_means_df = liana[(liana["cci"].isin(valid_ccis)) & (~liana["lr_means"].isna())]

#     # Step 4: Pivot to CCI × donor matrix for dream
#     dream_input = lr_means_df.pivot_table(
#         index="cci", columns="donor", values="lr_means"
#     )

#     low_var_threshold = 0.01  # You can adjust this

#     # pivot = lr_means_df.pivot_table(index="cci", columns="donor", values="lr_means")
#     cci_variance = dream_input.var(axis=1, skipna=True)
#     cci_variance.describe()

#     low_var_ccis = cci_variance[cci_variance < low_var_threshold].index

#     print(f"{len(low_var_ccis)} CCIs have variance < {low_var_threshold}")

#     dream_input_high_var = dream_input[~dream_input.index.isin(low_var_ccis)]

#     # Write out
#     df.to_parquet(args.output)


# if __name__ == "__main__":
#     main()
