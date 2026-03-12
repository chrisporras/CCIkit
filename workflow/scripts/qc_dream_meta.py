#!/usr/bin/env python

import argparse
from pathlib import Path
import re

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from upsetplot import UpSet, from_memberships  # pip install upsetplot


# -------------------------
# Common helpers
# -------------------------

def load_contrast_map(path: str) -> pd.DataFrame:
    df = pd.read_csv(path)
    required_cols = [
        "contrast",
        "contrast_name",
        "contrast_group",
        "contrast_class",
        "crossdisorder",
    ]
    missing = [c for c in required_cols if c not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns in contrast map: {missing}")
    return df


def filter_crossdisorder(df: pd.DataFrame) -> pd.DataFrame:
    """
    Keep only rows with crossdisorder == TRUE (handles a few encodings).
    """
    vals_upper = df["crossdisorder"].astype(str).str.upper()
    mask = vals_upper.isin(["TRUE", "T", "1"])
    return df.loc[mask].copy()


def pick_first_present_column(df: pd.DataFrame, candidates):
    """Return first column name found in df from candidates, or None."""
    for c in candidates:
        if c in df.columns:
            return c
    return None


# -------------------------
# DREAM (per-contrast) collection
# -------------------------

def collect_dream_results(
    contrast_map: pd.DataFrame,
    per_contrast_dir: Path,
    filename_template: str,
) -> pd.DataFrame:
    """
    For each contrast in contrast_map, look in:
      {per_contrast_dir}/{contrast}/{filename_template.format(contrast=contrast)}
    and merge all found parquets, adding contrast metadata columns.
    """
    per_contrast_dir = Path(per_contrast_dir)
    dfs = []
    missing_contrasts = []

    for _, row in contrast_map.iterrows():
        contrast_id = str(row["contrast"])
        contrast_dir = per_contrast_dir / contrast_id

        try:
            filename = filename_template.format(contrast=contrast_id)
        except KeyError as e:
            raise ValueError(
                f"filename_template must contain '{{contrast}}'. "
                f"Got: {filename_template}"
            ) from e

        parquet_path = contrast_dir / filename

        if not parquet_path.exists():
            missing_contrasts.append(contrast_id)
            continue

        df = pd.read_parquet(parquet_path)

        # Annotate with contrast info
        df["contrast"] = contrast_id
        df["contrast_name"] = row["contrast_name"]
        df["contrast_group"] = row["contrast_group"]
        df["contrast_class"] = row["contrast_class"]

        dfs.append(df)

    if not dfs:
        raise FileNotFoundError(
            f"No dream parquet files found for any selected contrasts in "
            f"{per_contrast_dir}"
        )

    merged = pd.concat(dfs, ignore_index=True)
    print(
        f"[DREAM] Merged {len(dfs)} contrasts into a single DataFrame "
        f"with {merged.shape[0]} rows and {merged.shape[1]} columns."
    )

    if missing_contrasts:
        print("[DREAM] No parquet found for these selected contrasts:")
        for c in sorted(missing_contrasts):
            print(f"  - {c}")

    return merged


# -------------------------
# META collection
# -------------------------

def parse_meta_contrasts_from_filename(filename: str, contrast_set) -> tuple[str, str] | tuple[None, None]:
    """
    Parse contrast1 and contrast2 from a meta filename using contrast_map['contrast'].

    Example filename:
      meta_c02x_c03x_linear_filter_strict_filtered_0.80_lr_means_filter_strict.parquet

    We:
      - strip '.parquet'
      - split by '_'
      - find tokens that are in contrast_set (e.g., {'c01x', 'c02x', ...})
      - take the first two matches as contrast1 and contrast2
    """
    stem = filename
    if stem.endswith(".parquet"):
        stem = stem[:-8]

    parts = stem.split("_")
    matches = [p for p in parts if p in contrast_set]

    if len(matches) < 2:
        return None, None

    return matches[0], matches[1]


def collect_meta_results(
    contrast_map: pd.DataFrame,
    meta_dir: Path,
    disease_col: str = "contrast_group",
    crossdisorder_only: bool = False,
) -> pd.DataFrame:
    """
    Collect all meta-analysis parquet files from meta_dir and merge into a single DataFrame.

    Expected filenames: meta_*parquet with contrast IDs embedded as tokens
    that match contrast_map['contrast'].

      - contrast1 and contrast2 must appear in contrast_map['contrast']
      - disease label is taken from `disease_col` (e.g. 'contrast_group')
      - we assume both contrasts in a pair have the same disease label

    If crossdisorder_only is True, we only keep meta pairs where BOTH contrasts
    have crossdisorder == TRUE in contrast_map.

    Adds columns:
      - 'contrast'        : "{contrast1}_{contrast2}" (pair id)
      - 'contrast_name'   : disease label (so QC plots group by disease)
      - 'contrast_group'  : disease label (for reference)
      - 'contrast_class'  : 'meta' (tag)
      - 'meta_contrast1'  : contrast1 ID
      - 'meta_contrast2'  : contrast2 ID
    """
    meta_dir = Path(meta_dir)
    files = sorted(meta_dir.glob("meta_*.parquet"))

    if not files:
        raise FileNotFoundError(f"No meta_*.parquet files found in {meta_dir}")

    if disease_col not in contrast_map.columns:
        raise ValueError(f"{disease_col} not found in contrast_map columns.")

    contrast_map = contrast_map.copy()
    contrast_map["contrast"] = contrast_map["contrast"].astype(str)
    contrast_set = set(contrast_map["contrast"])

    # Precompute crossdisorder set for filtering
    crossdisorder_set = set()
    if crossdisorder_only:
        cd = filter_crossdisorder(contrast_map)
        crossdisorder_set = set(cd["contrast"].astype(str))

    dfs = []
    skipped = []

    for path in files:
        c1, c2 = parse_meta_contrasts_from_filename(path.name, contrast_set)

        if c1 is None or c2 is None:
            print(f"[META] Skipping {path.name}: could not parse two valid contrasts from filename.")
            skipped.append(path.name)
            continue

        if crossdisorder_only:
            if (c1 not in crossdisorder_set) or (c2 not in crossdisorder_set):
                print(f"[META] Skipping {path.name}: crossdisorder_only=True and one of {c1}, {c2} is not crossdisorder.")
                skipped.append(path.name)
                continue

        cm1 = contrast_map[contrast_map["contrast"] == c1]
        cm2 = contrast_map[contrast_map["contrast"] == c2]

        if cm1.empty or cm2.empty:
            print(f"[META] Skipping {path.name}: one of contrasts {c1}, {c2} not in contrast_map.")
            skipped.append(path.name)
            continue

        row1 = cm1.iloc[0]
        row2 = cm2.iloc[0]

        disease1 = row1[disease_col]
        disease2 = row2[disease_col]

        if disease1 != disease2:
            print(
                f"[META] WARNING: {path.name} has mismatched diseases "
                f"({c1}: {disease1}, {c2}: {disease2}). Using combined label."
            )
            disease_label = f"{disease1}+{disease2}"
        else:
            disease_label = disease1

        # Read meta parquet
        df = pd.read_parquet(path)

        # Annotate
        df["meta_contrast1"] = c1
        df["meta_contrast2"] = c2
        df["contrast"] = f"{c1}_{c2}"              # meta pair id
        df["contrast_name"] = str(disease_label)   # used by QC plots (disease label)
        df["contrast_group"] = str(disease_label)  # keep for reference
        df["contrast_class"] = "meta"

        dfs.append(df)

    if not dfs:
        raise ValueError("[META] No usable meta files found after filtering/annotation.")

    merged_meta = pd.concat(dfs, ignore_index=True)
    print(
        f"[META] Merged {len(dfs)} meta files into a single DataFrame "
        f"with {merged_meta.shape[0]} rows and {merged_meta.shape[1]} columns."
    )

    if skipped:
        print("[META] Skipped files:")
        for name in skipped:
            print(f"  - {name}")

    return merged_meta


# -------------------------
# Plotting helpers (shared)
# -------------------------

def plot_sig_counts_log(
    merged_df: pd.DataFrame,
    p_col: str,
    out_dir: Path,
    out_prefix: str,
    sig_thresh: float = 0.05,
    label="contrast_name",
    title_suffix="",
):
    """
    Barplot of # FDR-significant CCIs per contrast_name on log scale.
    - Sorted by count (descending).
    - Count labels on top of each bar.
    """
    tmp = merged_df.copy()
    tmp["is_signif"] = tmp[p_col] < sig_thresh

    sig_counts = (
        tmp.groupby(["contrast", label], as_index=False)["is_signif"]
           .sum()
           .rename(columns={"is_signif": "n_signif"})
    )

    # Sort by descending number of significant CCIs
    sig_counts = sig_counts.sort_values("n_signif", ascending=False)

    # Avoid log(0) issues: plot tiny value but label as 0
    sig_counts["plot_n_signif"] = sig_counts["n_signif"].replace(0, 0.1)

    x_labels = sig_counts[label].tolist()
    heights = sig_counts["plot_n_signif"].to_numpy()
    true_counts = sig_counts["n_signif"].to_numpy()

    fig, ax = plt.subplots(figsize=(10, 4))
    x = np.arange(len(x_labels))

    ax.bar(x, heights)
    ax.set_xticks(x)
    ax.set_xticklabels(x_labels, rotation=45, ha="right")
    ax.set_ylabel(f"# CCIs with {p_col} < {sig_thresh} (log scale)")
    ax.set_yscale("log")
    ax.set_title(f"Significant CCI counts per {label} {title_suffix}".strip())

    # Overlay count labels
    for xi, yi, count in zip(x, heights, true_counts):
        ax.text(
            xi,
            yi,
            str(int(count)),
            ha="center",
            va="bottom",
            fontsize=8,
        )

    fig.tight_layout()
    out_path = out_dir / f"{out_prefix}_qc_significant_counts_log.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"Saved: {out_path}")


def plot_effect_size_by_contrast_name(
    merged_df: pd.DataFrame,
    effect_col: str,
    out_dir: Path,
    out_prefix: str,
    title_suffix="",
):
    """
    Boxplot of effect sizes (e.g. logFC) by contrast_name (or disease label).
    """
    if "contrast_name" not in merged_df.columns:
        raise ValueError("'contrast_name' column not found in merged_df.")

    fig, ax = plt.subplots(figsize=(10, 4))
    merged_df.boxplot(column=effect_col, by="contrast_name", grid=False, ax=ax)

    plt.suptitle("")  # remove default pandas suptitle
    ax.set_title(f"{effect_col} by contrast_name {title_suffix}".strip())
    ax.set_ylabel(effect_col)
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right")

    fig.tight_layout()
    out_path = out_dir / f"{out_prefix}_effect_size_by_contrast_name.png"
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"Saved: {out_path}")


def plot_logfc_corr_clustermap(
    merged_df: pd.DataFrame,
    effect_col: str,
    out_dir: Path,
    out_prefix: str,
    cci_col: str = "cci",
    title_suffix="",
):
    """
    Clustered heatmap of Spearman correlation of logFC between contrast_names
    (often diseases), with clustering on both rows and columns.

    - Matrix: contrast_name x contrast_name
    - Values: Spearman correlation of effect_col across shared CCIs.
    - Red: positive correlation, Blue: negative.
    """
    if cci_col not in merged_df.columns:
        cci_col = pick_first_present_column(
            merged_df,
            ["cci", "LR", "interaction", "feature", "rownames"]
        )
        if cci_col is None:
            raise ValueError(
                "No CCI/interaction column found for heatmap "
                "(looked for 'cci', 'LR', 'interaction', 'feature', 'rownames')."
            )

    if "contrast_name" not in merged_df.columns:
        raise ValueError("'contrast_name' column not found in merged_df.")

    # Pivot: rows = CCI, columns = contrast_name, values = mean logFC
    pivot = merged_df.pivot_table(
        index=cci_col,
        columns="contrast_name",
        values=effect_col,
        aggfunc="mean"
    )

    # Spearman correlation between contrast_names
    corr = pivot.corr(method="spearman")

    # Clustered heatmap
    cg = sns.clustermap(
        corr,
        cmap="bwr",      # blue negative, white 0, red positive
        vmin=-1,
        vmax=1,
        center=0,
        linewidths=0.5,
        figsize=(8, 8),
    )

    plt.setp(cg.ax_heatmap.get_xticklabels(), rotation=45, ha="right")
    plt.setp(cg.ax_heatmap.get_yticklabels(), rotation=0)

    cg.fig.suptitle(
        f"Spearman correlation of {effect_col} between contrast_names {title_suffix}".strip(),
        y=1.02
    )

    out_path = out_dir / f"{out_prefix}_logFC_spearman_corr_clustermap.png"
    cg.fig.tight_layout()
    cg.fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(cg.fig)
    print(f"Saved: {out_path}")


def plot_upset_ccis_all_sig(
    merged_df: pd.DataFrame,
    out_dir: Path,
    out_prefix: str,
    fdr_col: str,
    cci_col: str = "cci",
    fdr_threshold: float = 0.05,
    min_subset_size: int = 100,
    title_suffix="",
):
    """
    UpSet plot of overlaps of FDR-significant CCIs across contrast_name.

    - Filters to rows with FDR < fdr_threshold.
    - Uses ALL FDR-significant CCIs (no ranking/top X% filter).
    - Each set corresponds to a contrast_name.
    """
    if cci_col not in merged_df.columns:
        cci_col = pick_first_present_column(
            merged_df,
            ["cci", "LR", "interaction", "feature", "rownames"]
        )
        if cci_col is None:
            raise ValueError(
                "No CCI/interaction column found for UpSet plot."
            )

    if "contrast_name" not in merged_df.columns:
        raise ValueError("'contrast_name' column not found in merged_df.")

    sig_df = merged_df.copy()
    sig_df = sig_df[sig_df[fdr_col] < fdr_threshold]

    if sig_df.empty:
        raise ValueError("No FDR-significant CCIs found for UpSet plot.")

    # Build memberships: which contrast_names each CCI is in
    memberships = (
        sig_df.groupby(cci_col)["contrast_name"]
        .apply(lambda s: sorted(set(s)))
    )

    upset_data = from_memberships(memberships)
    upset_data = upset_data.sort_values(ascending=False)

    if upset_data.empty:
        raise ValueError("No intersections found for UpSet plot.")

    fig = plt.figure(figsize=(16, 12))
    up = UpSet(
        upset_data,
        subset_size="count",
        show_counts=True,
        sort_by="cardinality",
        element_size=24,
        min_subset_size=min_subset_size,
    )
    up.plot(fig=fig)

    plt.suptitle(
        f"Overlaps of FDR-significant CCIs Across contrast_names {title_suffix}\n"
        f"(FDR < {fdr_threshold})".strip(),
        y=0.98,
    )

    # plt.tight_layout()
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{out_prefix}_upset_ccis_all_sig.png"
    plt.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"Saved: {out_path}")


def make_qc_plots(
    merged_df: pd.DataFrame,
    out_dir: Path,
    out_prefix: str,
    fdr_threshold: float = 0.05,
    min_upset_subset_size: int = 100,
    title_suffix="",
    adj_p_col: str = None,
):
    """
    Run all QC plots (shared for dream/meta) using contrast_name for grouping.
    """

    out_dir.mkdir(parents=True, exist_ok=True)

    # Update logic: Use provided col OR pick from candidates
    if adj_p_col and adj_p_col in merged_df.columns:
        p_col = adj_p_col
    else:
        adj_p_candidates = ["adj.P.Val", "adj_p_val", "adj_pvalue", "padj", "FDR"]
        p_col = pick_first_present_column(merged_df, adj_p_candidates)

    effect_candidates = ["logFC", "coef", "estimate", "beta"]
    effect_col = pick_first_present_column(merged_df, effect_candidates)

    if p_col is None:
        print("No adjusted p-value column found; skipping FDR-based plots.")
        return

    # 1) log-scale barplot of significant CCI counts
    plot_sig_counts_log(
        merged_df=merged_df,
        p_col=p_col,
        out_dir=out_dir,
        out_prefix=out_prefix,
        sig_thresh=fdr_threshold,
        label="contrast_name",
        title_suffix=title_suffix,
    )

    if effect_col is None:
        print("No effect size column found; skipping correlation clustermap and effect-size boxplot.")
    else:
        # 2) effect size by contrast_name (boxplot)
        plot_effect_size_by_contrast_name(
            merged_df=merged_df,
            effect_col=effect_col,
            out_dir=out_dir,
            out_prefix=out_prefix,
            title_suffix=title_suffix,
        )

        # 3) clustered correlation heatmap
        try:
            plot_logfc_corr_clustermap(
                merged_df=merged_df,
                effect_col=effect_col,
                out_dir=out_dir,
                out_prefix=out_prefix,
                cci_col="cci",
                title_suffix=title_suffix,
            )
        except ValueError as e:
            print(f"Skipping correlation clustermap: {e}")

    # 4) UpSet plot of overlaps across contrast_name using ALL FDR-significant CCIs
    try:
        plot_upset_ccis_all_sig(
            merged_df=merged_df,
            out_dir=out_dir,
            out_prefix=out_prefix,
            fdr_col=p_col,
            cci_col="cci",
            fdr_threshold=fdr_threshold,
            min_subset_size=min_upset_subset_size,
            title_suffix=title_suffix,
        )
    except ValueError as e:
        print(f"Skipping UpSet plot: {e}")


# -------------------------
# CLI
# -------------------------

def parse_args():
    parser = argparse.ArgumentParser(
        description=(
            "Merge dream or meta CCI results using a contrast map, "
            "and generate QC plots."
        )
    )

    parser.add_argument(
        "--mode",
        choices=["dream", "meta"],
        required=True,
        help="Run QC on per-contrast dream results ('dream') or meta-analysis results ('meta').",
    )

    parser.add_argument(
        "--contrast-map",
        required=True,
        help="Path to contrast_map_nodup.csv",
    )

    # DREAM-specific
    parser.add_argument(
        "--per-contrast-dir",
        help=(
            "[dream mode] Base directory containing per_contrast subdirectories, e.g.\n"
            ".../dream/per_contrast"
        ),
    )
    parser.add_argument(
        "--filename-template",
        help=(
            "[dream mode] Filename template for each contrast's parquet, MUST contain "
            "'{contrast}'. Example:\n"
            "dream_{contrast}_linear_filter_strict_filtered_0.80_lr_means_filter_strict.parquet"
        ),
    )

    # META-specific
    parser.add_argument(
        "--meta-dir",
        help=(
            "[meta mode] Directory containing meta_*.parquet files, e.g.\n"
            ".../dream/meta"
        ),
    )
    parser.add_argument(
        "--disease-col",
        default="contrast_group",
        help=(
            "[meta mode] Column in contrast_map that defines the disease label "
            "for each contrast (default: %(default)s)."
        ),
    )

    # Common outputs / options
    parser.add_argument(
        "--output-dir",
        default=None,
        help=(
            "Directory for merged parquet and QC plots. "
            "Default: per-contrast-dir (dream) or meta-dir (meta)."
        ),
    )

    parser.add_argument(
        "--output-prefix",
        default=None,
        help="Prefix for output files. Default depends on mode.",
    )

    parser.add_argument(
        "--fdr-threshold",
        type=float,
        default=0.05,
        help="FDR threshold for significance in QC plots (default: %(default)s)",
    )

    parser.add_argument(
        "--min-upset-subset-size",
        type=int,
        default=100,
        help=(
            "Minimum subset size for showing intersections in the UpSet plot "
            "(default: %(default)s)"
        ),
    )

    parser.add_argument(
        "--crossdisorder-only",
        action="store_true",
        help=(
            "If set, only include contrasts/pairs where crossdisorder == TRUE "
            "in the contrast_map."
        ),
    )

    return parser.parse_args()


def main():
    args = parse_args()

    contrast_map = load_contrast_map(args.contrast_map)

    if args.mode == "dream":
        # Validate required args
        if args.per_contrast_dir is None or args.filename_template is None:
            raise ValueError("--per-contrast-dir and --filename-template are required in dream mode.")

        per_contrast_dir = Path(args.per_contrast_dir)
        out_dir = Path(args.output_dir) if args.output_dir is not None else per_contrast_dir.parent
        out_prefix = args.output_prefix or "dream_crossdisorder_merged"

        # Select contrasts
        if args.crossdisorder_only:
            selected_map = filter_crossdisorder(contrast_map)
            print(f"[DREAM] crossdisorder_only=True: using {selected_map.shape[0]} crossdisorder contrasts.")
            title_suffix = "(crossdisorder only)"
        else:
            selected_map = contrast_map.copy()
            print(f"[DREAM] Using ALL {selected_map.shape[0]} contrasts from contrast map.")
            title_suffix = ""

        # Collect & merge dream parquet files
        merged = collect_dream_results(
            contrast_map=selected_map,
            per_contrast_dir=per_contrast_dir,
            filename_template=args.filename_template,
        )

    elif args.mode == "meta":
        # Validate required args
        if args.meta_dir is None:
            raise ValueError("--meta-dir is required in meta mode.")

        meta_dir = Path(args.meta_dir)
        out_dir = Path(args.output_dir) if args.output_dir is not None else meta_dir
        out_prefix = args.output_prefix or "dream_meta_merged_by_disease"

        # For meta, we always start from full contrast_map;
        # crossdisorder_only is handled inside collect_meta_results by requiring
        # both contrasts in each pair to be crossdisorder.
        title_suffix = "(meta"
        if args.crossdisorder_only:
            title_suffix += ", crossdisorder only"
        title_suffix += ")"

        merged = collect_meta_results(
            contrast_map=contrast_map,
            meta_dir=meta_dir,
            disease_col=args.disease_col,
            crossdisorder_only=args.crossdisorder_only,
        )

    else:
        raise ValueError(f"Unknown mode: {args.mode}")

    # Save merged parquet
    out_dir.mkdir(parents=True, exist_ok=True)
    merged_parquet_path = out_dir / f"{out_prefix}.parquet"
    merged.to_parquet(merged_parquet_path, index=False)
    print(f"Merged results saved to:\n  {merged_parquet_path}")

    # QC plots
    make_qc_plots(
        merged,
        out_dir=out_dir,
        out_prefix=out_prefix,
        fdr_threshold=args.fdr_threshold,
        min_upset_subset_size=args.min_upset_subset_size,
        title_suffix=title_suffix,
    )


if __name__ == "__main__":
    main()
