######################################################################
# Snakefile (cleaned)
# - Matches updated config.yaml structure:
#   config.filters.active_profile (string)
#   config.filters.profiles.<name>.cci_filters.{ranks,coverage,variance}
#   config.filters.profiles.<name>.dream_subset.{min_donor_frac,min_cci_frac,min_donors,min_ccis}
# - Adds true "nofilter" behavior via profile thresholds
# - Removes legacy active_profiles list logic
# - Centralizes path building + suffix/tagging
######################################################################

shell.executable("/bin/bash")

import os
import pandas as pd
from pathlib import Path

PIPELINE_ROOT = config.get("pipeline_root", "")
RUN_DIR = config.get("run_dir", os.getcwd())
CONFIG_PATH = config.get("config_path", "")

RUN_LIANA_SINGLE      = workflow.source_path("workflow/scripts/run_liana_single.py")
AGGREGATE_PARQUETS    = workflow.source_path("workflow/scripts/aggregate_parquets.py")
FILTER_LIANA_SCORES   = workflow.source_path("workflow/scripts/filter_liana_scores.py")
SUMMARIZE_METRICS_PY  = workflow.source_path("workflow/scripts/summarize_metrics.py")
PLOT_METRICS_PY       = workflow.source_path("workflow/scripts/plot_metrics.py")
RUN_DREAM_R           = workflow.source_path("workflow/scripts/run_dream.R")
WRITE_DREAM_MANIFEST  = workflow.source_path("workflow/scripts/write_dream_manifest.py")
DREAM_META_R          = workflow.source_path("workflow/scripts/dream_meta.R")
QC_DREAM_META_PY      = workflow.source_path("workflow/scripts/qc_dream_meta.py")

# ------------------------------------------------------------
# Helpers
# ------------------------------------------------------------
def die(msg):
    raise ValueError(msg)

def get_active_profile(cfg):
    filters = cfg.get("filters", {})
    active = filters.get("active_profile", None)
    profiles = filters.get("profiles", {})
    if active is None:
        die("Missing config.filters.active_profile")
    if active not in profiles:
        die(f"Active profile '{active}' not found in config.filters.profiles. "
            f"Available: {list(profiles.keys())}")
    return active, profiles[active]

def as_float_or_none(x, name):
    if x is None:
        return None
    try:
        return float(x)
    except Exception:
        raise ValueError(f"{name} must be a number or null, got: {x!r}")

def ensure_dir(path):
    d = os.path.dirname(path)
    if d:
        os.makedirs(d, exist_ok=True)

def fmt_float(x):
    return f"{float(x):.2f}"

def resolve_run_path(path):
    if path is None:
        return None
    return path if os.path.isabs(path) else os.path.normpath(os.path.join(RUN_DIR, path))
# ------------------------------------------------------------
# Read config
# ------------------------------------------------------------
ACTIVE_PROFILE_NAME, PROFILE = get_active_profile(config)

PROFILE_LABEL = PROFILE.get("label", ACTIVE_PROFILE_NAME)
ENGINE = PROFILE.get("engine", "pyarrow")

CCI_FILTERS = PROFILE.get("cci_filters", {})
RANKS = CCI_FILTERS.get("ranks", {})
COVER = CCI_FILTERS.get("coverage", {})
VARI  = CCI_FILTERS.get("variance", {})

# Rank thresholds (None means disabled)
MAX_MAG  = as_float_or_none(RANKS.get("magnitude_rank", 1.0), "magnitude_rank")
MAX_SPEC = as_float_or_none(RANKS.get("specificity_rank", None), "specificity_rank")

# Coverage thresholds (None means disabled)
MIN_DONORS_FILT   = COVER.get("min_donors", None)
MIN_PROP_FILT     = COVER.get("min_prop", None)
TOTAL_DONORS_FILT = COVER.get("total_donors", None)

# Variance threshold
MIN_CCI_VAR = float(VARI.get("min_cci_var", 0.0))

# Dream subset thresholds (profile-controlled)
DREAM_SUBSET = PROFILE.get("dream_subset", {})
MIN_DONOR_FRAC = float(DREAM_SUBSET.get("min_donor_frac", 0.0))
MIN_CCI_FRAC   = float(DREAM_SUBSET.get("min_cci_frac",   0.0))
MIN_DONORS     = int(DREAM_SUBSET.get("min_donors", 0))
MIN_CCIS       = int(DREAM_SUBSET.get("min_ccis",   0))

# Pipeline config
SAMPLE_LABEL    = config["sample_label"]
CELL_LABEL      = config["cell_label"]
DATA_DIR        = config["data_dir"]
RESULTS_DIR     = config["results_dir"]
H5AD_FILE       = config["h5ad_file"]
DONOR_H5AD_DIR  = config["donor_h5ad_dir"]
DONOR_FILE      = config["donor_file"]

SCORE_COLUMN    = config.get("score_column", "lr_means")
FORCE_LOG1P     = config.get("force_log1p", False)
USE_SPLIT_H5AD  = config.get("use_split_h5ad", False)

LIANA_MEM_MB_SPLIT = 20000
LIANA_MEM_MB_FULL  = 50000

METADATA_FILE    = config["metadata_file"]
CONTRASTS        = config["contrasts"]
CONTRAST_PAIRS   = config.get("contrast_pairs", [])
REGRESSION_MODE  = config.get("regression_mode", "linear")
CONTRAST_MAP     = config.get("contrast_map", "data/metadata/contrast_map_nodup.csv")

CONFIG_PATH = "config.yaml"

# Optional subgroup label (kept)
SUBGROUP_LABEL = config.get("subgroup_label", "default_subgroup")

# Build stages
_BUILD = config.get("build", {})
STAGES = _BUILD.get("stages", ["pivot"])

print("------------------------------------------------------------")
print(f"Active profile: {ACTIVE_PROFILE_NAME}")
print(f"Profile label:  {PROFILE_LABEL}")
print(f"CCI ranks:      mag<={MAX_MAG}, spec<={MAX_SPEC}")
print(f"CCI coverage:   min_donors={MIN_DONORS_FILT}, min_prop={MIN_PROP_FILT}, total_donors={TOTAL_DONORS_FILT}")
print(f"CCI variance:   min_cci_var={MIN_CCI_VAR}")
print(f"DREAM subset:   min_donor_frac={MIN_DONOR_FRAC}, min_cci_frac={MIN_CCI_FRAC}, min_donors={MIN_DONORS}, min_ccis={MIN_CCIS}")
print("------------------------------------------------------------")

# ------------------------------------------------------------
# Donor list
# ------------------------------------------------------------
donors_df = pd.read_csv(DONOR_FILE)
if SAMPLE_LABEL not in donors_df.columns:
    die(f"donor_file missing column '{SAMPLE_LABEL}' (sample_label). Columns: {list(donors_df.columns)}")

DONORS = donors_df[SAMPLE_LABEL].dropna().astype(str).tolist()

if USE_SPLIT_H5AD:
    donor_h5ad_paths = [os.path.join(DONOR_H5AD_DIR, f"{d}.h5ad") for d in DONORS]
    filtered = [(d, p) for d, p in zip(DONORS, donor_h5ad_paths) if os.path.isfile(p)]
    if len(filtered) < len(DONORS):
        missing = [d for d, p in zip(DONORS, donor_h5ad_paths) if not os.path.isfile(p)]
        print(f"WARNING: Skipping {len(missing)} donors with missing h5ad files: {missing[:10]}{'...' if len(missing)>10 else ''}")
    DONORS = [d for d, p in filtered]

print(f"Loaded {len(DONORS)} donors from {DONOR_FILE} (h5ad splitting: {USE_SPLIT_H5AD})")

def donor_h5ad_input(wildcards):
    if USE_SPLIT_H5AD:
        return os.path.join(DONOR_H5AD_DIR, f"{wildcards.donor}.h5ad")
    return os.path.join(DATA_DIR, H5AD_FILE)

# ------------------------------------------------------------
# Paths (score-matrix root)
# ------------------------------------------------------------
OUTPUT_DIR      = os.path.join(RESULTS_DIR, SAMPLE_LABEL, CELL_LABEL, SCORE_COLUMN)
PER_DONOR_DIR   = os.path.join(OUTPUT_DIR, "liana_per_donor")
MERGED_DIR      = os.path.join(OUTPUT_DIR, "liana_merged")
PIVOT_DIR       = os.path.join(OUTPUT_DIR, "liana_pivot")
METRICS_DIR     = os.path.join(OUTPUT_DIR, "metrics")

AGGREGATED_PATH_OVERRIDE = config.get("aggregated_path")
AGGREGATED_PATH_DEFAULT  = os.path.join(MERGED_DIR, "liana_aggregated.parquet")
AGGREGATED_PATH          = AGGREGATED_PATH_OVERRIDE or AGGREGATED_PATH_DEFAULT
AGGREGATED_IS_EXTERNAL   = AGGREGATED_PATH_OVERRIDE is not None
# ------------------------------------------------------------
# Provenance tag for filtered pivot output
# - Works for nofilter (still records that you used it)
# ------------------------------------------------------------
tag_mag = f"mag{fmt_float(MAX_MAG)}" if MAX_MAG is not None else "magNA"
tag_spec = f"_spec{fmt_float(MAX_SPEC)}" if MAX_SPEC is not None else ""
tag_cov = (
    f"_covmd{MIN_DONORS_FILT}"
    if MIN_DONORS_FILT is not None
    else (f"_covmp{MIN_PROP_FILT}" if MIN_PROP_FILT is not None else "_covNONE")
)
tag_var = f"_var{fmt_float(MIN_CCI_VAR)}"

FILTER_TAG = f"{PROFILE_LABEL}_{tag_mag}{tag_spec}{tag_cov}{tag_var}"
FILTER_FILENAME = f"liana_filtered_{FILTER_TAG}.parquet"

PIVOT_DEFAULT = os.path.join(PIVOT_DIR, FILTER_FILENAME.replace(".parquet", "_pivot.parquet"))
DREAM_PIVOT_PATH = config.get("pivoted_path") or PIVOT_DEFAULT

_pivot_base = os.path.splitext(os.path.basename(DREAM_PIVOT_PATH))[0]
FILTER_SUMMARY_PATH = os.path.join(os.path.dirname(DREAM_PIVOT_PATH), f"{_pivot_base}_summary.json")

# Metrics outputs
SUMMARY_METRICS_PATH = os.path.join(METRICS_DIR, "liana_metrics_summary.csv")
STATUS_METRICS_PATH  = os.path.join(METRICS_DIR, "liana_metrics_status.csv")
BARPLOT_PATH         = os.path.join(METRICS_DIR, "liana_cci_barplot.png")
HEATMAP_PATH         = os.path.join(METRICS_DIR, "liana_donor_metrics_heatmap.png")

# ------------------------------------------------------------
# DREAM output structure
# - Derive dream label unless user overrides
# ------------------------------------------------------------
DREAM_LABEL = config.get("dream_label") or PROFILE_LABEL
DREAM_ROOT_DIR = os.path.join(OUTPUT_DIR, "dream")
DREAM_DIR = os.path.join(DREAM_ROOT_DIR, DREAM_LABEL, SUBGROUP_LABEL)

DREAM_PER_CONTRAST_DIR = os.path.join(DREAM_DIR, "per_contrast")
META_ANALYSIS_DIR      = os.path.join(DREAM_DIR, "meta")

DREAM_PLOTS_DIR = os.path.join(DREAM_DIR, "dream_plots")
META_PLOTS_DIR  = os.path.join(META_ANALYSIS_DIR, "meta_plots")

# Dream suffix encodes profile label and dream subset thresholds too
def dream_suffix():
    # encode subset thresholds so runs are distinguishable
    ds = f"ddf{MIN_DONOR_FRAC:.2f}_ccf{MIN_CCI_FRAC:.2f}_md{MIN_DONORS}_mc{MIN_CCIS}"
    return f"{REGRESSION_MODE}_{DREAM_LABEL}_{ds}_{SCORE_COLUMN}_{PROFILE_LABEL}"

SUFFIX = dream_suffix()

def dream_paths(contrast):
    base_dir = os.path.join(DREAM_PER_CONTRAST_DIR, contrast)
    return {
        "fit": os.path.join(base_dir, f"dream_{contrast}_{SUFFIX}.rds"),
        "toptable": os.path.join(base_dir, f"dream_{contrast}_{SUFFIX}.parquet"),
        "donor_summary": os.path.join(base_dir, f"dream_{contrast}_{SUFFIX}_donor_summary.csv"),
        "donor_log": os.path.join(base_dir, f"dream_{contrast}_{SUFFIX}_donor_log.txt"),
    }

# Templates for expand
DREAM_OUT_FIT_T = os.path.join(DREAM_PER_CONTRAST_DIR, "{contrast}", f"dream_{{contrast}}_{SUFFIX}.rds")
DREAM_OUT_TAB_T = os.path.join(DREAM_PER_CONTRAST_DIR, "{contrast}", f"dream_{{contrast}}_{SUFFIX}.parquet")
DREAM_OUT_SUM_T = os.path.join(DREAM_PER_CONTRAST_DIR, "{contrast}", f"dream_{{contrast}}_{SUFFIX}_donor_summary.csv")
DREAM_OUT_LOG_T = os.path.join(DREAM_PER_CONTRAST_DIR, "{contrast}", f"dream_{{contrast}}_{SUFFIX}_donor_log.txt")

def dream_targets():
    return (
        expand(DREAM_OUT_FIT_T, contrast=CONTRASTS) +
        expand(DREAM_OUT_TAB_T, contrast=CONTRASTS) +
        expand(DREAM_OUT_SUM_T, contrast=CONTRASTS) +
        expand(DREAM_OUT_LOG_T, contrast=CONTRASTS)
    )

# Meta outputs
META_OUT_T = os.path.join(META_ANALYSIS_DIR, f"meta_{{c1}}_{{c2}}_{SUFFIX}.parquet")

def meta_targets():
    if not CONTRAST_PAIRS:
        return []
    return expand(
        META_OUT_T,
        zip,
        c1=[c1 for c1, _ in CONTRAST_PAIRS],
        c2=[c2 for _,  c2 in CONTRAST_PAIRS],
    )

QC_DREAM_MERGED_PATH = os.path.join(DREAM_DIR, f"dream_qc_merged_{SUFFIX}.parquet")
QC_META_MERGED_PATH  = os.path.join(META_ANALYSIS_DIR, f"meta_qc_merged_{SUFFIX}.parquet")

DREAM_MANIFEST = os.path.join(DREAM_DIR, f"dream_manifest_{SUFFIX}.csv")

# ------------------------------------------------------------
# Stages -> targets
# ------------------------------------------------------------
STAGE_TARGETS = {
    "aggregate": [AGGREGATED_PATH],
    "metrics":   [BARPLOT_PATH, HEATMAP_PATH],
    "pivot":     [DREAM_PIVOT_PATH, FILTER_SUMMARY_PATH],
    "dream":     dream_targets(),
    "manifest":  [DREAM_MANIFEST],
    "meta":      meta_targets(),
    "qc_dream":  [QC_DREAM_MERGED_PATH],
    "qc_meta":   [QC_META_MERGED_PATH],
}

ALL_TARGETS = []
for s in STAGES:
    if s not in STAGE_TARGETS:
        print(f"WARNING: Unknown stage '{s}'. Valid: {list(STAGE_TARGETS)}")
        continue
    ALL_TARGETS += STAGE_TARGETS[s]

rule all:
    input: ALL_TARGETS

# ------------------------------------------------------------
# Rules
# ------------------------------------------------------------
rule run_liana_donor:
    input:
        h5ad=donor_h5ad_input
    output:
        result=os.path.join(PER_DONOR_DIR, "{donor}/{donor}.parquet"),
        metrics=os.path.join(PER_DONOR_DIR, "{donor}/{donor}.metrics.csv"),
    params:
        sample_label=SAMPLE_LABEL,
        cell_label=CELL_LABEL,
        log_flag="--force_log1p" if FORCE_LOG1P else "",
        script=RUN_LIANA_SINGLE
    log:
        run=os.path.join(PER_DONOR_DIR, "{donor}/{donor}.runlog.txt")
    threads: 1
    resources:
        mem_mb=LIANA_MEM_MB_SPLIT if USE_SPLIT_H5AD else LIANA_MEM_MB_FULL
    message:
        "Scheduling LIANA run for donor {wildcards.donor}"
    shell:
        r"""
        mkdir -p $(dirname {output.result})
        export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
        export HDF5_USE_FILE_LOCKING=FALSE
        python {params.script} \
            --data_path {input.h5ad} \
            --donor {wildcards.donor} \
            --sample_label {params.sample_label} \
            --cell_label {params.cell_label} \
            --output_path {output.result} \
            {params.log_flag} > {log.run} 2>&1
        """

if not AGGREGATED_IS_EXTERNAL:
    rule aggregate_parquets:
        input:
            expand(os.path.join(PER_DONOR_DIR, "{donor}/{donor}.parquet"), donor=DONORS)
        output:
            AGGREGATED_PATH
        params:
            input_dir=PER_DONOR_DIR,
            output_file=AGGREGATED_PATH,
            script=AGGREGATE_PARQUETS
        shell:
            r"""
            python {params.script} \
                --input_dir {params.input_dir} \
                --output_path {params.output_file}
            """

rule filter_aggregated_scores:
    """
    Filter aggregated LIANA parquet by rank thresholds, donor coverage, and variance;
    then pivot to CCI×donor matrix for dream regression.
    """
    input:
        agg=AGGREGATED_PATH
    output:
        filtered=DREAM_PIVOT_PATH,
        summary=FILTER_SUMMARY_PATH
    params:
        col_cci="cci",
        col_donor="donor",
        col_mag_rank="magnitude_rank",
        col_spec_rank="specificity_rank",
        col_score=SCORE_COLUMN,
        max_mag_rank=MAX_MAG,
        max_spec_rank=MAX_SPEC,
        min_donors=MIN_DONORS_FILT,
        min_prop=MIN_PROP_FILT,
        total_donors=TOTAL_DONORS_FILT,
        min_cci_var=MIN_CCI_VAR,
        engine=ENGINE,
        script=FILTER_LIANA_SCORES
    run:
        opt_args = []

        # ranks (optional)
        if params.max_mag_rank is not None:
            opt_args.append(f"--max-mag-rank {params.max_mag_rank}")
        if params.max_spec_rank is not None:
            opt_args.append(f"--max-spec-rank {params.max_spec_rank}")

        # donor coverage (optional)
        if params.min_donors is not None:
            opt_args.append(f"--min-donors {params.min_donors}")
        if params.min_prop is not None:
            opt_args.append(f"--min-prop {params.min_prop}")
        if params.total_donors is not None:
            opt_args.append(f"--total-donors {params.total_donors}")

        # summary
        if output.summary is not None:
            opt_args.append(f"--write-summary {output.summary}")

        opt_args_str = " ".join(opt_args)

        shell(rf"""
            mkdir -p $(dirname {output.filtered})
            python {params.script} \
                --input {input.agg} \
                --output {output.filtered} \
                --col-cci {params.col_cci} \
                --col-donor {params.col_donor} \
                --col-mag-rank {params.col_mag_rank} \
                --col-spec-rank {params.col_spec_rank} \
                --col-lr-means {params.col_score} \
                --min-cci-var {params.min_cci_var} \
                --engine {params.engine} \
                {opt_args_str}
        """)

rule summarize_metrics:
    input:
        expand(os.path.join(PER_DONOR_DIR, "{donor}/{donor}.metrics.csv"), donor=DONORS)
    output:
        SUMMARY_METRICS_PATH
    shell:
        r"""
        cat {input} | grep -v '^donor' | cat <(head -n 1 {input[0]}) - > {output}
        """

rule summarize_status:
    input:
        summary=SUMMARY_METRICS_PATH
    output:
        status=STATUS_METRICS_PATH
    params:
        metrics_dir=PER_DONOR_DIR,
        script=SUMMARIZE_METRICS_PY
    shell:
        r"""
        python {params.script} {output.status} {params.metrics_dir}
        """

rule plot_metrics:
    input:
        summary=SUMMARY_METRICS_PATH,
        status=STATUS_METRICS_PATH
    output:
        barplot=BARPLOT_PATH,
        heatmap=HEATMAP_PATH
    params:
        script=PLOT_METRICS_PY
    shell:
        r"""
        python {params.script} {input.summary} {output.barplot} {output.heatmap}
        """

rule run_dream:
    input:
        pivot=DREAM_PIVOT_PATH,
        metadata=METADATA_FILE
    output:
        fit=os.path.join(DREAM_PER_CONTRAST_DIR, "{contrast}", f"dream_{{contrast}}_{SUFFIX}.rds"),
        toptable=os.path.join(DREAM_PER_CONTRAST_DIR, "{contrast}", f"dream_{{contrast}}_{SUFFIX}.parquet"),
        donor_summary=os.path.join(DREAM_PER_CONTRAST_DIR, "{contrast}", f"dream_{{contrast}}_{SUFFIX}_donor_summary.csv"),
        donor_log=os.path.join(DREAM_PER_CONTRAST_DIR, "{contrast}", f"dream_{{contrast}}_{SUFFIX}_donor_log.txt"),
    params:
        outdir=lambda w: os.path.join(DREAM_PER_CONTRAST_DIR, w.contrast),
        regression_mode=REGRESSION_MODE,
        min_donor_frac=MIN_DONOR_FRAC,
        min_cci_frac=MIN_CCI_FRAC,
        min_donors=MIN_DONORS,
        min_ccis=MIN_CCIS,
        label=DREAM_LABEL,
        config_file=CONFIG_PATH,
        script=RUN_DREAM_R
    threads: 8
    shell:
        r"""
        mkdir -p {params.outdir}
        Rscript {params.script} \
          --pivot {input.pivot} \
          --metadata {input.metadata} \
          --contrast {wildcards.contrast} \
          --outdir {params.outdir} \
          --cores {threads} \
          --regression_mode {params.regression_mode} \
          --score_column {SCORE_COLUMN} \
          --donor_col {SAMPLE_LABEL} \
          --min_donor_frac {params.min_donor_frac} \
          --min_cci_frac {params.min_cci_frac} \
          --min_donors {params.min_donors} \
          --min_ccis {params.min_ccis} \
          --label "{params.label}" \
          --fit_file "{output.fit}" \
          --toptable_file "{output.toptable}" \
          --donor_summary_file "{output.donor_summary}" \
          --donor_log_file "{output.donor_log}" \
          --config_file "{params.config_file}"
        """

rule dream_manifest:
    input:
        parquet_files=[dream_paths(c)["toptable"] for c in CONTRASTS]
    output:
        DREAM_MANIFEST
    params:
        input_dir=DREAM_DIR,
        script=WRITE_DREAM_MANIFEST
    shell:
        r"""
        python {params.script} \
            --input_dir {params.input_dir} \
            --output {output}
        """

rule run_meta_analysis:
    input:
        toptable1=lambda w: dream_paths(w.c1)["toptable"],
        toptable2=lambda w: dream_paths(w.c2)["toptable"]
    output:
        result=META_OUT_T
    params:
        dream_dir=DREAM_DIR,
        output_dir=META_ANALYSIS_DIR,
        prefix=f"{REGRESSION_MODE}_{DREAM_LABEL}_{SCORE_COLUMN}_{PROFILE_LABEL}",
        per_contrast_dir=DREAM_PER_CONTRAST_DIR,
        method=config.get("meta_method", "FE"),
        overwrite_flag="--overwrite" if config.get("meta_overwrite", True) else "",
        verbose_flag="--verbose" if config.get("meta_verbose", True) else "",
        script=DREAM_META_R
    shell:
        r"""
        mkdir -p {params.output_dir}
        Rscript {params.script} \
          --toptable1 "{input.toptable1}" \
          --toptable2 "{input.toptable2}" \
          --output "{output.result}" \
          --dream_dir "{params.dream_dir}" \
          --output_dir "{params.output_dir}" \
          --prefix "{params.prefix}" \
          --contrast1 "{wildcards.c1}" \
          --contrast2 "{wildcards.c2}" \
          --per_contrast_dir "{params.per_contrast_dir}" \
          --method "{params.method}" \
          {params.overwrite_flag} \
          {params.verbose_flag}
        """

rule qc_dream:
    input:
        contrast_map=CONTRAST_MAP,
        parquet_files=[dream_paths(c)["toptable"] for c in CONTRASTS]
    output:
        merged=QC_DREAM_MERGED_PATH
    params:
        per_contrast_dir=DREAM_PER_CONTRAST_DIR,
        # IMPORTANT: lambda prevents Snakemake from interpreting {contrast} as a wildcard
        filename_template=lambda wc: f"dream_{{contrast}}_{SUFFIX}.parquet",
        outdir=DREAM_DIR,
        plotdir=DREAM_PLOTS_DIR,
        prefix=lambda wc: f"dream_qc_merged_{SUFFIX}",
        cross_flag=lambda wc: (
            "--crossdisorder-only" if config.get("qc_crossdisorder_only", False) else ""
        ),
        script=QC_DREAM_META_PY
    shell:
        r"""
        mkdir -p {params.outdir}
        mkdir -p {params.plotdir}

        python {params.script} \
          --mode dream \
          --contrast-map {input.contrast_map} \
          --per-contrast-dir {params.per_contrast_dir} \
          --filename-template "{params.filename_template}" \
          --output-dir {params.outdir} \
          --output-prefix {params.prefix} {params.cross_flag}

        mv {params.outdir}/{params.prefix}*.png {params.plotdir}/ 2>/dev/null || true
        """

rule qc_meta:
    input:
        contrast_map=CONTRAST_MAP,
        meta_parquets=meta_targets()
    output:
        merged=QC_META_MERGED_PATH
    params:
        meta_dir=META_ANALYSIS_DIR,
        outdir=META_ANALYSIS_DIR,
        plotdir=META_PLOTS_DIR,
        prefix=f"meta_qc_merged_{SUFFIX}",
        cross_flag="--crossdisorder-only" if config.get("qc_crossdisorder_only", False) else "",
        script=QC_DREAM_META_PY
    shell:
        r"""
        mkdir -p {params.outdir}
        mkdir -p {params.plotdir}

        python {params.script} \
          --mode meta \
          --contrast-map {input.contrast_map} \
          --meta-dir {params.meta_dir} \
          --output-dir {params.outdir} \
          --output-prefix {params.prefix} {params.cross_flag}

        mv {params.outdir}/{params.prefix}*.png {params.plotdir}/ 2>/dev/null || true
        """