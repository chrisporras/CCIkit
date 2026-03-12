#!/usr/bin/env Rscript
# browser()

suppressMessages(library(optparse))
suppressMessages(library(plyr))
suppressMessages(library(tidyverse))
suppressMessages(library(variancePartition))
suppressMessages(library(data.table))
suppressMessages(library(arrow))
suppressMessages(library(BiocParallel))
suppressMessages(library(matrixStats))
suppressMessages(library(yaml))



option_list = list(
  make_option("--pivot", type = "character"),
  make_option("--metadata", type = "character"),
  make_option("--contrast", type = "character"),
  make_option("--outdir", type = "character"),
  make_option("--cores", type = "integer", default = 8),
  make_option("--regression_mode", type = "character", default = "linear"),
  make_option("--threshold", type = "double", default = 0.25),
  make_option("--score_column", type = "character", default = "lr_means"),
  make_option("--donor_col", type = "character", default = "SubID"),

  # Optional, for backward compatibility:
  make_option("--covariates", type = "character", default = NULL),

  make_option("--min_donor_frac", type = "double", default = 0.25),
  make_option("--min_cci_frac", type = "double", default = 0.25),
  make_option("--min_donors", type = "integer", default = 10),
  make_option("--min_ccis", type = "integer", default = 10),
  make_option("--label", type = "character", default = "default_label"),
  make_option("--fit_file",           type = "character", default = NULL),
  make_option("--toptable_file",      type = "character", default = NULL),
  make_option("--donor_summary_file", type = "character", default = NULL),
  make_option("--donor_log_file",     type = "character", default = NULL),

  # New: path to YAML config used by Snakemake
  make_option("--config_file",        type = "character", default = NULL)
)

opt = parse_args(OptionParser(option_list = option_list))


# Inputs
pivot_path <- opt$pivot
metadata_path <- opt$metadata
contrast <- opt$contrast
outdir <- opt$outdir
n_cores <- opt$cores
regression_mode <- tolower(opt$regression_mode)
threshold <- opt$threshold
score_column <- opt$score_column
donor_col <- opt$donor_col
# covariates_input <- unlist(strsplit(opt$covariates, ","))
min_donor_frac = opt$min_donor_frac
min_cci_frac = opt$min_cci_frac
min_donors = opt$min_donors
min_ccis = opt$min_ccis
label = opt$label


contrast_cols <- c(contrast) 

# set up for combining contrasts in dream
if (length(contrast_cols) == 1){
    
    contrast = contrast_cols[1]
    filename <- paste0("dream_", contrast)

} else {
    contrast <- 'contrast'
    filename <- paste0("dream_", paste0(contrast_cols, collapse = "_"))
}

if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
`%||%` <- function(a, b) if (!is.null(a) && length(a) > 0) a else b

# Old (remove/replace):
# mode_suffix <- paste0(label, regression_mode, "_filtered_", threshold, "_", score_column)
# fit_file <- file.path(outdir, paste0(filename, mode_suffix, ".rds"))
# fit_table_file <- file.path(outdir, paste0(filename, mode_suffix, ".parquet"))
# fit_quad_file <- file.path(outdir, paste0(filename, "_quadratic", mode_suffix, ".rds"))
# fit_quad_table_file <- file.path(outdir, paste0(filename, "_quadratic", mode_suffix, ".parquet"))
# donor_log_file <- file.path(outdir, paste0(filename, mode_suffix, "_donor_log.txt"))
# donor_summary_file <- file.path(outdir, paste0(filename, mode_suffix, "_donor_summary.csv"))

# New:
mode_suffix <- paste0(label, regression_mode, "_filtered_", threshold, "_", score_column)

default_fit            <- file.path(outdir, paste0(filename, mode_suffix, ".rds"))
default_toptable       <- file.path(outdir, paste0(filename, mode_suffix, ".parquet"))
default_fit_quad       <- file.path(outdir, paste0(filename, "_quadratic", mode_suffix, ".rds"))
default_toptable_quad  <- file.path(outdir, paste0(filename, "_quadratic", mode_suffix, ".parquet"))
default_donor_log      <- file.path(outdir, paste0(filename, mode_suffix, "_donor_log.txt"))
default_donor_summary  <- file.path(outdir, paste0(filename, mode_suffix, "_donor_summary.csv"))

fit_file          <- if (!is.null(opt$fit_file))           opt$fit_file           else default_fit
fit_table_file    <- if (!is.null(opt$toptable_file))      opt$toptable_file      else default_toptable
fit_quad_file     <- default_fit_quad
fit_quad_table_file <- default_toptable_quad
donor_log_file    <- if (!is.null(opt$donor_log_file))     opt$donor_log_file     else default_donor_log
donor_summary_file<- if (!is.null(opt$donor_summary_file)) opt$donor_summary_file else default_donor_summary


# mode_suffix <- paste0(label, regression_mode, "_filtered_", threshold, "_", score_column)
# fit_file <- file.path(outdir, paste0(filename, mode_suffix, ".rds"))
# fit_table_file <- file.path(outdir, paste0(filename, mode_suffix, ".parquet"))
# fit_quad_file <- file.path(outdir, paste0(filename, "_quadratic", mode_suffix, ".rds"))
# fit_quad_table_file <- file.path(outdir, paste0(filename, "_quadratic", mode_suffix, ".parquet"))
# donor_log_file <- file.path(outdir, paste0(filename, mode_suffix, "_donor_log.txt"))
# donor_summary_file <- file.path(outdir, paste0(filename, mode_suffix, "_donor_summary.csv"))

# Check inputs
if (regression_mode == "linear" && file.exists(fit_table_file)) {
  cat("[SKIP] Linear output already exists for", contrast, "\n")
  quit(save = "no", status = 0)
}
if (regression_mode == "quadratic" && file.exists(fit_quad_table_file)) {
  cat("[SKIP] Quadratic output already exists for", contrast, "\n")
  quit(save = "no", status = 0)
}

# -------------------------------------------------------
# Covariate handling: from config.yaml if provided, else fallback
# -------------------------------------------------------

use_config <- !is.null(opt$config_file) && nzchar(opt$config_file)

if (use_config) {
  cfg <- yaml::read_yaml(opt$config_file)

  covariates_input <- cfg$covariates
  covariate_map    <- cfg$covariate_map  
  
  # NEW: Extract the raw expression string
  subset_expr_str  <- cfg$subset_expression

# ...

  if (is.null(covariates_input) || is.null(covariate_map)) {
    stop("config_file must define both 'covariates' and 'covariate_map'.")
  }

} else {
  # Fallback: old CLI-based behavior using --covariates
  if (is.null(opt$covariates) || !nzchar(opt$covariates)) {
    stop("Need either --config_file or --covariates.")
  }

  covariates_input <- trimws(unlist(strsplit(opt$covariates, ",")))

  # Old-style default map (adapt/extend as needed)
  covariate_map <- list(
    ASAP_team_id   = "(1 | ASAP_team_id)",
    region_level_2 = "(1 | region_level_2)",
    race           = "(1 | race)",
    age_at_collection = "scale(age_at_collection)",
    sex            = "(1 | sex)",
    duration_pmi   = "duration_pmi",
    pct_counts_mt  = "pct_counts_mt",
    pct_counts_rb  = "pct_counts_rb",
    total_counts   = "scale(total_counts)"
  )
}

# Sanity check: covariates exist in the map
missing <- setdiff(covariates_input, names(covariate_map))
if (length(missing) > 0) {
  stop("The following covariates are in 'covariates' but not in 'covariate_map': ",
       paste(missing, collapse = ", "))
}

# Extract RHS terms in the order specified by 'covariates'
covariate_terms <- unname(unlist(covariate_map[covariates_input]))

# Build final dream formula
form_rhs   <- paste(covariate_terms, collapse = " + ")
form_str   <- paste("~", form_rhs, "+ 0")
message("Using dream formula: ", form_str)

FORM_dream <- as.formula(form_str)

# Filter to only those in user input
all_covariates <- covariate_map[covariates_input]

# Warn if any are missing
missing <- setdiff(covariates_input, names(covariate_map))
if (length(missing) > 0) {
  warning("⚠️ The following covariates were not recognized and will be ignored: ", paste(missing, collapse = ", "))
}

filter_meta <- function(metadata_path, covariates, contrast_cols, donor_col, subset_expr_str = NULL) {
  
  # 1. Load full metadata
  # We load everything first so the expression has access to all columns
  tmp <- fread(metadata_path) |> as_tibble()
  
  # 2. Apply Expression Filter (if provided)
  if (!is.null(subset_expr_str) && nzchar(subset_expr_str)) {
    cat("[INFO] Applying donor subset expression:", subset_expr_str, "\n")
    
    n_before <- nrow(tmp)
    
    tryCatch({
      # Parse string into an expression and evaluate within filter()
      expr <- rlang::parse_expr(subset_expr_str)
      tmp <- tmp |> dplyr::filter(!!expr)
      
    }, error = function(e) {
      stop("❌ Failed to evaluate subset_expression: ", subset_expr_str, "\nError: ", e$message)
    })
    
    n_after <- nrow(tmp)
    cat(sprintf("  • Donors kept: %d -> %d\n", n_before, n_after))
    
    if (n_after == 0) stop("❌ Filtering resulted in 0 donors! Check your expression.")
  }

  # 3. Select columns and clean (Original Logic)
  # ... (rest of your function remains exactly the same) ...
  tmp <- tmp |>
    dplyr::select(dplyr::any_of(c(donor_col, contrast_cols, covariates))) |>
    dplyr::mutate(dplyr::across(dplyr::all_of(contrast_cols),
                                ~ na_if(str_trim(as.character(.)), "")))
  
  # ... (handling contrast columns) ...
  if (length(contrast_cols) == 1) {
      cc <- contrast_cols[1]
      meta <- tmp |>
        dplyr::filter(!is.na(.data[[cc]]) & .data[[cc]] != "") |>
        dplyr::mutate(dplyr::across(where(is.character) | where(is.logical), as.factor)) |>
        dplyr::distinct()
  } else {
      meta <- tmp |>
        tidyr::unite("contrast", dplyr::all_of(contrast_cols), sep = " | ", na.rm = TRUE, remove = FALSE) |>
        dplyr::filter(!is.na(contrast) & contrast != "") |>
        dplyr::mutate(dplyr::across(where(is.character) | where(is.logical), as.factor)) |>
        dplyr::distinct()
  }

  meta <- as.data.frame(meta)
  rownames(meta) <- as.character(meta[[donor_col]])
  return(meta)
}

# filter_meta <- function(metadata_path, covariates, contrast_cols, donor_col) {
#   # meta <- fread(metadata_path) %>%
#   #   select(any_of(c(donor_col, contrast, covariates))) %>%
#   #   drop_na(all_of(contrast)) %>%
#   #   filter(.data[[contrast]] != "") %>%
#   #   unique()
#     # Load + preselect


#     tmp <- fread(metadata_path) |>
#       as_tibble() |>
#       dplyr::select(dplyr::any_of(c(donor_col, contrast_cols, covariates))) |>
#       # normalize blanks to NA in contrast cols
#       dplyr::mutate(dplyr::across(dplyr::all_of(contrast_cols),
#                                   ~ na_if(str_trim(as.character(.)), "")))
    
#     if (length(contrast_cols) == 1) {
#       cc <- contrast_cols[1]
#       meta <- tmp |>
#         dplyr::filter(!is.na(.data[[cc]]) & .data[[cc]] != "") |>
#         # factorize non-numeric columns (keep numerics as-is)
#         dplyr::mutate(dplyr::across(where(is.character) | where(is.logical), as.factor)) |>
#         dplyr::distinct()
#     } else {
#       meta <- tmp |>
#         tidyr::unite("contrast", dplyr::all_of(contrast_cols), sep = " | ", na.rm = TRUE, remove = FALSE) |>
#         dplyr::filter(!is.na(contrast) & contrast != "") |>
#         dplyr::mutate(dplyr::across(where(is.character) | where(is.logical), as.factor)) |>
#         dplyr::distinct()
#     }

#   meta <- as.data.frame(meta)
#   rownames(meta) <- as.character(meta[[donor_col]])
#   return(meta)
# }

filter_liana <- function(df_cci, donors, 
                         min_donor_frac = 0.5, 
                         min_cci_frac = 0.5, 
                         min_donors = 10, 
                         min_ccis = 10, 
                         verbose = TRUE) 
{
  df_cci <- as.data.frame(df_cci)
  
  if (!"cci" %in% names(df_cci)) {
    if (!is.null(rownames(df_cci)) && any(nzchar(rownames(df_cci)))) {
      df_cci <- df_cci %>% tibble::rownames_to_column("cci")
    } else {
      stop("❌ 'cci' column not found and no rownames to recover it.")
    }
  }

  rownames(df_cci) <- df_cci$cci
  df_cci <- df_cci[, setdiff(names(df_cci), "cci")]

  # Restrict to donors of interest
  df_cci <- df_cci[, intersect(colnames(df_cci), donors), drop = FALSE]
  if (verbose) cat("✅ Initial matrix: ", nrow(df_cci), " CCIs x ", ncol(df_cci), " donors\n")

  # Remove rows with 0 or undefined variance
    # Select numeric donor columns only
    donor_cols <- intersect(colnames(df_cci), donors)
    donor_mat <- as.matrix(df_cci[, donor_cols])
    
    # Compute row variance safely
    vars <- rowVars(donor_mat, na.rm = TRUE)
    
    # Filter rows in original df
    df_cci <- df_cci[!is.na(vars) & vars > 0, , drop = FALSE]
  if (verbose) cat("🔍 After variance filtering: ", nrow(df_cci), " CCIs\n")

  # Step 1: Filter CCIs by donor coverage
  df_cci <- df_cci[rowSums(!is.na(df_cci)) >= max(min_donors, min_donor_frac * ncol(df_cci)), , drop = FALSE]

  # Step 2: Filter donors by CCI coverage
  df_cci <- df_cci[, colSums(!is.na(df_cci)) >= max(min_ccis, min_cci_frac * nrow(df_cci)), drop = FALSE]

  # Step 3: Re-filter CCIs again (in case some dropped below threshold after donor filtering)
  df_cci <- df_cci[rowSums(!is.na(df_cci)) >= max(min_donors, min_donor_frac * ncol(df_cci)), , drop = FALSE]

  if (verbose) cat("✅ Final filtered matrix: ", nrow(df_cci), " CCIs x ", ncol(df_cci), " donors\n")

  return(df_cci)
}


align_meta <- function(meta, df_cci) {
  donors <- intersect(rownames(meta), colnames(df_cci))
  if (length(donors) == 0) {
    stop("❌ No overlapping donors between metadata and pivot file")
  }
  meta_aligned <- meta[donors, , drop = FALSE]
  df_cci_aligned <- df_cci[, donors, drop = FALSE]
  if (!identical(rownames(meta_aligned), colnames(df_cci_aligned))) {
    stop("❌ Meta rownames and df_cci colnames do not align")
  }
  return(list(meta = meta_aligned, df_cci = df_cci_aligned))
}

# print(all_covariates)

log_donor_status <- function(meta, contrast, control, case, outdir,
                             formula_str = NULL, L = NULL,
                             n_cci_input = NULL, n_cci_tested = NULL,
                             original_donor_total = NA_integer_,
                             original_level_counts = NULL) {

  if (is.ordered(meta[[contrast]]) || (is.factor(meta[[contrast]]) && length(levels(meta[[contrast]])) > 2)) {
    # ---- Ordinal / multi-level ----
    levs <- levels(meta[[contrast]])
    donor_log_lines <- c(
      paste("[INFO] Total CCI before filtering:", n_cci_input),
      paste("[INFO] CCI tested in regression:", n_cci_tested),
      paste("[INFO] Total donors used (design rows):", nrow(meta)),
      paste("[INFO] Total donors in ORIGINAL metadata:", original_donor_total),
      paste("[INFO] Formula used:", formula_str),
      ""
    )

    donor_summary <- data.frame(
      contrast = character(),
      level = character(),
      donors_used = integer(),
      donors_original = integer(),
      score_column = character(),
      threshold = numeric(),
      stringsAsFactors = FALSE
    )

    for (level in levs) {
      level_donors <- rownames(meta[meta[[contrast]] == level, , drop = FALSE])
      used_n <- length(level_donors)
      orig_n <- if (!is.null(original_level_counts) && level %in% names(original_level_counts))
                  as.integer(original_level_counts[[level]]) else 0L

      donor_log_lines <- c(
        donor_log_lines,
        paste0("[INFO] Level: ", level, "  used=", used_n, " / original=", orig_n),
        level_donors,
        ""
      )

      donor_summary <- rbind(
        donor_summary,
        data.frame(
          contrast = contrast,
          level = level,
          donors_used = used_n,
          donors_original = orig_n,
          score_column = score_column,
          threshold = threshold,
          stringsAsFactors = FALSE
        )
      )
    }

    writeLines(donor_log_lines, con = donor_log_file)
    write.csv(donor_summary, donor_summary_file, row.names = FALSE)

  } else {
    # ---- Binary / nominal (2-level) ----
    control_donors <- rownames(meta[meta[[contrast]] == control, , drop = FALSE])
    case_donors    <- rownames(meta[meta[[contrast]] == case,    , drop = FALSE])

    orig_control <- if (!is.null(original_level_counts) && control %in% names(original_level_counts))
                      as.integer(original_level_counts[[control]]) else 0L
    orig_case    <- if (!is.null(original_level_counts) && case %in% names(original_level_counts))
                      as.integer(original_level_counts[[case]]) else 0L

    writeLines(c(
      paste("[INFO] Total CCI before filtering:", n_cci_input),
      paste("[INFO] CCI tested in regression:", n_cci_tested),
      paste("[INFO] Total donors used (design rows):", nrow(meta)),
      paste("[INFO] Total donors in ORIGINAL metadata:", original_donor_total),
      "",
      paste("[INFO] Control group (", control, "): used=", length(control_donors), " / original=", orig_control),
      control_donors,
      "",
      paste("[INFO] Case group (", case, "): used=", length(case_donors), " / original=", orig_case),
      case_donors,
      "",
      paste("[INFO] Formula used:", formula_str),
      "",
      "[INFO] Contrast definition (L matrix):",
      capture.output(print(L))
    ), con = donor_log_file)

    summary_df <- data.frame(
      contrast = contrast,
      score_column = score_column,
      threshold = threshold,
      total_cci_input = n_cci_input,
      total_cci_tested = n_cci_tested,
      donors_used_total = nrow(meta),
      donors_original_total = original_donor_total,
      n_case_used = length(case_donors),
      n_control_used = length(control_donors),
      n_case_original = orig_case,
      n_control_original = orig_control,
      case_group = case,
      control_group = control
    )
    write.csv(summary_df, donor_summary_file, row.names = FALSE)
  }
}

report_model_summary <- function(fit, top, meta, contrast, donor_log_file,
                                 fdr_cutoff = 0.05,
                                 case_label = NULL, control_label = NULL,
                                 original_level_counts = NULL,
                                 original_donor_total = NA_integer_,
                                 coef_name = NULL,
                                 df_cci = NULL,
                                 case_donors = NULL,
                                 control_donors = NULL) {
  design <- fit$design
  covars <- tryCatch(colnames(design), error = function(...) character())
  method <- if (!is.null(fit$method)) paste(capture.output(print(fit$method)), collapse = "\n")
            else paste("Class:", paste(class(fit), collapse = ", "))

  # --- NA diagnostics ---
  coef_mat <- fit$coefficients
  t_mat    <- fit$t %||% matrix(NA_real_, nrow = nrow(coef_mat), ncol = ncol(coef_mat),
                                dimnames = dimnames(coef_mat))

  n_na_any_coef <- sum(rowSums(is.na(coef_mat)) > 0, na.rm = TRUE)

  n_na_sel_coef <- NA_integer_
  n_na_sel_t    <- NA_integer_
  if (!is.null(coef_name) && coef_name %in% colnames(coef_mat)) {
    n_na_sel_coef <- sum(is.na(coef_mat[, coef_name]))
    if (coef_name %in% colnames(t_mat)) {
      n_na_sel_t <- sum(is.na(t_mat[, coef_name]))
    }
  }

  # NA p-values in the *reported* top table
  n_na_p <- sum(is.na(top$P.Value))
  n_sig  <- sum(top$adj.P.Val < fdr_cutoff, na.rm = TRUE)

  # --- header/model info ---
  lines <- c(
    "================ MODEL SUMMARY ================",
    "📋 Model Formula:",
    if (!is.null(fit$formula)) paste(capture.output(print(fit$formula)), collapse = "\n") else "⚠️ Model formula not found in fit object.",
    "",
    "📊 Regression Method:",
    method,
    "",
    sprintf("🧬 Number of CCIs (rows in topTable): %d", nrow(top)),
    sprintf("👤 Number of Donors (rows in design): %d", nrow(design)),
    "🧾 Covariates in Design Matrix:",
    if (length(covars)) paste(covars, collapse = ", ") else "(none)",
    ""
  )

  # --- donor counts ---
  if (!is.null(case_label) && !is.null(control_label)) {
    case_col    <- paste0(contrast, make.names(case_label))
    control_col <- paste0(contrast, make.names(control_label))
    n_case_used    <- if (case_col %in% colnames(design))    sum(design[, case_col] == 1)    else sum(meta[[contrast]] == case_label, na.rm = TRUE)
    n_control_used <- if (control_col %in% colnames(design)) sum(design[, control_col] == 1) else sum(meta[[contrast]] == control_label, na.rm = TRUE)

    n_case_total    <- if (!is.null(original_level_counts) && case_label    %in% names(original_level_counts)) as.integer(original_level_counts[[case_label]])    else NA_integer_
    n_control_total <- if (!is.null(original_level_counts) && control_label %in% names(original_level_counts)) as.integer(original_level_counts[[control_label]]) else NA_integer_

    lines <- c(lines,
      sprintf("📊 Donor Count Comparison for contrast: %s", contrast),
      sprintf("✅ Cases (%s):    %s used / %s total",    case_label,    n_case_used,    n_case_total),
      sprintf("✅ Controls (%s): %s used / %s total", control_label, n_control_used, n_control_total),
      sprintf("📁 Donors in ORIGINAL metadata (all groups): %s", original_donor_total),
      ""
    )
  } else if (is.factor(meta[[contrast]]) && length(levels(meta[[contrast]])) > 2 || is.ordered(meta[[contrast]])) {
    levs <- levels(meta[[contrast]])
    lines <- c(lines,
      sprintf("📊 Donor Count by Level for contrast: %s", contrast),
      sprintf("📁 Donors in ORIGINAL metadata (all groups): %s", original_donor_total)
    )
    for (lv in levs) {
      used_n <- sum(meta[[contrast]] == lv, na.rm = TRUE)
      orig_n <- if (!is.null(original_level_counts) && lv %in% names(original_level_counts)) as.integer(original_level_counts[[lv]]) else NA_integer_
      lines <- c(lines, sprintf("  • %s: %s used / %s total", lv, used_n, orig_n))
    }
    lines <- c(lines, "")
  }

  # --- NA diagnostics block (explains your warning) ---
  lines <- c(lines,
    "🧪 NA diagnostics:",
    sprintf("  • Rows with ANY NA coefficient: %d", n_na_any_coef),
    sprintf("  • Rows with NA p-values in reported table: %d", n_na_p)
  )
  if (!is.null(coef_name)) {
    lines <- c(lines,
      sprintf("  • Rows with NA in selected coefficient '%s': %s", coef_name, ifelse(is.na(n_na_sel_coef), "NA", n_na_sel_coef)),
      sprintf("  • Rows with NA t-stat for '%s': %s", coef_name, ifelse(is.na(n_na_sel_t), "NA", n_na_sel_t))
    )
  }

  # --- optional per-group coverage diagnostics (helps explain partial NA) ---
  if (!is.null(df_cci) && !is.null(case_donors) && !is.null(control_donors)) {
    n_zero_case    <- sum(rowSums(!is.na(df_cci[, case_donors,    drop=FALSE])) == 0)
    n_zero_control <- sum(rowSums(!is.na(df_cci[, control_donors, drop=FALSE])) == 0)
    lines <- c(lines,
      "  • Rows with ZERO observations in group:",
      sprintf("      case=%d, control=%d", n_zero_case, n_zero_control)
    )
  }

  # --- FDR summary ---
  lines <- c(lines,
    sprintf("✅ FDR-significant CCIs (FDR < %g): %d", fdr_cutoff, n_sig),
    sprintf("⚠️ CCIs with NA p-values (possibly failed model): %d", n_na_p),
    "==============================================",
    ""
  )

  cat(paste(lines, collapse = "\n"), "\n")
  cat(paste(lines, collapse = "\n"), file = donor_log_file, append = TRUE)
}



# Main execution
tryCatch({
  cat("[STEP] 🔎 Setting up regression for:", contrast, "\n")
  cat("[STEP] Reading pivot file\n")
  df_cci <- read_parquet(pivot_path)
  n_cci_input <- nrow(df_cci)

  cat("[STEP] Reading metadata\n")

  # ---- ORIGINAL METADATA SNAPSHOT (before any filtering) ----
  raw_meta_dt <- data.table::fread(metadata_path)
  original_donor_total <- data.table::uniqueN(raw_meta_dt[[donor_col]])

  # Build a raw contrast column for totals (match your unite() logic)
  if (length(contrast_cols) == 1) {
    raw_meta_dt[, ..contrast_cols]
    raw_meta_dt[, (contrast) := as.character(get(contrast_cols[1]))]
  } else {
    # coalesce multiple contrast cols into one string with " | " (like in filter_meta)
    sel <- intersect(contrast_cols, names(raw_meta_dt))
    raw_meta_dt[, (contrast) := do.call(
      function(...) {
        # collapse non-NA parts
        apply(cbind(...), 1L, function(v) paste(na.omit(trimws(as.character(v))), collapse = " | "))
      },
      .SD
    ), .SDcols = sel]
  }

  # Normalize blanks → NA for fair counting (just like filter_meta)
  raw_meta_dt[[contrast]] <- dplyr::na_if(stringr::str_trim(as.character(raw_meta_dt[[contrast]])), "")

  # Level totals in the ORIGINAL metadata (vector; NA excluded)
  original_level_counts <- table(na.omit(raw_meta_dt[[contrast]]))

  # Convenience getters for binary logging later; safe if levels absent
  get_orig_count <- function(label) {
    if (is.null(label) || is.na(label) || !nzchar(label)) return(0L)
    nm <- names(original_level_counts)
    if (is.null(nm)) return(0L)
    idx <- which(nm == label)
    if (length(idx)) as.integer(original_level_counts[[idx]]) else 0L
  }


  # In main execution block:
  meta <- filter_meta(metadata_path, covariates_input, contrast_cols, donor_col, subset_expr_str = subset_expr_str)

  cat("[STEP] Filtering CCI matrix\n")
  donors = intersect(rownames(meta), colnames(df_cci))

  df_cci <- filter_liana(df_cci, donors, 
                          min_donor_frac = min_donor_frac, 
                          min_cci_frac = min_cci_frac, 
                          min_donors = min_donors, 
                          min_ccis = min_ccis)

  cat("[STEP] Aligning metadata and CCI\n")
  aligned <- align_meta(meta, df_cci)
  meta <- aligned$meta
  df_cci <- aligned$df_cci
  n_cci_tested <- nrow(df_cci)

  cat("[INFO] meta shape:", paste(dim(meta), collapse = " x "), "\n")
  cat("[INFO] df_cci shape:", paste(dim(df_cci), collapse = " x "), "\n")
  cat("[INFO] CCI filtered out: ", n_cci_input - n_cci_tested, "\n")

# meta[[contrast]] <- droplevels(meta[[contrast]])
# coef_case <- paste0(contrast, make.names(case))
# coef_ctrl <- paste0(contrast, make.names(control))
# contrast_def <- paste0(coef_case, " - ", coef_ctrl)

  present_covs <- intersect(names(all_covariates), colnames(meta))
  covariates <- present_covs[sapply(meta[present_covs], function(x) length(unique(x)) >= 2)]
  used_covariates <- Filter(Negate(is.null), all_covariates[covariates])
  # covariates <- names(all_covariates)[sapply(meta[names(all_covariates)], function(x) length(unique(x)) >= 2)]

  vals <- tolower(unique(meta[[contrast]]))
  is_ordinal <- is.ordered(meta[[contrast]]) || any(grepl("\\d", vals))

  if (all(vals %in% c("control", "mci", "dementia"))) {
  meta[[contrast]] <- tolower(meta[[contrast]])  # normalize case
  meta[[contrast]] <- recode(meta[[contrast]],
    "control" = 0L,
    "mci" = 1L,
    "dementia" = 2L
  )
  meta[[contrast]] <- factor(as.integer(meta[[contrast]]), ordered = TRUE, levels = 0:2)
  levels(meta[[contrast]]) <- c("0", "1", "2")  # optional relabeling

  is_ordinal <- TRUE
  }

  cat("[STEP] Registering parallel backend\n")
  register(SnowParam(n_cores, "SOCK", progressbar = TRUE))
  param <- SnowParam(n_cores, "SOCK", progressbar = TRUE)

  if (!is_ordinal) {
  contrast_vals <- unique(meta[[contrast]])
  control <- grep("ctrl|control|ctr", contrast_vals, ignore.case = TRUE, value = TRUE)[1]
  case <- setdiff(contrast_vals, control)
  case <- case[!grepl("mis|na", case, ignore.case = TRUE)][1]

  if (is.null(control) || is.null(case) || control == "" || case == "" || 
    length(rownames(meta[meta[[contrast]] == control, ])) == 0 || 
    length(rownames(meta[meta[[contrast]] == case, ])) == 0) {
  stop("❌ Cannot define contrast. One or both groups have no samples: ", control, " vs ", case)
  }
  
  coef_case   <- paste0(contrast, make.names(case))
  coef_ctrl   <- paste0(contrast, make.names(control))
  contrast_def <- paste0(coef_case, " - ", coef_ctrl)
  # contrast_def <- paste0(contrast, case, " - ", contrast, control)
  formula_str <- paste("~", contrast, "+", paste(used_covariates, collapse = " + "), "+ 0")
  # formula_str <- paste("~", contrast, "+", paste(used_covariates, collapse = " + "),"")
  form <- as.formula(formula_str)
  L <- makeContrastsDream(form, meta, contrasts = c(dx = contrast_def))
      
  cat("[INFO] Regression formula:\n")
  print(form)
  cat("[INFO] Contrast definition:\n")
  print(contrast_def)
  cat("[INFO] Output path:\n")
  print(fit_table_file)
  # Log donor info in contrast
  # After you compute control/case and before running dream()
  log_donor_status(
    meta, contrast, control, case, outdir,
    formula_str, L, n_cci_input, n_cci_tested,
    original_donor_total = original_donor_total,
    original_level_counts = original_level_counts
  )

    cat("[STEP] Running linear categorical model\n")
    fit <- dream(df_cci, form, meta, L = L, BPPARAM = param)
    fit <- eBayes(fit)
    attr(fit, "threshold") <- threshold
    attr(fit, "score_column") <- score_column
    saveRDS(fit, fit_file)
    if ("dx" %in% colnames(fit$coefficients)) {
      top <- topTable(fit, coef = "dx", number = Inf, sort.by = "logFC")
      top <- as.data.frame(top)
      top$threshold <- threshold
      top$score_column <- score_column
      top$cci <- rownames(top)
      rownames(top) <- NULL
      top <- top[, c("cci", setdiff(names(top), "cci"))]
      write_parquet(top, fit_table_file)
      cat("[DONE] Output saved.\n")
      # cat("\n📊 Summary:\n")
      # cat("🧬 #CCIs in table:", nrow(top), "\n")
      # cat("👤 #Donors (design rows):", nrow(meta), "\n")
      # cat("📁 #Donors in ORIGINAL metadata:", original_donor_total, "\n")
      # ... after write_parquet(top, fit_table_file)
      selected_coef <- "dx"
      case_donors <- rownames(meta[meta[[contrast]] == case, , drop = FALSE])
      control_donors <- rownames(meta[meta[[contrast]] == control, , drop = FALSE])

      report_model_summary(
        fit = fit,
        top = top,
        meta = meta,
        contrast = contrast,
        donor_log_file = donor_log_file,
        fdr_cutoff = 0.05,
        case_label = case,
        control_label = control,
        original_level_counts = original_level_counts,
        original_donor_total = original_donor_total,
        coef_name = selected_coef,
        df_cci = df_cci,
        case_donors = case_donors,
        control_donors = control_donors
      )



    } else {
      stop("❌ Coefficient 'dx' not found in model. Check your contrast definition.")
    }

} else {
  cat("[STEP] Running ordinal model\n")
  library(stringr)
  # After you finalize ordered factor and formula



  if (!is.numeric(meta[[contrast]]) && !is.ordered(meta[[contrast]])) {
    cat("[INFO] Converting ordinal contrast to ordered factor via last digit\n")
    last_digit <- str_extract(meta[[contrast]], "\\d$")
    meta[[contrast]] <- factor(last_digit, ordered = TRUE, levels = sort(unique(last_digit)))
  } else {
    meta[[contrast]] <- factor(meta[[contrast]], ordered = TRUE, levels = sort(unique(meta[[contrast]])))
  }

  formula_str <- paste("~", contrast, "+", paste(used_covariates, collapse = " + "), "+ 1")
  form <- as.formula(formula_str)
  cat("[INFO] Formula:", formula_str, "\n")

  fit <- dream(df_cci, form, meta, BPPARAM = param)
  fit <- eBayes(fit)

  attr(fit, "threshold") <- threshold
  attr(fit, "score_column") <- score_column
  saveRDS(fit, fit_file)

  fit_cols <- colnames(fit$coefficients)
  fit_cols <- fit_cols[grepl(contrast, fit_cols)]
  linear_coef <- fit_cols[grepl(".L", fit_cols)]
  quadratic_coef <- fit_cols[grepl(".Q", fit_cols)]

  # Use ordinal levels as pseudo case/control for logging
  levs <- levels(meta[[contrast]])
  control <- if (length(levs) >= 1) levs[1] else NA
  case <- if (length(levs) >= 2) levs[2] else NA

  # log_donor_status(meta, contrast, control, case, outdir, formula_str, NA, n_cci_input, n_cci_tested)
  log_donor_status(
    meta, contrast, control, case, outdir,
    formula_str, NA, n_cci_input, n_cci_tested,
    original_donor_total = original_donor_total,
    original_level_counts = original_level_counts
  )

  if (regression_mode == "linear") {
    top <- topTable(fit, coef = linear_coef %||% contrast, number = Inf, sort.by = "logFC")
    top <- as.data.frame(top)
    top$threshold <- threshold
    top$score_column <- score_column
    top$cci <- rownames(top)
    rownames(top) <- NULL
    top <- top[, c("cci", setdiff(names(top), "cci"))]
    write_parquet(top, fit_table_file)
    # cat("\n📊 Summary:\n")
    # cat("🧬 #CCIs in table:", nrow(top), "\n")
    # cat("👤 #Donors (design rows):", nrow(meta), "\n")
    # cat("📁 #Donors in ORIGINAL metadata:", original_donor_total, "\n")
    coef_used <- if (length(linear_coef)) linear_coef[1] else contrast
    report_model_summary(
      fit, top, meta, contrast, donor_log_file,
      fdr_cutoff = 0.05,
      case_label = NULL, control_label = NULL,
      original_level_counts = original_level_counts,
      original_donor_total = original_donor_total,
      coef_name = coef_used,
      df_cci = df_cci
    )

  }

  if (regression_mode == "quadratic" && length(quadratic_coef) > 0) {
    top <- topTable(fit, coef = quadratic_coef, number = Inf, sort.by = "logFC")
    top <- as.data.frame(top)
    top$threshold <- threshold
    top$score_column <- score_column
    top$cci <- rownames(top)
    rownames(top) <- NULL
    top <- top[, c("cci", setdiff(names(top), "cci"))]
    write_parquet(top, fit_quad_table_file)
    saveRDS(fit, fit_quad_file)
    coef_used <- quadratic_coef[1]
    report_model_summary(
      fit, top, meta, contrast, donor_log_file,
      fdr_cutoff = 0.05,
      case_label = NULL, control_label = NULL,
      original_level_counts = original_level_counts,
      original_donor_total = original_donor_total,
      coef_name = coef_used,
      df_cci = df_cci
    )
  }
}

  cat("✅ DREAM regression complete for contrast:", contrast, "[", regression_mode, "]\n")

}, error = function(e) {
  cat("❌ ERROR during DREAM run:\n")
  cat(e$message, "\n")
  quit(save = "no", status = 1)
})