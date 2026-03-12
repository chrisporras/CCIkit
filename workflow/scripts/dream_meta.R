#!/usr/bin/env Rscript

suppressMessages(library(optparse))
suppressMessages(library(arrow))
suppressMessages(library(metafor))
suppressMessages(library(tidyverse))
suppressMessages(library(broom))

# ---------- CLI ----------
option_list <- list(
  make_option("--toptable1", type = "character",
              help = "Path to DREAM toptable for contrast1 (.parquet) [required]"),
  make_option("--toptable2", type = "character",
              help = "Path to DREAM toptable for contrast2 (.parquet) [required]"),
  make_option("--output",    type = "character",
              help = "Output parquet path for meta results (recommended; full path from Snakemake)"),
  # (back-compat / optional)
  make_option("--dream_dir",        type = "character",
              help = "Base DREAM directory (optional, for logging/back-compat)"),
  make_option("--output_dir",       type = "character",
              help = "Directory for meta output (used only if --output not provided)"),
  make_option("--prefix",           type = "character",
              help = "Prefix used in DREAM filenames (optional)"),
  make_option("--contrast1",        type = "character",
              help = "Contrast ID 1 (optional, but needed with --output_dir fallback)"),
  make_option("--contrast2",        type = "character",
              help = "Contrast ID 2 (optional, but needed with --output_dir fallback)"),
  make_option("--per_contrast_dir", type = "character", default = "per_contrast",
              help = "Per-contrast subdir name [default: %default]"),
  make_option("--method",           type = "character", default = "FE",
              help = "Meta-analysis method for metafor::rma [default: %default]"),
  make_option("--overwrite",        action = "store_true", default = FALSE,
              help = "Overwrite existing output file [default: %default]"),
  make_option("--verbose",          action = "store_true", default = TRUE,
              help = "Verbose logging [default: %default]")
)
opt <- parse_args(OptionParser(option_list = option_list))

# ---------- Helpers ----------
msg <- function(...) if (isTRUE(opt$verbose)) cat(..., "\n")
stop_if_missing <- function(path, label) {
  if (!file.exists(path)) stop("Missing ", label, ": ", path, call. = FALSE)
}
fmti <- function(x) formatC(as.integer(x), big.mark = ",", format = "d")

safe_rename <- function(df, new, old) {
  if (old %in% names(df) && !(new %in% names(df))) {
    df <- dplyr::rename(df, !!new := !!rlang::sym(old))
  } else if (old %in% names(df) && new %in% names(df)) {
    df <- dplyr::select(df, -dplyr::all_of(old))
  }
  df
}

# Normalize input p-value column names to P.Value (uppercase like DREAM tables)
normalize_pcols <- function(df) {
  if ("p.value" %in% names(df) && !"P.Value" %in% names(df)) {
    df <- dplyr::rename(df, P.Value = p.value)
  }
  df
}

# ---------- Args & paths ----------
if (is.null(opt$toptable1) || is.null(opt$toptable2)) {
  stop("Both --toptable1 and --toptable2 are required.", call. = FALSE)
}

dream_dir  <- opt$dream_dir
output_dir <- opt$output_dir
prefix     <- opt$prefix
contrast1  <- opt$contrast1
contrast2  <- opt$contrast2
pc_dir     <- opt$per_contrast_dir

dream1 <- opt$toptable1
dream2 <- opt$toptable2

# Resolve output path:
# 1) If --output is provided, use it directly (Snakemake-friendly)
# 2) Otherwise, construct from output_dir + contrast1 + contrast2 (back-compat)
if (!is.null(opt$output) && nchar(opt$output) > 0) {
  output <- opt$output
  out_dirname <- dirname(output)
  if (nzchar(out_dirname) && !dir.exists(out_dirname)) {
    dir.create(out_dirname, recursive = TRUE, showWarnings = FALSE)
  }
} else {
  if (is.null(output_dir) || is.null(contrast1) || is.null(contrast2)) {
    stop("Must supply --output OR all of --output_dir, --contrast1, and --contrast2.", call. = FALSE)
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output <- file.path(output_dir, paste0("meta_", contrast1, "_", contrast2, ".parquet"))
}

msg("== Meta-analysis setup ==")
msg("dream_dir:    ", dream_dir)
msg("output_dir:   ", output_dir)
msg("prefix:       ", prefix)
msg("contrast1:    ", contrast1)
msg("contrast2:    ", contrast2)
msg("method:       ", opt$method)
msg("table1 path:  ", dream1)
msg("table2 path:  ", dream2)
msg("output:       ", output)

stop_if_missing(dream1, "input table 1")
stop_if_missing(dream2, "input table 2")
if (file.exists(output) && !opt$overwrite) {
  stop("Output already exists (use --overwrite to replace): ", output, call. = FALSE)
}

# ---------- Load ----------
dream_table_1 <- read_parquet(dream1)
dream_table_2 <- read_parquet(dream2)

dream_table_1 <- normalize_pcols(dream_table_1)
dream_table_2 <- normalize_pcols(dream_table_2)

# Avoid name clash with base::t() by renaming t -> t_stat in inputs
if ("t" %in% names(dream_table_1)) dream_table_1 <- dplyr::rename(dream_table_1, t_stat = t)
if ("t" %in% names(dream_table_2)) dream_table_2 <- dplyr::rename(dream_table_2, t_stat = t)

required_cols <- c("cci", "logFC", "t_stat")
missing1 <- setdiff(required_cols, names(dream_table_1))
missing2 <- setdiff(required_cols, names(dream_table_2))
if (length(missing1)) stop("Table 1 missing columns: ", paste(missing1, collapse = ", "), call. = FALSE)
if (length(missing2)) stop("Table 2 missing columns: ", paste(missing2, collapse = ", "), call. = FALSE)

msg(sprintf("Loaded table1: %s rows, %s cols", fmti(nrow(dream_table_1)), fmti(ncol(dream_table_1))))
msg(sprintf("Loaded table2: %s rows, %s cols", fmti(nrow(dream_table_2)), fmti(ncol(dream_table_2))))

# ---------- Meta-analysis function (new version) ----------
# meta_analysis <- function(df1, df2, contrast1, contrast2, method = "FE") {
#   # Combine the two tables and keep track of which contrast they came from
#   df <- bind_rows(
#     df1 %>% mutate(study = contrast1),
#     df2 %>% mutate(study = contrast2)
#   )

#   # Basic filtering: remove rows without usable stats
#   df <- df %>%
#     filter(!is.na(logFC), !is.na(t_stat), t_stat != 0)

#   msg(sprintf("After filtering: %s rows remain for meta-analysis", fmti(nrow(df))))

#   meta <- df %>%
#     group_by(cci) %>%
#     do({
#       dat <- .

#       # If only one study for this CCI, rma() can't do meta-analysis.
#       # Return a single NA row but keep the same columns as broom::tidy(rma()).
#       if (nrow(dat) < 2L) {
#         tibble(
#           term      = "intercept",
#           estimate  = NA_real_,
#           std.error = NA_real_,
#           statistic = NA_real_,
#           p.value   = NA_real_,
#           conf.low  = NA_real_,
#           conf.high = NA_real_
#         )
#       } else {
#         # Compute SE from logFC and t_stat
#         dat <- dat %>%
#           mutate(sei = abs(logFC / t_stat))

#         # Use column names + data = dat
#         fit <- rma(yi = logFC, sei = sei, data = dat, method = method)

#         broom::tidy(fit)
#       }
#     }) %>%
#     ungroup()

#   # Normalize names from broom/metafor output
#   if (!"p.value" %in% names(meta) && "pval" %in% names(meta)) {
#     meta <- dplyr::rename(meta, p.value = pval)
#   }
#   if (!"statistic" %in% names(meta)) {
#     if ("zval" %in% names(meta))      meta <- dplyr::rename(meta, statistic = zval)
#     else if ("z" %in% names(meta))    meta <- dplyr::rename(meta, statistic = z)
#   }
#   if ("std.error" %in% names(meta) && !"se" %in% names(meta)) {
#     meta <- dplyr::rename(meta, se = std.error)
#   }

#   # Conform to DREAM-style naming
#   meta <- meta %>%
#     mutate(
#       logFC     = estimate,
#       t         = statistic,
#       P.Value   = p.value,
#       adj.P.Val = p.adjust(p.value, method = "fdr")
#     ) %>%
#     # Drop redundant columns and keep cci up front
#     select(cci, logFC, t, P.Value, adj.P.Val, se,
#            everything(), -estimate, -statistic, -p.value, -term)

#   meta
# }

# meta_analysis <- function(df1, df2, contrast1, contrast2, method = "FE") {
#   # Bind with study labels
#   df <- bind_rows(
#     df1 %>% mutate(study = contrast1),
#     df2 %>% mutate(study = contrast2)
#   )

#   # Basic sanity: ensure columns exist (logFC, t_stat possibly se)
#   if (!"logFC" %in% names(df)) stop("logFC missing")
#   if (!"t_stat" %in% names(df) && !"se" %in% names(df) && !"SE" %in% names(df)) {
#     stop("Need either t_stat or se/SE in inputs to compute study-level precision", call. = FALSE)
#   }

#   # Normalize 'se' column name if present
#   if ("SE" %in% names(df) && !"se" %in% names(df)) df <- dplyr::rename(df, se = SE)

#   # Create a mask for "usable" study estimates per-row:
#   # usable if logFC not NA and (se not NA OR (t_stat not NA and t_stat != 0))
#   df <- df %>%
#     mutate(
#       has_se = !is.na(se),
#       has_t  = !is.na(t_stat) & t_stat != 0,
#       usable = !is.na(logFC) & (has_se | has_t)
#     )

#   # Pre-compute support counts per CCI (how many studies contribute usable data)
#   pre_support <- df %>%
#     group_by(cci) %>%
#     summarise(
#       n_studies_total = n_distinct(study),
#       n_contributing = sum(usable, na.rm = TRUE),
#       n_with_se = sum(has_se, na.rm = TRUE),
#       n_with_t = sum(has_t, na.rm = TRUE)
#     ) %>%
#     ungroup()

#   msg(sprintf("Unique CCIs (union): %s", fmti(nrow(pre_support))))
#   msg(sprintf("CCIs with >=2 contributing studies: %s",
#               fmti(sum(pre_support$n_contributing >= 2))))

#   # Keep only usable rows for fitting (filter rows that have usable estimates)
#   df_usable <- df %>% filter(usable)

#   # For each CCI with >=2 contributing studies, run metafor; otherwise mark as non-estimable
#   # We'll build a results tibble for only estimable ccis, and then left_join back to union
#   estimable_ccis <- pre_support %>% filter(n_contributing >= 2) %>% pull(cci)

#   run_fit_for_cci <- function(cci_val) {
#     dat <- df_usable %>% filter(cci == cci_val)

#     # compute per-row sei preferring provided se
#     dat <- dat %>%
#       mutate(
#         sei = ifelse(!is.na(se), se,
#                      ifelse(!is.na(t_stat) & t_stat != 0, abs(logFC / t_stat), NA_real_))
#       )

#     # safety: drop rows with sei NA or non-finite
#     dat <- dat %>% filter(!is.na(sei) & is.finite(sei) & !is.na(logFC))

#     if (nrow(dat) < 2L) {
#       # shouldn't happen because we filtered by n_contributing >= 2, but guard
#       return(tibble(
#         cci = cci_val,
#         logFC = NA_real_,
#         se = NA_real_,
#         t = NA_real_,
#         P.Value = NA_real_,
#         conf.low = NA_real_,
#         conf.high = NA_real_,
#         n_contributing = nrow(dat)
#       ))
#     }

#     # Run rma; wrap in tryCatch to avoid hard failures
#     fit <- tryCatch({
#       rma(yi = logFC, sei = sei, data = dat, method = method)
#     }, error = function(e) {
#       msg(sprintf("rma error for cci=%s: %s", cci_val, e$message))
#       return(NULL)
#     })

#     if (is.null(fit)) {
#       return(tibble(
#         cci = cci_val,
#         logFC = NA_real_,
#         se = NA_real_,
#         t = NA_real_,
#         P.Value = NA_real_,
#         conf.low = NA_real_,
#         conf.high = NA_real_,
#         n_contributing = nrow(dat)
#       ))
#     }

#     # tidy() result
#     tt <- broom::tidy(fit)

#     # tidy() typically returns estimate, std.error, statistic, p.value, conf.low/high
#     # normalize names and return a single-row tibble
#     estimate <- tt$estimate[1]
#     std_err  <- if ("std.error" %in% names(tt)) tt$std.error[1] else tt$se[1]
#     stat     <- if ("statistic" %in% names(tt)) tt$statistic[1] else if ("zval" %in% names(tt)) tt$zval[1] else NA_real_
#     pval     <- if ("p.value" %in% names(tt)) tt$p.value[1] else if ("pval" %in% names(tt)) tt$pval[1] else NA_real_
#     clo      <- if ("conf.low" %in% names(tt)) tt$conf.low[1] else NA_real_
#     chi      <- if ("conf.high" %in% names(tt)) tt$conf.high[1] else NA_real_

#     tibble(
#       cci = cci_val,
#       logFC = estimate,
#       se = std_err,
#       t = stat,
#       P.Value = pval,
#       conf.low = clo,
#       conf.high = chi,
#       n_contributing = nrow(dat)
#     )
#   }

#   # run fits (vectorized over estimable_ccis)
#   if (length(estimable_ccis) > 0) {
#     meta_estimable_list <- lapply(estimable_ccis, run_fit_for_cci)
#     meta_estimable <- bind_rows(meta_estimable_list)
#   } else {
#     meta_estimable <- tibble(
#       cci = character(0),
#       logFC = numeric(0),
#       se = numeric(0),
#       t = numeric(0),
#       P.Value = numeric(0),
#       conf.low = numeric(0),
#       conf.high = numeric(0),
#       n_contributing = integer(0)
#     )
#   }

#   # Now build final meta table: left join pre_support (union) with meta_estimable
#   meta_full <- pre_support %>%
#     left_join(meta_estimable, by = "cci") %>%
#     mutate(
#       meta_estimable = !is.na(P.Value),
#       # adjust p-values only for estimable rows
#       adj.P.Val = NA_real_
#     )

#   if (any(meta_full$meta_estimable)) {
#     mask <- meta_full$meta_estimable
#     qvals <- p.adjust(meta_full$P.Value[mask], method = "fdr")
#     meta_full$adj.P.Val[mask] <- qvals
#   }

#   # reorder / select columns similar to your original function
#   meta_full <- meta_full %>%
#     select(cci, logFC, t, P.Value, adj.P.Val, se, conf.low, conf.high,
#            n_studies_total, n_contributing, n_with_se, n_with_t, meta_estimable, everything())

#   meta_full
# }
meta_analysis <- function(df1, df2, contrast1, contrast2, method = "FE") {
  # Combine the two tables and keep track of which contrast they came from
  df <- bind_rows(
    df1 %>% mutate(study = contrast1),
    df2 %>% mutate(study = contrast2)
  )

  # Basic filtering: keep rows with usable stats
  df <- df %>%
    filter(!is.na(logFC), !is.na(t_stat), t_stat != 0)

  # Keep only CCIs that are present in BOTH studies
  support <- df %>%
    group_by(cci) %>%
    summarise(
      n_studies = n_distinct(study),
      .groups = "drop"
    )

  keep_ccis <- support$cci[support$n_studies >= 2]

  df <- df %>% filter(cci %in% keep_ccis)

  msg(sprintf("Unique CCIs in union: %s", fmti(nrow(support))))
  msg(sprintf("CCIs with >=2 studies (intersection): %s", fmti(length(keep_ccis))))
  msg(sprintf("Rows kept for meta-analysis: %s", fmti(nrow(df))))

  # If nothing to meta-analyze, return empty tibble with expected columns
  if (nrow(df) == 0L) {
    return(tibble(
      cci       = character(0),
      logFC     = numeric(0),
      t         = numeric(0),
      P.Value   = numeric(0),
      adj.P.Val = numeric(0),
      se        = numeric(0),
      conf.low  = numeric(0),
      conf.high = numeric(0)
    ))
  }

  # Run metafor per CCI
  meta <- df %>%
    group_by(cci) %>%
    do({
      dat <- .

      # compute SE from logFC and t_stat (your original approach)
      dat <- dat %>% mutate(sei = abs(logFC / t_stat))

      # safety: drop weird rows
      dat <- dat %>% filter(!is.na(sei), is.finite(sei))

      # if fewer than 2 valid rows remain, skip this CCI
      if (nrow(dat) < 2L) {
        return(tibble(
          term      = "intercept",
          estimate  = NA_real_,
          std.error = NA_real_,
          statistic = NA_real_,
          p.value   = NA_real_,
          conf.low  = NA_real_,
          conf.high = NA_real_
        ))
      }

      fit <- rma(yi = logFC, sei = sei, data = dat, method = method)

      broom::tidy(fit)
    }) %>%
    ungroup()

  # Normalise column names from broom/metafor
  if (!"p.value" %in% names(meta) && "pval" %in% names(meta)) {
    meta <- dplyr::rename(meta, p.value = pval)
  }
  if (!"statistic" %in% names(meta)) {
    if ("zval" %in% names(meta))      meta <- dplyr::rename(meta, statistic = zval)
    else if ("z" %in% names(meta))    meta <- dplyr::rename(meta, statistic = z)
  }
  if ("std.error" %in% names(meta) && !"se" %in% names(meta)) {
    meta <- dplyr::rename(meta, se = std.error)
  }

  # Drop CCIs where metafor couldn't estimate anything (estimate NA)
    # Drop CCIs where metafor couldn't estimate anything (estimate NA)
  meta <- meta %>%
    mutate(
      logFC   = estimate,
      t       = statistic,
      P.Value = p.value
    ) %>%
    filter(!is.na(P.Value))  # <--- this removes NA rows entirely

  # If everything got filtered out, return an empty tibble with expected columns
  if (nrow(meta) == 0L) {
    return(tibble(
      cci       = character(0),
      logFC     = numeric(0),
      t         = numeric(0),
      P.Value   = numeric(0),
      adj.P.Val = numeric(0),
      se        = numeric(0),
      conf.low  = numeric(0),
      conf.high = numeric(0)
    ))
  }

  # Ensure conf.low / conf.high exist (some rma() configs may not return them)
  if (!"conf.low" %in% names(meta)) {
    meta$conf.low <- NA_real_
  }
  if (!"conf.high" %in% names(meta)) {
    meta$conf.high <- NA_real_
  }

  # FDR correction only on valid meta p-values
  meta <- meta %>%
    mutate(
      adj.P.Val = p.adjust(P.Value, method = "fdr")
    ) %>%
    select(
      cci, logFC, t, P.Value, adj.P.Val, se,
      conf.low, conf.high,
      everything(), -estimate, -statistic, -p.value, -term
    )

  # meta <- meta %>%
  #   mutate(
  #     logFC   = estimate,
  #     t       = statistic,
  #     P.Value = p.value
  #   ) %>%
  #   filter(!is.na(P.Value))  # <--- this removes NA rows entirely

  # # If everything got filtered out, return an empty tibble with expected columns
  # if (nrow(meta) == 0L) {
  #   return(tibble(
  #     cci       = character(0),
  #     logFC     = numeric(0),
  #     t         = numeric(0),
  #     P.Value   = numeric(0),
  #     adj.P.Val = numeric(0),
  #     se        = numeric(0),
  #     conf.low  = numeric(0),
  #     conf.high = numeric(0)
  #   ))
  # }

  # # FDR correction only on valid meta p-values
  # meta <- meta %>%
  #   mutate(
  #     adj.P.Val = p.adjust(P.Value, method = "fdr")
  #   ) %>%
  #   select(
  #     cci, logFC, t, P.Value, adj.P.Val, se,
  #     conf.low, conf.high,
  #     everything(), -estimate, -statistic, -p.value, -term
  #   )

  meta
}



# ---------- Run meta-analysis ----------
msg("Running meta-analysis ...")
res <- meta_analysis(dream_table_1, dream_table_2,
                     contrast1 = contrast1,
                     contrast2 = contrast2,
                     method    = opt$method)

# ---------- Write ----------
write_parquet(res, output)
msg("Wrote: ", output)

# ---------- Summary ----------
n_total <- nrow(res)
# n_total <- nrow(meta_full)
# n_estimable <- sum(res$meta_estimable)
# msg(sprintf("Meta rows: %s | estimable: %s (%.1f%%)", 
# fmti(n_total), fmti(n_estimable), 100 * n_estimable / n_total))

n_sig   <- sum(res$adj.P.Val < 0.05, na.rm = TRUE)
n_na    <- sum(is.na(res$P.Value))
msg(sprintf("Meta rows: %s | FDR<0.05: %s | NA p-values: %s",
            fmti(n_total), fmti(n_sig), fmti(n_na)))
