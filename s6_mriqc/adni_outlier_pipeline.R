# =========================================================================
# ADNI MRIQC outlier detection: rainclouds + example (random +
# near-threshold) subject/session selection for supplemental QC figures.
#
# One unified pipeline. A single tail-aware threshold handles BOTH tails:
# tail = "upper" (flag high values, e.g. CJV/EFC/FWHM/AOR/AQI/meanFD/DVARS)
# or tail = "lower" (flag low values, e.g. CNR/SNR/TPM overlaps/tSNR).
#
# Sections:
#   1. Load data
#   2. compute_thresh()  -- tail-aware SHASH threshold (upper or lower)
#   3. prep_rain()       -- compute long data + per-session outlier flags
#                           (NO plot); plot_rain() -- draw the raincloud
#   4. add_qc_flags()    -- collapse per-session flags to per-subject QC
#   5. Metric sets (grouped by tail)
#   6. Prep all four groups, then build the modality-wide "outlier on ANY
#      metric" flags (T1w and BOLD separately)
#   7. Select example outliers (needs the fitted thresholds)
#   8. Draw the four panels (points colored by any-metric outlier status;
#      chosen examples highlighted) and combine into the two figures
#   9. Merge everything into one wide IQM + QC-flag table
#
# COLOR SCHEME on the rainclouds:
#   * grey  = within threshold for that metric
#   * red   = outlier for THAT metric (above/below its own threshold)
#   * blue  = one of the two chosen example sessions (random / near-
#             threshold) for that metric -- highlighted in its own panel
# =========================================================================

# ---- packages ----
library(tidyverse)     # dplyr, tidyr, ggplot2, purrr, readr, tibble, stringr
library(rrobot)        # SHASH_out(), normal_to_SHASH() -- robust outlier fit
if (!("--no-plots" %in% commandArgs(trailingOnly = TRUE))) {
  library(ggrain)        # geom_rain() -- raincloud geometry
  library(shadowtext)    # geom_shadowtext() -- readable labels over the cloud
  library(patchwork)     # combine ggplots with | and plot_layout()
}

# Columns that uniquely identify one scan (one participant, one session).
id_cols <- c("participant_id", "ses_id")

# =========================================================================
# 0. I/O paths (config-driven, with command-line overrides)
# =========================================================================
# No paths are hardcoded. Each input/output is read from config/config_adni.yaml
# (via utils.config_tools) and can be overridden with a flag:
#
#   Rscript s6_mriqc/adni_outlier_pipeline.R \
#     [--config config/config_adni.yaml] \
#     [--bold-tsv PATH] [--t1w-tsv PATH] [--out-dir DIR]
#
#   --bold-tsv  wide BOLD MRIQC group table   (config: mriqc.group_bold_tsv)
#   --t1w-tsv   wide T1w  MRIQC group table   (config: mriqc.group_t1w_tsv)
#   --out-dir   output directory              (config: paths.mriqc_results_root)
.cli <- commandArgs(trailingOnly = TRUE)
.get_flag <- function(flag) {
  i <- match(flag, .cli)
  if (!is.na(i) && i < length(.cli)) .cli[[i + 1]] else NA_character_
}

# Repo root: two levels up from this script (so utils.config_tools is importable).
.script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
repo_root <- if (length(.script) == 1)
  normalizePath(file.path(dirname(.script), "..")) else normalizePath(getwd())

config_path <- .get_flag("--config")
if (is.na(config_path)) config_path <- file.path(repo_root, "config", "config_adni.yaml")

# Read one dotted key from the YAML config via the shared Python helper.
cfg_get <- function(key) {
  old <- Sys.getenv("PYTHONPATH")
  Sys.setenv(PYTHONPATH = paste(repo_root, old, sep = .Platform$path.sep))
  on.exit(Sys.setenv(PYTHONPATH = old), add = TRUE)
  val <- tryCatch(
    suppressWarnings(system2("python", c("-m", "utils.config_tools", key,
                                         "--config", config_path),
                             stdout = TRUE, stderr = FALSE)),
    error = function(e) character(0)
  )
  if (length(val) >= 1 && nzchar(val[[1]])) val[[1]] else NA_character_
}

resolve_path <- function(flag, key, what, must_exist = FALSE) {
  v <- .get_flag(flag)
  if (is.na(v)) v <- cfg_get(key)
  if (is.na(v) || !nzchar(v)) {
    stop(sprintf("%s not set: pass %s, or set %s in %s",
                 what, flag, key, config_path), call. = FALSE)
  }
  if (must_exist && !file.exists(v)) {
    stop(sprintf("%s does not exist: %s", what, v), call. = FALSE)
  }
  v
}

bold_tsv <- resolve_path("--bold-tsv", "mriqc.group_bold_tsv", "BOLD group TSV", must_exist = TRUE)
t1w_tsv  <- resolve_path("--t1w-tsv",  "mriqc.group_t1w_tsv",  "T1w group TSV",  must_exist = TRUE)
out_dir  <- resolve_path("--out-dir",  "paths.mriqc_results_root", "output directory")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Optional: per-session acquisition strata (make_iqm_strata.py). Thresholds are
# then fit separately within each stratum instead of on the pooled data:
#   BOLD: multiband / SB-GE / SB-Philips / SB-Siemens   (column stratum_bold)
#   T1w : GE / Philips / Siemens                         (column stratum_t1)
# Columns: participant_id, ses_id, stratum_bold, stratum_t1.
strata_csv <- .get_flag("--strata-csv")
if (is.na(strata_csv)) strata_csv <- cfg_get("mriqc.strata_csv")
use_strata <- !is.na(strata_csv) && nzchar(strata_csv) && file.exists(strata_csv)

# --euler-outliers (plots only): s8_final_qc/euler_outliers.tsv from
# euler_outliers.R. Adds the FreeSurfer Euler number as a panel to the T1w
# figure (same SHASH method, per-stratum cutoffs). It does not change any
# MRIQC flags here; Euler exclusions are applied in s8 finalize_inclusion.py.
euler_outliers_tsv <- .get_flag("--euler-outliers")
add_euler_panel <- !is.na(euler_outliers_tsv) && file.exists(euler_outliers_tsv)

# --no-plots: compute thresholds/flags/tables only (fast reruns, no ggrain needed)
make_plots <- !("--no-plots" %in% .cli)

examples_csv <- file.path(out_dir, "supplemental_outlier_examples.csv")
qc_flags_tsv <- file.path(out_dir, "all_IQMs_with_QC_flags_clean.tsv")
thresholds_tsv <- file.path(out_dir, "iqm_thresholds.tsv")
t1w_fig_pdf  <- file.path(out_dir, "T1w_IQMs_rainclouds.pdf")
bold_fig_pdf <- file.path(out_dir, "BOLD_IQMs_rainclouds.pdf")

# =========================================================================
# 1. Load data
# =========================================================================
# Wide MRIQC tables: one row per session, one column per IQM (plus id_cols).
df_bold <- readr::read_tsv(bold_tsv)
df_t1   <- readr::read_tsv(t1w_tsv)

# MRIQC group tables only carry bids_name (e.g.
# sub-ADNI002S0295_ses-M060_task-rest_bold); derive the id columns from it.
add_id_cols <- function(df) {
  if (!all(id_cols %in% names(df)) && "bids_name" %in% names(df)) {
    df <- df %>%
      mutate(participant_id = stringr::str_extract(bids_name, "sub-[^_]+"),
             ses_id         = stringr::str_extract(bids_name, "ses-[^_]+"))
    bad <- sum(is.na(df$participant_id) | is.na(df$ses_id))
    if (bad > 0) warning(sprintf("%d row(s) without sub-/ses- labels in bids_name", bad))
  }
  df
}
df_bold <- add_id_cols(df_bold)
df_t1   <- add_id_cols(df_t1)

# Raw MRIQC group_T1w.tsv has unsuffixed IQM names (cjv, efc, ...); the T1w
# metric lists below use the _T1w suffix (as in group_T1w_full.tsv).
t1_raw <- c("cjv", "efc", "fwhm_avg", "cnr", "snr_total",
            "tpm_overlap_csf", "tpm_overlap_gm", "tpm_overlap_wm")
if (all(t1_raw %in% names(df_t1)) && !any(paste0(t1_raw, "_T1w") %in% names(df_t1))) {
  df_t1 <- df_t1 %>% rename_with(~ paste0(.x, "_T1w"), all_of(t1_raw))
}

names(df_bold)
names(df_t1)

# Attach the acquisition stratum to every session ("all" = pooled fit).
if (use_strata) {
  strata <- readr::read_csv(strata_csv, show_col_types = FALSE)
  df_bold <- df_bold %>%
    left_join(strata %>% select(all_of(id_cols), stratum = stratum_bold), by = id_cols)
  df_t1 <- df_t1 %>%
    left_join(strata %>% select(all_of(id_cols), stratum = stratum_t1), by = id_cols)
  # Sessions not in the strata file (e.g. T1w-only sessions without rs-fMRI,
  # which have no BOLD acquisition info) are left out of the stratified fits;
  # they would be dropped at the BOLD/T1w merge below anyway.
  for (nm in c("df_bold", "df_t1")) {
    d <- get(nm)
    miss <- sum(is.na(d$stratum))
    if (miss > 0) message(sprintf("%s: %d session(s) not in the strata file are left out of the fits", nm, miss))
    assign(nm, d %>% filter(!is.na(stratum)))
  }
  print(table(BOLD = df_bold$stratum)); print(table(T1w = df_t1$stratum))
} else {
  df_bold$stratum <- "all"
  df_t1$stratum   <- "all"
}

# =========================================================================
# 2. Tail-aware threshold function
# =========================================================================
# Fit a Sinh-Arcsinh (SHASH) distribution to the finite values of x and
# return the value on the ORIGINAL data scale corresponding to the +/- 4
# standardized SHASH cut. rrobot handles the tail direction internally, so
# we forward `tail` to SHASH_out() and use z = +4 (upper) or -4 (lower).
compute_thresh <- function(x, tail = c("upper", "lower"), log_scale = FALSE) {
  tail <- match.arg(tail)
  x <- x[is.finite(x)]
  if (log_scale) x <- log(x[x > 0])   # non-positive values are flagged separately
  if (length(x) < 10) return(list(val = NA_real_, method = "too_few"))

  args <- list(x, thr1 = 3, thr = 4, tail = tail)
  # older rrobot versions accept iso_seed; newer ones do not
  if ("iso_seed" %in% names(formals(SHASH_out))) args$iso_seed <- 123456
  fit <- do.call(SHASH_out, args)

  z_cut <- if (tail == "upper") 4 else -4
  out <- normal_to_SHASH(z_cut, fit$SHASH_coef$mu, fit$SHASH_coef$sigma,
                         fit$SHASH_coef$nu, fit$SHASH_coef$tau)
  if (log_scale) out <- exp(out)

  list(val = out, method = if (log_scale) "SHASH_log" else "SHASH")
}

# Strictly positive lower-tail metrics are fit on the log scale. On the raw
# scale their heavy left tail pushed the -4 cut below zero (pooled tSNR
# threshold was -2.46, so no session could ever be flagged). On the log scale
# the cut is always positive, and a value <= 0 (e.g. tSNR = 0, a failed
# series) is always an outlier.
log_scale_metrics <- c("snr", "tsnr")   # BOLD SNR / tSNR

# =========================================================================
# 3. Raincloud: prep (data + flags) split from plot (drawing)
# =========================================================================
# prep_rain(): everything EXCEPT the ggplot. Returns the long data (with
# per-session is_outlier + facet labels), the per-metric thresholds, the
# metric list, and the tail. Splitting prep from plot keeps thresholds and
# example selection reusable without redrawing.
prep_rain <- function(df,
                      metrics,
                      tail    = c("upper", "lower"),
                      id_cols = c("participant_id", "ses_id")) {
  tail <- match.arg(tail)

  # (1) Long format: one row per (session x metric), ids + stratum preserved.
  df_long <- df %>%
    select(all_of(id_cols), stratum, all_of(metrics)) %>%
    pivot_longer(cols = all_of(metrics), names_to = "metric", values_to = "value")

  # (2) One threshold per metric x stratum, fit on the correct tail.
  thresholds <- tidyr::expand_grid(metric = metrics, stratum = sort(unique(df$stratum))) %>%
    mutate(res = purrr::map2(metric, stratum, \(nm, st) {
      x <- df[[nm]][df$stratum == st]
      r <- compute_thresh(x, tail = tail, log_scale = nm %in% log_scale_metrics)
      tibble(thresh_val = r$val, method = r$method, n_fit = sum(is.finite(x)))
    })) %>%
    tidyr::unnest(res) %>%
    mutate(tail = tail)

  # (3) Flag outliers on the correct side (upper -> >, lower -> <). For
  #     log-scale metrics a non-positive value is always an outlier.
  df_long2 <- df_long %>%
    left_join(thresholds %>% select(metric, stratum, thresh_val, method),
              by = c("metric", "stratum")) %>%
    mutate(
      is_outlier = dplyr::case_when(
        !is.finite(value) ~ FALSE,
        metric %in% log_scale_metrics & value <= 0 ~ TRUE,
        !is.finite(thresh_val) ~ FALSE,
        tail == "upper" ~ value > thresh_val,
        tail == "lower" ~ value < thresh_val
      )
    )

  # Per-metric outlier counts, for the facet strip labels.
  outlier_stats <- df_long2 %>%
    group_by(metric) %>%
    summarize(
      n       = sum(is.finite(value)),
      n_out   = sum(is_outlier, na.rm = TRUE),
      pct_out = if_else(n > 0, 100 * n_out / n, NA_real_),
      .groups = "drop"
    )

  df_long2 <- df_long2 %>%
    left_join(outlier_stats, by = "metric") %>%
    mutate(metric_label = sprintf("%s\noutliers: %d (%.1f%%)", metric, n_out, pct_out))

  list(data = df_long2, thresholds = thresholds, metrics = metrics, direction = tail)
}

# plot_rain(): draw the faceted raincloud from a prep object.
#
#   prep        : output of prep_rain()
#   example_ids : OPTIONAL tibble(id_cols, metric[, ...]) -- these
#                 (session x metric) points are colored blue (the chosen
#                 random / near-threshold examples), in their own panel.
#   label_x     : x-position of the red threshold number. Raincloud lives
#                 around x = 1; bump this UP to push the label further right,
#                 away from the dots.
#
# Point coloring (per metric / per facet):
#   grey = within threshold for this metric
#   red  = outlier for THIS metric (above/below its own threshold)
#   blue = one of the two chosen example sessions for this metric
plot_rain <- function(prep,
                      example_ids   = NULL,
                      title_prefix  = "Dataset",
                      facet_cols    = 3,
                      label_x       = 1.55,
                      point_size    = 1.0,
                      id_cols       = c("participant_id", "ses_id")) {

  df_long2 <- prep$data

  # --- outlier status used for COLORING: this metric's own threshold ---
  df_long2 <- df_long2 %>% mutate(color_outlier = coalesce(is_outlier, FALSE))

  # --- mark the chosen example points (per metric) ---
  if (!is.null(example_ids) && nrow(example_ids) > 0) {
    ex <- example_ids %>%
      select(all_of(id_cols), metric) %>%
      distinct() %>%
      mutate(is_example = TRUE)
    df_long2 <- df_long2 %>%
      left_join(ex, by = c(id_cols, "metric")) %>%
      mutate(is_example = coalesce(is_example, FALSE))
  } else {
    df_long2 <- df_long2 %>% mutate(is_example = FALSE)
  }

  # --- one three-level class per point; order so examples/outliers draw last (on top) ---
  df_long2 <- df_long2 %>%
    mutate(point_class = factor(
      case_when(
        is_example    ~ "example",
        color_outlier ~ "outlier",
        TRUE          ~ "normal"
      ),
      levels = c("normal", "outlier", "example")
    )) %>%
    arrange(point_class)

  # One threshold row per facet for the dashed line + right-shifted label.
  ann <- df_long2 %>%
    distinct(metric_label, stratum, thresh_val) %>%
    filter(is.finite(thresh_val)) %>%
    mutate(label_x = label_x)

  ggplot(df_long2, aes(x = 1, y = value)) +
    # geom_rain's `cov` maps a column to the POINT color; violin/box keep
    # the fixed grey fill. Points are then styled by scale_colour_manual.
    geom_rain(fill = "grey85", alpha = 0.5,
              cov = "point_class",
              point.args = list(size = point_size, alpha = 0.8)) +
    scale_colour_manual(
      values = c(normal = "grey70", outlier = "red", example = "#1E90FF"),
      breaks = c("outlier", "example"),
      labels = c("Outlier (this metric)", "Chosen example"),
      name   = NULL,
      drop   = FALSE
    ) +
    geom_hline(
      data = ann,
      aes(yintercept = thresh_val),
      linetype = "dashed", color = "red", linewidth = 1
    ) +
    # Threshold number moved to the right (label_x) so it no longer sits
    # over the cloud/dots. hjust = 0 makes it grow rightward into the margin.
    shadowtext::geom_shadowtext(
      data = ann,
      aes(x = label_x, y = thresh_val, label = sprintf("%.3f", thresh_val)),
      hjust = 0, vjust = -0.4,
      color = "red", bg.color = "white",
      size = 4.2, fontface = "bold", bg.r = 0.15
    ) +
    {if (dplyr::n_distinct(df_long2$stratum) > 1)
       facet_grid(stratum ~ metric_label, scales = "free_y")
     else
       facet_wrap(~ metric_label, scales = "free_y", ncol = facet_cols)} +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    # extra room on the right for the moved label; clip = "off" so it isn't cut
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.25))) +
    coord_cartesian(clip = "off") +
    labs(
      title = sprintf("%s \u2013 Rainclouds (%s tail)", title_prefix, prep$direction),
      y = "Value", x = NULL
    ) +
    theme_classic() +
    theme(
      axis.text.x  = element_blank(),
      axis.ticks.x = element_blank(),
      strip.text   = element_text(size = 6, lineheight = 0.9,
                                  margin = margin(t = 2, r = 2, b = 2, l = 2)),
      strip.background = element_rect(fill = "grey95", colour = NA),
      plot.margin  = margin(t = 35, r = 20, b = 10, l = 10),
      legend.position = "bottom"
    )
}

# plot_rain_strata(): stratified version for the manuscript figure. All of a
# modality's IQMs in one facet grid; inside each panel the acquisition strata
# sit side by side, each with its own dashed cutoff (black) and the number of
# sessions it flags (red). Points: grey = within cutoff, red = outlier for
# this metric in its stratum, blue = chosen example.
#
#   preps        : list of prep_rain() objects (e.g. lower + upper tail)
#   extra        : optional prep-like list(data = ...) to append (Euler panel)
#   strata_order : display order of the strata on the x axis
metric_labels <- c(
  cjv_T1w = "CJV", efc_T1w = "EFC", fwhm_avg_T1w = "FWHM", cnr_T1w = "CNR",
  snr_total_T1w = "SNR", tpm_overlap_csf_T1w = "TPM overlap CSF",
  tpm_overlap_gm_T1w = "TPM overlap GM", tpm_overlap_wm_T1w = "TPM overlap WM",
  euler = "Euler number",
  aor = "AOR", aqi = "AQI", efc = "EFC", fd_mean = "Mean FD", dvars_std = "DVARS",
  fwhm_avg = "FWHM", snr = "SNR", tsnr = "tSNR")

plot_rain_strata <- function(preps,
                             extra        = NULL,
                             example_ids  = NULL,
                             title        = "IQMs",
                             ncol         = 3,
                             strata_order = NULL,
                             point_size   = 0.6,
                             id_cols      = c("participant_id", "ses_id")) {
  d <- bind_rows(lapply(preps, function(p) p$data %>% mutate(direction = p$direction)))
  if (!is.null(extra)) d <- bind_rows(d, extra$data)

  lv <- unique(c(strata_order[strata_order %in% d$stratum], sort(unique(d$stratum))))
  metric_order <- unique(d$metric)
  d <- d %>%
    filter(is.finite(value)) %>%
    mutate(stratum = factor(stratum, levels = lv),
           is_outlier = coalesce(is_outlier, FALSE))

  # examples (blue)
  if (!is.null(example_ids) && nrow(example_ids) > 0) {
    ex <- example_ids %>% select(all_of(id_cols), metric) %>% distinct() %>% mutate(is_example = TRUE)
    d <- d %>% left_join(ex, by = c(id_cols, "metric")) %>% mutate(is_example = coalesce(is_example, FALSE))
  } else {
    d <- d %>% mutate(is_example = FALSE)
  }

  # facet strip: metric, which tail is excluded, total flagged
  strip <- d %>%
    group_by(metric, direction) %>%
    summarize(n_out = sum(is_outlier), n = n(), .groups = "drop") %>%
    mutate(lab = sprintf("%s (%s values excluded)\n%d flagged (%.1f%%)",
                         dplyr::coalesce(metric_labels[metric], metric),
                         if_else(direction == "upper", "high", "low"),
                         n_out, 100 * n_out / n))
  d <- d %>%
    left_join(strip %>% select(metric, lab), by = "metric") %>%
    mutate(lab = factor(lab, levels = strip$lab[match(metric_order, strip$metric)]),
           point_class = factor(case_when(is_example ~ "example",
                                          is_outlier ~ "outlier",
                                          TRUE ~ "normal"),
                                levels = c("normal", "outlier", "example"))) %>%
    arrange(point_class)

  # one cutoff + flagged count per metric x stratum
  ann <- d %>%
    group_by(lab, stratum) %>%
    summarize(thresh_val = first(thresh_val), n_out = sum(is_outlier),
              y_top = max(value), .groups = "drop") %>%
    filter(is.finite(thresh_val)) %>%
    mutate(x = as.numeric(stratum))

  ggplot(d, aes(x = stratum, y = value, fill = stratum)) +
    geom_rain(alpha = 0.55, cov = "point_class", rain.side = "r",
              point.args = list(size = point_size, alpha = 0.7),
              boxplot.args = list(outlier.shape = NA, width = 0.08)) +
    scale_fill_manual(values = rep(c("#9DB4C0", "#C2A3B8", "#A9C0A0", "#D9C39A"), length.out = length(lv)),
                      guide = "none") +
    scale_colour_manual(values = c(normal = "grey65", outlier = "red", example = "#1E90FF"),
                        breaks = c("outlier", "example"),
                        labels = c("Outlier (this metric, this stratum)", "Example shown in Supplement"),
                        name = NULL, drop = FALSE) +
    geom_segment(data = ann, aes(x = x - 0.05, xend = x + 0.45, y = thresh_val, yend = thresh_val),
                 inherit.aes = FALSE, linetype = "dashed", linewidth = 0.6, colour = "black") +
    geom_text(data = ann, aes(x = x + 0.45, y = thresh_val, label = n_out),
              inherit.aes = FALSE, hjust = -0.2, vjust = 0.5, size = 2.8,
              colour = "red", fontface = "bold") +
    facet_wrap(~ lab, scales = "free_y", ncol = ncol) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.08))) +
    coord_cartesian(clip = "off") +
    labs(title = title, x = NULL, y = NULL,
         caption = "Dashed line: cutoff fit within each stratum (SHASH, \u00b14); red number: sessions flagged in that stratum.") +
    theme_classic(base_size = 9) +
    theme(strip.text = element_text(size = 7.5, lineheight = 0.95),
          strip.background = element_rect(fill = "grey95", colour = NA),
          axis.text.x = element_text(size = 7, angle = 30, hjust = 1),
          legend.position = "bottom",
          plot.title = element_text(face = "bold", size = 11),
          plot.caption = element_text(size = 7, colour = "grey30", hjust = 0))
}

# =========================================================================
# 4. Per-session QC flags from a prep object
# =========================================================================
# Collapse per-session outlier flags into a per-session wide table of metric
# values plus one boolean excluded_<group> column (outlier on ANY of the
# group's metrics).
add_qc_flags <- function(prep, group_name, id_cols = c("participant_id", "ses_id")) {
  flag_col <- paste0("excluded_", group_name)

  per_session_flag <- prep$data %>%
    group_by(across(all_of(id_cols))) %>%
    summarize(!!flag_col := any(is_outlier, na.rm = TRUE), .groups = "drop")

  wide_metrics <- prep$data %>%
    select(all_of(id_cols), metric, value) %>%
    pivot_wider(names_from = metric, values_from = value)

  wide_metrics %>%
    left_join(per_session_flag, by = id_cols)
}

# =========================================================================
# 5. Metric sets, grouped by tail
# =========================================================================
## ---- T1w ----
t1_upper_metrics <- c("cjv_T1w", "efc_T1w", "fwhm_avg_T1w")                 # exclude HIGH
t1_lower_metrics <- c("cnr_T1w", "snr_total_T1w",
                      "tpm_overlap_csf_T1w", "tpm_overlap_gm_T1w", "tpm_overlap_wm_T1w")  # exclude LOW

## ---- BOLD ----
bold_upper_metrics <- c("aor", "aqi", "efc", "fd_mean", "dvars_std", "fwhm_avg")  # exclude HIGH
bold_lower_metrics <- c("snr", "tsnr")                                            # exclude LOW

# =========================================================================
# 6. Prep all four groups
# =========================================================================
t1_upper_prep   <- prep_rain(df_t1,   t1_upper_metrics,   tail = "upper")
t1_lower_prep   <- prep_rain(df_t1,   t1_lower_metrics,   tail = "lower")
bold_upper_prep <- prep_rain(df_bold, bold_upper_metrics, tail = "upper")
bold_lower_prep <- prep_rain(df_bold, bold_lower_metrics, tail = "lower")

# Per-session QC flag tables (unchanged downstream use).
t1_upper_qc   <- add_qc_flags(t1_upper_prep,   "t1_upper")
t1_lower_qc   <- add_qc_flags(t1_lower_prep,   "t1_lower")
bold_upper_qc <- add_qc_flags(bold_upper_prep, "bold_upper")
bold_lower_qc <- add_qc_flags(bold_lower_prep, "bold_lower")

# =========================================================================
# 7. Select TWO example outliers per metric: (a) random, (b) near-threshold
# =========================================================================
# Uses the per-session flags from prep_rain(), so each session is judged
# against the threshold of its own stratum.
examples_for_group <- function(df, prep, id_cols = c("participant_id", "ses_id"), seed = 1) {
  set.seed(seed)
  flagged <- prep$data %>% filter(is_outlier, is.finite(value))
  purrr::map_dfr(prep$metrics, \(m) {
    f <- flagged %>% filter(metric == m)
    if (nrow(f) == 0) {
      warning(sprintf("No outliers found for metric '%s'", m))
      return(tibble())
    }
    random_pick <- f %>% slice_sample(n = 1) %>% mutate(example_type = "random")
    near_pick <- f %>%
      mutate(dist_to_thresh = abs(value - thresh_val)) %>%
      arrange(dist_to_thresh) %>% slice(1) %>% select(-dist_to_thresh) %>%
      mutate(example_type = "near_threshold")
    bind_rows(random_pick, near_pick) %>%
      transmute(across(all_of(id_cols)), metric, stratum, direction = prep$direction,
                thresh_val, example_type, value)
  })
}

# Examples for each modality (used both for the CSV and for the blue
# highlight in the plots below).
t1_examples   <- bind_rows(examples_for_group(df_t1,   t1_upper_prep),
                           examples_for_group(df_t1,   t1_lower_prep))
bold_examples <- bind_rows(examples_for_group(df_bold, bold_upper_prep),
                           examples_for_group(df_bold, bold_lower_prep))

all_examples <- bind_rows(t1_examples, bold_examples)
print(all_examples, n = Inf)
write_csv(all_examples, examples_csv)

if (make_plots && dplyr::n_distinct(df_bold$stratum) > 1) {
# =========================================================================
# 8. Stratified figures: one grid per modality, strata side by side
# =========================================================================
euler_prep <- NULL
if (add_euler_panel) {
  eo <- readr::read_tsv(euler_outliers_tsv, show_col_types = FALSE)
  euler_prep <- list(data = eo %>%
    transmute(participant_id = sub, ses_id = ses, stratum, metric = "euler",
              value = avg_en, thresh_val = euler_thresh,
              is_outlier = exclude_euler == 1, direction = "lower"))
}
t1_rain_combined <- plot_rain_strata(
  list(t1_lower_prep, t1_upper_prep), extra = euler_prep, example_ids = t1_examples,
  title = "T1w image quality metrics by acquisition stratum", ncol = 3,
  strata_order = c("GE", "Philips", "Siemens"))
bold_rain_combined <- plot_rain_strata(
  list(bold_lower_prep, bold_upper_prep), example_ids = bold_examples,
  title = "BOLD image quality metrics by acquisition stratum", ncol = 4,
  strata_order = c("SB-GE", "SB-Philips", "SB-Siemens", "multiband"))

ggsave(t1w_fig_pdf, t1_rain_combined,
       width = 7.5, height = 8, units = "in", bg = "white", limitsize = FALSE)
ggsave(bold_fig_pdf, bold_rain_combined,
       width = 10, height = 6.5, units = "in", bg = "white", limitsize = FALSE)
ggsave(sub("\\.pdf$", ".png", t1w_fig_pdf), t1_rain_combined,
       width = 7.5, height = 8, units = "in", bg = "white", dpi = 300)
ggsave(sub("\\.pdf$", ".png", bold_fig_pdf), bold_rain_combined,
       width = 10, height = 6.5, units = "in", bg = "white", dpi = 300)
} else if (make_plots) {
# =========================================================================
# 8. Draw the four panels (per-metric red + example blue) and combine
# =========================================================================
# Points are red if they exceed that metric's own threshold; the two chosen
# example sessions per metric are highlighted blue in their own facet.
t1_upper_p <- plot_rain(t1_upper_prep,
                        example_ids = t1_examples, title_prefix = "T1w",
                        facet_cols = length(t1_upper_metrics))
t1_lower_p <- plot_rain(t1_lower_prep,
                        example_ids = t1_examples, title_prefix = "T1w",
                        facet_cols = length(t1_lower_metrics))
bold_upper_p <- plot_rain(bold_upper_prep,
                          example_ids = bold_examples, title_prefix = "BOLD",
                          facet_cols = length(bold_upper_metrics))
bold_lower_p <- plot_rain(bold_lower_prep,
                          example_ids = bold_examples, title_prefix = "BOLD",
                          facet_cols = length(bold_lower_metrics))

# Preview individual panels:
t1_upper_p
t1_lower_p
bold_upper_p
bold_lower_p

# ---- combine: lower panel on the left (tag A), upper on the right (tag B) ----
t1_upper_n <- length(t1_upper_metrics)
t1_lower_n <- length(t1_lower_metrics)

t1_rain_combined <-
  (t1_lower_p + labs(title = NULL) | t1_upper_p + labs(title = NULL)) +
  plot_layout(widths = c(t1_lower_n, t1_upper_n), guides = "collect") +
  plot_annotation(
    title    = "T1w Image Quality Metrics (IQMs)",
    subtitle = "A: low values excluded (CNR, SNR, TPM overlaps)\nB: high values excluded (CJV, EFC, FWHM)",
    tag_levels = "A"
  ) &
  theme(
    legend.position     = "bottom",
    plot.title.position = "plot",
    plot.title          = element_text(hjust = 0.5),
    plot.subtitle       = element_text(hjust = 0.5)
  )

t1_rain_combined

bold_upper_n <- length(bold_upper_metrics)
bold_lower_n <- length(bold_lower_metrics)

bold_rain_combined <-
  (bold_lower_p + labs(title = NULL) | bold_upper_p + labs(title = NULL)) +
  plot_layout(widths = c(bold_lower_n, bold_upper_n), guides = "collect") +
  plot_annotation(
    title    = "fMRI BOLD Image Quality Metrics (IQMs)",
    subtitle = "A: low values excluded (SNR, tSNR)\nB: high values excluded (AOR, AQI, EFC, meanFD, DVARS, FWHM)",
    tag_levels = "A"
  ) &
  theme(
    legend.position     = "bottom",
    plot.title.position = "plot",
    plot.title          = element_text(hjust = 0.5),
    plot.subtitle       = element_text(hjust = 0.5)
  )

bold_rain_combined

ggsave(t1w_fig_pdf, t1_rain_combined,
       width = 12, height = 6, units = "in", bg = "white", limitsize = FALSE)
ggsave(bold_fig_pdf, bold_rain_combined,
       width = 12, height = 6, units = "in", bg = "white", limitsize = FALSE)
}

# =========================================================================
# 9. Merge all per-session QC flags + metric values into one wide table
# =========================================================================
base_ids <- bind_rows(
  bold_upper_qc %>% select(all_of(id_cols)),
  bold_lower_qc %>% select(all_of(id_cols)),
  t1_upper_qc   %>% select(all_of(id_cols)),
  t1_lower_qc   %>% select(all_of(id_cols))
) %>%
  distinct()

rename_metrics <- function(df, prefix, id_cols) {
  df %>% rename_with(~ paste0(prefix, "_", .x), -all_of(c(id_cols, paste0("excluded_", prefix))))
}

bold_upper_named <- rename_metrics(bold_upper_qc, "bold_upper", id_cols)
bold_lower_named <- rename_metrics(bold_lower_qc, "bold_lower", id_cols)
t1_upper_named   <- rename_metrics(t1_upper_qc,   "t1_upper",   id_cols)
t1_lower_named   <- rename_metrics(t1_lower_qc,   "t1_lower",   id_cols)

all_IQMs_with_QC <- base_ids %>%
  left_join(bold_upper_named, by = id_cols) %>%
  left_join(bold_lower_named, by = id_cols) %>%
  left_join(t1_upper_named,   by = id_cols) %>%
  left_join(t1_lower_named,   by = id_cols) %>%
  mutate(
    across(starts_with("excluded_"), ~ tidyr::replace_na(.x, FALSE)),
    excluded_any  = excluded_bold_upper | excluded_bold_lower | excluded_t1_upper | excluded_t1_lower,
    qc_status_any = ifelse(excluded_any, "excluded", "included")
  )

all_IQMs_with_QC_clean <- all_IQMs_with_QC %>%
  tidyr::drop_na(-all_of(id_cols)) %>%
  dplyr::rename(sub = participant_id, ses = ses_id)

write_tsv(all_IQMs_with_QC_clean, qc_flags_tsv)

# One row per metric x stratum: the thresholds used (for the manuscript and
# for drawing threshold lines in the per-site / per-group figures).
iqm_thresholds <- bind_rows(
  t1_upper_prep$thresholds   %>% mutate(modality = "T1w",  group = "t1_upper"),
  t1_lower_prep$thresholds   %>% mutate(modality = "T1w",  group = "t1_lower"),
  bold_upper_prep$thresholds %>% mutate(modality = "BOLD", group = "bold_upper"),
  bold_lower_prep$thresholds %>% mutate(modality = "BOLD", group = "bold_lower")
) %>%
  mutate(column = paste0(group, "_", metric)) %>%
  left_join(
    bind_rows(t1_upper_prep$data, t1_lower_prep$data, bold_upper_prep$data, bold_lower_prep$data) %>%
      group_by(metric, stratum) %>% summarize(n_flagged = sum(is_outlier), .groups = "drop"),
    by = c("metric", "stratum")) %>%
  select(modality, column, metric, tail, stratum, n_fit, thresh_val, method, n_flagged)
write_tsv(iqm_thresholds, thresholds_tsv)
print(iqm_thresholds, n = Inf)
