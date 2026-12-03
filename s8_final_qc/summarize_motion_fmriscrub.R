#!/usr/bin/env Rscript
# Step 8.1b) Lagged and respiratory-filtered framewise displacement (FD) with fMRIscrub
#
# Drop-in alternative to summarize_motion_from_confounds.py. It reads the six
# realignment parameters (RPs) from each fMRIPrep confounds file and recomputes
# Power FD with fMRIscrub::FD(), using settings that depend on the TR:
#
#   multiband   (TR <  --mb-tr-max, ADNI 3 Siemens, TR = 0.607 s):
#       RPs notch-filtered at 0.31-0.43 Hz (respiration; Fair et al., 2020) and
#       FD computed over --mb-lag frames (default 4, about 2.4 s at TR = 0.607 s)
#   single-band (TR >= --mb-tr-max, TR about 3 s):
#       FD over 1 frame, unfiltered by default. At TR = 3 s the respiratory band
#       lies above the Nyquist frequency (0.167 Hz), so fMRIscrub cannot build the
#       notch filter (cheby2 needs 0 < w < 1). The result equals fMRIPrep's
#       framewise_displacement column; the script checks this.
#
# The output has the same columns as summarize_motion_from_confounds.py, plus a
# record of the FD settings, so finalize_inclusion.py runs on it unchanged.
#
# Requirements: fMRIscrub >= 0.15.0 (TR_for_resp_filt argument; on GitHub branch
# "15.0": remotes::install_github("mandymejia/fMRIscrub", ref = "15.0")) and gsignal.
#
# Usage:
#   Rscript s8_final_qc/summarize_motion_fmriscrub.R \
#     --derivatives-dir /path/to/derivatives/fmriprep \
#     --output-dir s8_final_qc/motion_fmriscrub \
#     [--tr-table s6_mriqc/iqm_strata.csv] [--fd-thresh 0.5] [--mb-lag 4] \
#     [--sb-lag 1] [--mb-tr-max 1.0] [--no-timeseries]
#
# fMRIPrep writes rotations in radians, so FD() is called with rot_units = "rad"
# (its default is degrees, which would shrink the rotational part by ~57x).

suppressPackageStartupMessages({
  library(fMRIscrub)
  library(jsonlite)
})

# ---- arguments ---------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
opt <- list(`derivatives-dir` = NULL, `output-dir` = NULL, `tr-table` = NULL,
            `fd-thresh` = "0.5", `mb-lag` = "4", `sb-lag` = "1", `mb-tr-max` = "1.0")
no_ts <- "--no-timeseries" %in% args
args <- setdiff(args, "--no-timeseries")
if (length(args) %% 2 != 0) stop("arguments must come as --name value pairs")
for (i in seq(1, length(args), by = 2)) {
  key <- sub("^--", "", args[i])
  if (!key %in% names(opt)) stop("unknown argument: ", args[i])
  opt[[key]] <- args[i + 1]
}
if (is.null(opt$`derivatives-dir`) || is.null(opt$`output-dir`))
  stop("--derivatives-dir and --output-dir are required")
fd_thresh <- as.numeric(opt$`fd-thresh`)
mb_lag    <- as.integer(opt$`mb-lag`)
sb_lag    <- as.integer(opt$`sb-lag`)
mb_tr_max <- as.numeric(opt$`mb-tr-max`)

if (packageVersion("fMRIscrub") < "0.15.0" || !"TR_for_resp_filt" %in% names(formals(fMRIscrub::FD)))
  stop("fMRIscrub >= 0.15.0 with FD(TR_for_resp_filt=) is needed: ",
       'remotes::install_github("mandymejia/fMRIscrub", ref = "15.0")')
if (!requireNamespace("gsignal", quietly = TRUE)) stop("install.packages('gsignal') is needed for filtering")

# ---- helpers -----------------------------------------------------------------
bids_entities <- function(path) {
  tok <- strsplit(basename(path), "_")[[1]]
  get <- function(p) { x <- tok[startsWith(tok, p)]; if (length(x)) x[1] else NA_character_ }
  list(sub = get("sub-"), ses = get("ses-"), task = get("task-"), run = get("run-"))
}

find_tr <- function(conf_path) {
  prefix <- sub("_desc-confounds_timeseries\\.tsv$", "", basename(conf_path))
  js <- c(Sys.glob(file.path(dirname(conf_path), paste0(prefix, "*_desc-preproc_bold.json"))),
          Sys.glob(file.path(dirname(conf_path), paste0(prefix, "*_bold.json"))))
  for (j in js) {
    tr <- tryCatch(fromJSON(j)$RepetitionTime, error = function(e) NULL)
    if (!is.null(tr) && is.finite(tr)) return(as.numeric(tr))
  }
  NA_real_
}

tr_lookup <- NULL
if (!is.null(opt$`tr-table`)) {
  sep <- if (grepl("\\.(tsv|tab)$", opt$`tr-table`)) "\t" else ","
  trt <- read.table(opt$`tr-table`, sep = sep, header = TRUE, stringsAsFactors = FALSE)
  names(trt)[names(trt) == "participant_id"] <- "sub"
  names(trt)[names(trt) == "ses_id"] <- "ses"
  names(trt)[names(trt) == "TR"] <- "tr"
  trt <- trt[!duplicated(trt[c("sub", "ses")]), c("sub", "ses", "tr")]
  tr_lookup <- setNames(trt$tr, paste(trt$sub, trt$ses))
}

# ---- main loop ---------------------------------------------------------------
files <- sort(Sys.glob(file.path(opt$`derivatives-dir`, "sub-*", "ses-*", "func",
                                 "*_desc-confounds_timeseries.tsv")))
if (!length(files)) stop("no confounds files under ", opt$`derivatives-dir`)
dir.create(opt$`output-dir`, recursive = TRUE, showWarnings = FALSE)
rp_cols <- c("trans_x", "trans_y", "trans_z", "rot_x", "rot_y", "rot_z")

summ <- vector("list", length(files)); ts <- if (no_ts) NULL else vector("list", length(files))
max_check_diff <- 0
for (k in seq_along(files)) {
  f <- files[k]; e <- bids_entities(f)
  res <- tryCatch({
    d <- read.delim(f, check.names = FALSE, na.strings = c("n/a", "NA", ""))
    if (!all(rp_cols %in% names(d))) stop("missing realignment columns")
    X <- as.matrix(d[, rp_cols])
    tr <- find_tr(f)
    if (!is.finite(tr) && !is.null(tr_lookup)) tr <- unname(tr_lookup[paste(e$sub, e$ses)])
    if (!length(tr) || !is.finite(tr)) stop("no TR found (pass --tr-table)")
    mb  <- tr < mb_tr_max
    lag <- if (mb) mb_lag else sb_lag
    fd  <- FD(X, trans_units = "mm", rot_units = "rad", lag = lag, cutoff = fd_thresh,
              TR_for_resp_filt = if (mb) tr else NULL)$measure
    # check: unfiltered lag-1 FD must reproduce fMRIPrep's column
    if ("framewise_displacement" %in% names(d)) {
      fd1 <- FD(X, trans_units = "mm", rot_units = "rad", lag = 1, cutoff = NULL)$measure
      ref <- d$framewise_displacement; ref[is.na(ref)] <- 0
      max_check_diff <- max(max_check_diff, max(abs(fd1 - ref)))
      fd_fmriprep_mean <- mean(ref)
    } else fd_fmriprep_mean <- NA_real_
    dv <- if ("std_dvars" %in% names(d)) d$std_dvars else if ("dvars" %in% names(d)) d$dvars else rep(NA_real_, nrow(d))
    over <- fd > fd_thresh; n <- length(fd)
    s <- data.frame(sub = e$sub, ses = e$ses, task = e$task, run = e$run,
                    n_volumes = n, mean_fd_p = mean(fd), median_fd_p = median(fd), max_fd_p = max(fd),
                    prop_fd_p_over_thresh = mean(over), n_fd_p_over_thresh = sum(over),
                    mean_dvars = mean(dv, na.rm = TRUE), fd_thresh = fd_thresh, tr = tr,
                    n_low_motion_volumes = n - sum(over), minutes_low_motion = (n - sum(over)) * tr / 60,
                    fd_method = "fMRIscrub::FD", fd_lag = lag, fd_resp_filtered = mb,
                    mean_fd_fmriprep_unfiltered = fd_fmriprep_mean, stringsAsFactors = FALSE)
    t <- if (no_ts) NULL else data.frame(sub = e$sub, ses = e$ses, task = e$task, run = e$run,
                                         t = seq_len(n) - 1L, FD_P = fd, DVARS = dv,
                                         FD_P_over_thresh = as.integer(over), stringsAsFactors = FALSE)
    list(s = s, t = t)
  }, error = function(err) { message("[WARN] skipping ", f, ": ", conditionMessage(err)); NULL })
  if (!is.null(res)) { summ[[k]] <- res$s; if (!no_ts) ts[[k]] <- res$t }
  if (k %% 250 == 0) message(k, " / ", length(files), " files")
}

summ <- do.call(rbind, summ)
if (is.null(summ) || !nrow(summ)) stop("no confounds file could be summarized")
write.table(summ, file.path(opt$`output-dir`, "motion_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
if (!no_ts) write.table(do.call(rbind, ts), file.path(opt$`output-dir`, "motion_timeseries.tsv"),
                        sep = "\t", quote = FALSE, row.names = FALSE, na = "")

cat(sprintf("Runs summarized: %d (multiband: %d, single-band: %d)\n",
            nrow(summ), sum(summ$fd_resp_filtered), sum(!summ$fd_resp_filtered)))
cat(sprintf("Check vs fMRIPrep framewise_displacement (lag 1, unfiltered): max |diff| = %.2e mm\n", max_check_diff))
for (g in c(TRUE, FALSE)) {
  s <- summ[summ$fd_resp_filtered == g, ]
  if (!nrow(s)) next
  cat(sprintf("%-11s mean FD %.3f mm (fMRIPrep unfiltered %.3f); runs with < 5 min at FD <= %.2f: %d of %d\n",
              if (g) "multiband" else "single-band", mean(s$mean_fd_p), mean(s$mean_fd_fmriprep_unfiltered, na.rm = TRUE),
              fd_thresh, sum(s$minutes_low_motion < 5), nrow(s)))
}
cat("Wrote", file.path(opt$`output-dir`, "motion_summary.tsv"), "\n")
