# =========================================================================
# Euler number outlier detection (FreeSurfer surface topology QC)
#
# Same method as the MRIQC IQMs (s6_mriqc/adni_outlier_pipeline.R): a SHASH
# distribution is fit robustly (rrobot::SHASH_out) and sessions beyond the
# +/-4 standardized SHASH cut are flagged. A perfect cortical surface has
# Euler number 2 and each topological defect lowers it, so the LOWER tail is
# flagged. Fits are done within the same manufacturer strata as the T1w IQMs
# (GE / Philips / Siemens), because typical Euler numbers differ by scanner.
#
# Replaces the previous site-wise rule in finalize_inclusion.py
# (sqrt(-EN) minus site median > 5, applied per subject). Flags are now per
# session.
#
#   Rscript s8_final_qc/euler_outliers.R \
#     --euler-summary s8_final_qc/euler_summary.tsv \
#     --strata-csv s6_mriqc/iqm_strata.csv \
#     --out s8_final_qc/euler_outliers.tsv
#
# Output columns: sub, ses, avg_en, stratum, n_fit, euler_thresh, exclude_euler
# =========================================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(rrobot)   # SHASH_out(), normal_to_SHASH()
})

.cli <- commandArgs(trailingOnly = TRUE)
.get_flag <- function(flag, default = NA_character_) {
  i <- match(flag, .cli)
  if (!is.na(i) && i < length(.cli)) .cli[[i + 1]] else default
}
euler_tsv  <- .get_flag("--euler-summary")
strata_csv <- .get_flag("--strata-csv")
out_tsv    <- .get_flag("--out")
z_cut      <- as.numeric(.get_flag("--z", "4"))
if (is.na(euler_tsv) || is.na(out_tsv)) {
  stop("usage: euler_outliers.R --euler-summary FILE --out FILE [--strata-csv FILE] [--z 4]")
}

euler <- read_tsv(euler_tsv, col_types = cols(site = col_character()))

if (!is.na(strata_csv)) {
  strata <- read_csv(strata_csv, show_col_types = FALSE) %>%
    select(sub = participant_id, ses = ses_id, stratum = stratum_t1)
  euler <- euler %>% left_join(strata, by = c("sub", "ses")) %>%
    mutate(stratum = coalesce(stratum, "unknown"))
} else {
  euler <- euler %>% mutate(stratum = "all")
}

euler_cut <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 10) return(NA_real_)
  args <- list(x, thr1 = 3, thr = z_cut, tail = "lower")
  if ("iso_seed" %in% names(formals(SHASH_out))) args$iso_seed <- 123456
  fit <- do.call(SHASH_out, args)
  normal_to_SHASH(-z_cut, fit$SHASH_coef$mu, fit$SHASH_coef$sigma,
                  fit$SHASH_coef$nu, fit$SHASH_coef$tau)
}

cuts <- euler %>%
  group_by(stratum) %>%
  summarize(n_fit = sum(is.finite(avg_en)), euler_thresh = euler_cut(avg_en), .groups = "drop")

out <- euler %>%
  left_join(cuts, by = "stratum") %>%
  mutate(exclude_euler = as.integer(is.finite(avg_en) & is.finite(euler_thresh) & avg_en < euler_thresh)) %>%
  select(sub, ses, avg_en, stratum, n_fit, euler_thresh, exclude_euler)

write_tsv(out, out_tsv)
print(out %>% group_by(stratum, euler_thresh) %>%
        summarize(n = n(), n_flagged = sum(exclude_euler), .groups = "drop"))
cat(sprintf("Flagged %d of %d sessions (%d subjects). Wrote %s\n",
            sum(out$exclude_euler), nrow(out),
            n_distinct(out$sub[out$exclude_euler == 1]), out_tsv))
