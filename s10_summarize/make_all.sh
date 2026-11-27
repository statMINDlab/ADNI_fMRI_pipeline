#!/usr/bin/env bash
# Rebuild the manuscript's tables and data figures (see s10_summarize/README.md).
# Set the paths below, then run from the repository root:
#     bash s10_summarize/make_all.sh
# Every input stays with the ADNI data; OUT receives counts-only tables and figures,
# except OUT/stages and OUT/session_manifest.csv, which contain IDs.
set -euo pipefail

ADNI_CSV=${ADNI_CSV:?set ADNI_CSV to the folder with the ADNI study tables (PTDEMOG, MMSE, DXSUM, ...)}
MASTERSHEET=${MASTERSHEET:-s5_post_clinica_qc/create_mastersheet/data/statadni/anchor_plus_dicom_nifti_struct.csv}
BIDS=${BIDS:?set BIDS to the BIDS root}
IQMS=${IQMS:-s6_mriqc/all_IQMs_with_QC_flags_clean.csv}
THRESHOLDS=${THRESHOLDS:-s6_mriqc/iqm_thresholds.tsv}
STRATA=${STRATA:-s6_mriqc/iqm_strata.csv}
MOTION=${MOTION:-s8_final_qc/motion_summary.tsv}
EULER=${EULER:-s8_final_qc/euler_outliers.tsv}
EXCLUDED=${EXCLUDED:-s8_final_qc/excluded_sessions.tsv}
NOSYN=${NOSYN:-}                  # optional: subjects preprocessed without SyN-SDC, one per line
MATCHED_180=${MATCHED_180:-}      # optional: Step-9 matched tables (adni_swimlane_clinical.py --save-merged)
MATCHED_90=${MATCHED_90:-}
OUT=${OUT:-paper_out}

mkdir -p "$OUT/stages"
for s in start clinica postclinica mriqc postmriqc fmriprep final; do
  python s8_final_qc/collect_sample_sizes.py --print-only --dump-stage "$s" --dump-out "$OUT/stages/$s.tsv" >/dev/null
done

python s9_clinical_imaging_merge/build_session_manifest.py --stage-dir "$OUT/stages" \
  --mastersheet "$MASTERSHEET" --strata "$STRATA" --iqms "$IQMS" --motion "$MOTION" \
  --euler-outliers "$EULER" --excluded "$EXCLUDED" --bids-dir "$BIDS" \
  ${NOSYN:+--no-syn-subjects "$NOSYN"} --dxsum "$ADNI_CSV/DXSUM.csv" --out "$OUT/session_manifest.csv"

M="$OUT/session_manifest.csv"
python s10_summarize/stage_breakdown.py --manifest "$M" --out-dir "$OUT"
if [ -n "$MATCHED_180" ]; then
  python s10_summarize/table5_demographics.py --manifest "$M" --ptdemog "$ADNI_CSV/PTDEMOG.csv" \
    --matched-clinical "$MATCHED_180" --out-dir "$OUT"
else
  python s10_summarize/table5_demographics.py --manifest "$M" --ptdemog "$ADNI_CSV/PTDEMOG.csv" \
    --mmse "$ADNI_CSV/MMSE.csv" --out-dir "$OUT"
fi
python s10_summarize/table_s1_acquisition.py --manifest "$M" --out-dir "$OUT"
python s10_summarize/table_s2_s3_thresholds.py --thresholds "$THRESHOLDS" --euler "$EULER" --out-dir "$OUT"
python s10_summarize/table_s7_exclusion_regression.py --manifest "$M" --ptdemog "$ADNI_CSV/PTDEMOG.csv" --out-dir "$OUT"
if [ -n "$MATCHED_180" ] && [ -n "$MATCHED_90" ]; then
  python s10_summarize/table_s8_matching_window.py --matched "180=$MATCHED_180" "90=$MATCHED_90" --out-dir "$OUT"
fi
python s10_summarize/figure_upset_iqm.py --iqms "$IQMS" --thresholds "$THRESHOLDS" --strata "$STRATA" \
  --euler "$EULER" --out-dir "$OUT"
python s10_summarize/qc_distributions.py --manifest "$M" --iqms "$IQMS" --thresholds "$THRESHOLDS" --out-dir "$OUT"
echo "Done. Tables (.csv/.md) and figures (.png) are in $OUT."
echo "Table S10 needs the classifier outputs: see s10_summarize/table_s10_fmriprep_drops.py."
