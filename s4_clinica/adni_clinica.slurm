#!/usr/bin/env bash

# shellcheck source=/dev/null
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --time=5:00:00
#SBATCH --mem=90G
#SBATCH --mail-type=fail
#SBATCH --job-name=adni2bids
#SBATCH -o ADNI-subID-%j.out-%N
#SBATCH -e ADNI-subID-%j.err-%N

# * Environment
base="${ADNI_BASE:?Set ADNI_BASE (source env_setup.sh)}"
ddir="${base}/LONI_download/sourcedata"
odir="${base}/rawdata"
cdir="${CLINICA_CONVERSION_DIR:-${base}/conversions}"
sdir="${base}/jobs"
ldir="${sdir}/logs"

# * Load conda as a module
module load conda

# * Initiate the virtual environment
conda activate "${PATH_TO_CLIN_ENV:?Set PATH_TO_CLIN_ENV (source env_setup.sh)}"
#module load dcm2niix/1.0.20230411  ## Not needed if using env_clinica provided with repo yml 

# * Run Clinica
clinica \
    convert adni-to-bids \
    -m T1 \
    -m FMRI \
    -m FLAIR \
    -m DWI \
    -m FMAP \
    --subjects_list "${sdir}/sub2convert.txt" \
    "${ddir}" \
    "${cdir}" \
    "${odir}" \
    | tee "${ldir}/adni_clinica_log.txt"

exit

