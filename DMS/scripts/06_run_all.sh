#!/usr/bin/env bash
# 06_run_all.sh - run the cluster part of step 06 with one command (from the login node).
#   06  whole-RNA clustering          (runs here, seconds)
#   06b stall-window analysis         (runs here, ~1 min)
#   06c Shannon entropy               (submitted as an sbatch job)
# Figures (06d) are drawn locally in R: on your laptop run 06d_fetch_inputs.sh, then 06d_plots.R.
#
# Usage, from anywhere:
#   bash /groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS/scripts/06_run_all.sh          # all windows
#   bash .../06_run_all.sh test     # 06c on 3 windows only (writes entropy_test/)
#
# Edit the paths and env names below if anything moves.
set -euo pipefail

DMSROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
PROF=$DMSROOT/work/04_shapemapper/virome/260903-260930/virome_Xrn1passing_260903-260930_md2000
PEAKS=$DMSROOT/data/123_peaks_annotated20260721-apply-cutoffs20260824.xlsx
VIS=$DMSROOT/work/06_analysis/virome/260903-260930/md2000
PY_ENV=viromelib          # python env (numpy, pandas, scipy, openpyxl)
CONDA_SH=/apps/ohpc/pub/apps/conda/3/etc/profile.d/conda.sh

MODE=${1:-all}
[[ $MODE == all || $MODE == test ]] || { echo "usage: $0 [all|test]" >&2; exit 1; }

cd "$DMSROOT"
source "$CONDA_SH"
mkdir -p "$VIS"

echo "== 06: whole-RNA clustering"
conda activate "$PY_ENV"
python3 scripts/06_cluster_profiles.py --profiles "$PROF" --out "$VIS/clusters" | tee "$VIS/06_clusters.log"

echo "== 06b: stall windows"
python3 scripts/06b_stall_windows.py --profiles "$PROF" --peaks "$PEAKS" --out "$VIS/stall_windows" \
  | tee "$VIS/06b_stall_windows.log"

echo "== 06c: Shannon entropy (sbatch)"
if [[ $MODE == test ]]; then
  JID=$(sbatch --parsable --export=ALL,LIMIT=3 scripts/06c_shannon_entropy.sbatch)
else
  JID=$(sbatch --parsable scripts/06c_shannon_entropy.sbatch)
fi
echo "   submitted 06c as job $JID (log: $DMSROOT/dms_entropy_${JID}.out)"

echo
ENT=entropy; [[ $MODE == test ]] && ENT=entropy_test
echo "Results: $VIS/{clusters,stall_windows,$ENT}"
echo "Check:   squeue -u \$USER   (06c done when job $JID is gone; log dms_entropy_${JID}.out)"
echo
echo "Figures (on your laptop, once 06c has finished):"
echo "  bash 06d_fetch_inputs.sh <user@cluster-login-host> ~/Desktop/viromelib/figures/viromelib_DMS/260903-260930/md2000"
echo "  Rscript 06d_plots.R ~/Desktop/viromelib/figures/viromelib_DMS/260903-260930/md2000"
