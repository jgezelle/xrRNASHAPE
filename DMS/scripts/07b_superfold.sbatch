#!/usr/bin/env bash
#SBATCH --job-name=superfold
#SBATCH --output=logs/superfold_%A_%a.out
#SBATCH --error=logs/superfold_%A_%a.err
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --partition=cpu
#SBATCH --array=1-186%30
# Step 07b: SuperFold on each RNA's .map file (one array task per RNA, 30 at a time).
# Input:  $S07/maps/<rna>.map and $S07/rnas.txt from step 07a.
# Output: $S07/superfold/<rna>/results/ (shannon_*.txt, merged_*.dp, merged_*.ct, *.pdf, regions/)
# Submit from $DMSROOT (the array size must equal the number of lines in rnas.txt):
#   mkdir -p logs
#   sbatch --array=1-$(wc -l < $S07/rnas.txt)%30 scripts/07b_superfold.sbatch
#   test, first 2 RNAs:  sbatch --array=1-2 scripts/07b_superfold.sbatch
set -euo pipefail

DMSROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
S07=${S07_DIR:-$DMSROOT/work/07_superfold/virome/260903-260930/md2000}   # other folder: sbatch --export=ALL,S07_DIR=<absolute path>
SF_DIR=/groups/as6282_gp/scratch_bkup/jgg2144/Superfold     # git clone of Weeks-UNC/Superfold
SF_ENV=superfold        # python 2.7 + numpy + matplotlib
RS_ENV=rnastruct        # RNAstructure 6.5 (Fold, partition, ProbabilityPlot)

source /apps/ohpc/pub/apps/conda/3/etc/profile.d/conda.sh
RS_PREFIX=$(conda env list | awk -v e="$RS_ENV" '$1 == e {print $NF}')
[[ -x $RS_PREFIX/bin/partition ]] || { echo "partition not found in conda env $RS_ENV" >&2; exit 1; }
conda activate "$SF_ENV"
export PATH=$RS_PREFIX/bin:$PATH
export DATAPATH=$RS_PREFIX/share/rnastructure/data_tables
export MPLBACKEND=Agg     # no display on compute nodes

RNA=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$S07/rnas.txt")
[[ -n $RNA ]] || { echo "no RNA on line $SLURM_ARRAY_TASK_ID of rnas.txt" >&2; exit 1; }
RUN=$S07/superfold/$RNA
mkdir -p "$RUN"
cp "$S07/maps/$RNA.map" "$RUN/"
cd "$RUN"           # SuperFold writes partition_*/, fold_*/ and results/ in the current folder
echo "$(date)  $RNA  ($(wc -l < "$RNA.map") nt)"

# default (SHAPE-style) restraints: A/C DMS reactivities, G/U = -999 (see step 07 in viromelib_DMS.md)
# SuperFold's last step (low-SHAPE/low-entropy regions + figures) can crash with
# "IndexError: list index out of range" in cullTransitions when an RNA has no low-SHAPE stretch
# (common with G/U masked). Entropy, pair probabilities and structure are written before that, so
# the run counts as usable if those three files exist; 07c computes the regions itself.
set +e
python "$SF_DIR/Superfold.py" "$RNA.map" --np "$SLURM_CPUS_PER_TASK" --noPVclient
SF_EXIT=$?
set -e
for f in shannon merged; do
  ls results/${f}_*.* >/dev/null 2>&1 || { echo "SuperFold failed for $RNA (no ${f} output; exit $SF_EXIT)" >&2; exit 1; }
done
ls results/merged_*.dp results/merged_*.ct >/dev/null || { echo "no merged .dp/.ct for $RNA" >&2; exit 1; }
if [[ $SF_EXIT -eq 0 ]]; then STATUS=ok; else STATUS=regions_step_failed; fi
echo -e "status\t$STATUS\nsuperfold_exit\t$SF_EXIT" > results/superfold_status.txt
rm -rf partition_* fold_*      # large intermediates; results/ keeps everything needed
echo "$(date)  done $RNA ($STATUS)"
