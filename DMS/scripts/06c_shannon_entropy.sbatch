#!/usr/bin/env bash
#SBATCH --job-name=dms_entropy
#SBATCH --output=dms_entropy_%j.out
#SBATCH --error=dms_entropy_%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --partition=cpu
# Step 06c: Shannon entropy of the stall windows (scripts/06c_shannon_entropy.py).
# Python runs in the viromelib env; partition/ProbabilityPlot come from the RNAstructure env.
# Submit from $DMSROOT:
#   test, 3 windows:  sbatch --export=ALL,LIMIT=3 scripts/06c_shannon_entropy.sbatch
#   all windows:      sbatch scripts/06c_shannon_entropy.sbatch
set -euo pipefail

RS_ENV=rnastruct          # name of the conda env with RNAstructure (check: conda env list)
DMSROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
PROFILES=$DMSROOT/work/04_shapemapper/virome/260903-260930/virome_Xrn1passing_260903-260930_md2000
VIS=$DMSROOT/work/06_analysis/virome/260903-260930/md2000
WINDOWS=$VIS/stall_windows/windows.tsv                     # from step 06b
LIMIT=${LIMIT:-}                                           # set via --export for a test run
OUT=$VIS/entropy${LIMIT:+_test}

source /apps/ohpc/pub/apps/conda/3/etc/profile.d/conda.sh

# RNAstructure env: location, programs, data tables
RS_PREFIX=$(conda env list | awk -v e="$RS_ENV" '$1 == e {print $NF}')
[[ -n $RS_PREFIX && -x $RS_PREFIX/bin/partition ]] || { echo "partition not found in conda env '$RS_ENV'" >&2; exit 1; }
export DATAPATH=$RS_PREFIX/share/rnastructure/data_tables
[[ -d $DATAPATH ]] || { echo "RNAstructure data tables not found at $DATAPATH" >&2; exit 1; }

# use -dms if this RNAstructure's partition supports it, otherwise -sh (as in the ShapeKnots folds)
# (RNAstructure 6.5 partition has no -dms, so this picks shape; Fold and ShapeKnots do have -dms)
PART_HELP=$("$RS_PREFIX/bin/partition" -h 2>&1 || true)
if grep -qi -- '-dms' <<<"$PART_HELP"; then RESTRAINT=dms; else RESTRAINT=shape; fi
echo "RNAstructure: $RS_PREFIX   DATAPATH: $DATAPATH   restraint: $RESTRAINT"

[[ -s $WINDOWS ]] || { echo "Missing $WINDOWS - run step 06b first" >&2; exit 1; }

conda activate viromelib
python3 "$DMSROOT/scripts/06c_shannon_entropy.py" \
  --profiles "$PROFILES" \
  --windows "$WINDOWS" \
  --out "$OUT" \
  --rnastructure-bin "$RS_PREFIX/bin" \
  --restraint "$RESTRAINT" \
  --threads "$SLURM_CPUS_PER_TASK" \
  ${LIMIT:+--limit "$LIMIT"}
