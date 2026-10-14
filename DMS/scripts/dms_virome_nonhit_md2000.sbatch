#!/usr/bin/env bash
#SBATCH --job-name=dms_virome_nonhit
#SBATCH --output=logs/dms_virome_nonhit_%A_%a.out
#SBATCH --error=logs/dms_virome_nonhit_%A_%a.err
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G          # passing pooled run (186 targets) peaked at 60.7G
#SBATCH --partition=cpu
#SBATCH --array=1-16%6     # 6 at a time: each task reads all 16 trimmed FASTQ pairs
# Step 05c: ShapeMapper profiles for the NON-HIT library features (background for step 07),
# pooled 260903 + 260930, --min-depth 2000 - the same settings as the passing features (05b md2000).
# One array task per chunk of ~160 features (chunks made by scripts/05c_make_nonhit_targets.py).
# Chunks of ~640 failed in ShapeMapper with 'OSError: Argument list too long' (job 944146).
# Reads come from the existing triage BAMs (all reads aligned to the full library), so nothing is
# re-aligned: reads on the chunk's features are pulled from the trimmed FASTQs, then ShapeMapper runs.
# Submit from $DMSROOT:   mkdir -p logs; sbatch scripts/dms_virome_nonhit_md2000.sbatch
# Test one chunk:         sbatch --array=1 scripts/dms_virome_nonhit_md2000.sbatch
# Then the rest:          sbatch --array=2-16%6 scripts/dms_virome_nonhit_md2000.sbatch
set -euo pipefail
shopt -s nullglob

source /apps/ohpc/pub/apps/conda/3/etc/profile.d/conda.sh
conda activate viromelib
export PATH="/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/tools/shapemapper2:$PATH"

DMSROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
TRIM=$DMSROOT/work/02_trim
OUT_930=$DMSROOT/work/04_align/virome/260930       # 260930 triage BAMs
OUT_903=$DMSROOT/work/04_align/virome/combined     # 260903 triage BAMs
NH=$DMSROOT/data/refseqs/virome/nonhit             # from 05c_make_nonhit_targets.py
MOD_IDS="A3455 A3453 A3465 A3442"
CTL_IDS="A3469 A3468 A3422 A3464"

CH=$(printf "%02d" "$SLURM_ARRAY_TASK_ID")
TARGET=$NH/chunk_$CH.safe.fa
FEATS=$NH/chunk_$CH.features.txt
[[ -s $TARGET && -s $FEATS ]] || { echo "missing $TARGET or $FEATS - run 05c_make_nonhit_targets.py" >&2; exit 1; }
REC=$DMSROOT/work/04_align/virome/nonhit/chunk_$CH          # recruited reads for this chunk
SM_OUT=$DMSROOT/work/04_shapemapper/virome/260903-260930/nonhit_md2000
NAME=virome_nonhit_chunk${CH}_260903-260930_md2000
mkdir -p "$REC" "$SM_OUT"
REGIONS=$(tr '\n' ' ' < "$FEATS")

# recruit reads on this chunk's features from each triage BAM (both dates, all 8 libraries)
for id in $MOD_IDS $CTL_IDS; do
  for BAM in "$OUT_930"/260930-*-"$id".triage.sorted.bam "$OUT_903"/260903-*-"$id".triage.sorted.bam; do
    B=$(basename "$BAM" .triage.sorted.bam)
    if [[ -s $REC/${B}_R2.fastq.gz ]]; then echo "skip $B (done)"; continue; fi
    echo "=== $B chunk $CH"
    samtools view "$BAM" $REGIONS | cut -f1 | sort -u > "$REC/$B.readnames.txt"
    echo "    $(wc -l < "$REC/$B.readnames.txt") read pairs"
    seqkit grep -j 8 -f "$REC/$B.readnames.txt" "$TRIM/${B}_R1.insert.fastq.gz" -o "$REC/${B}_R1.fastq.gz"
    seqkit grep -j 8 -f "$REC/$B.readnames.txt" "$TRIM/${B}_R2.insert.fastq.gz" -o "$REC/${B}_R2.fastq.gz"
  done
done

mod_R1=(); mod_R2=(); ctl_R1=(); ctl_R2=()
for id in $MOD_IDS; do mod_R1+=("$REC"/*-"$id"_R1.fastq.gz); mod_R2+=("$REC"/*-"$id"_R2.fastq.gz); done
for id in $CTL_IDS; do ctl_R1+=("$REC"/*-"$id"_R1.fastq.gz); ctl_R2+=("$REC"/*-"$id"_R2.fastq.gz); done
echo "modified: ${#mod_R1[@]}  control: ${#ctl_R1[@]}"     # 8 and 8 (4 libraries x 2 dates)
(( ${#mod_R1[@]} == 8 && ${#ctl_R1[@]} == 8 )) || { echo "wrong file count - stopping" >&2; exit 1; }

shapemapper \
  --name "$NAME" \
  --target "$TARGET" \
  --modified  --R1 "${mod_R1[@]}" --R2 "${mod_R2[@]}" \
  --untreated --R1 "${ctl_R1[@]}" --R2 "${ctl_R2[@]}" \
  --min-depth 2000 \
  --nproc 8 \
  --overwrite \
  --out "$SM_OUT/$NAME"
echo "done chunk $CH: $SM_OUT/$NAME"
