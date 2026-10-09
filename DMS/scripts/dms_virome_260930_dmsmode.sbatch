#!/usr/bin/env bash
#SBATCH --job-name=dms_virome_dmsmode
#SBATCH --output=dms_virome_%j.out
#SBATCH --error=dms_virome_%j.err
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --partition=cpu
set -euo pipefail
shopt -s nullglob

# set up conda here; ~/.bashrc doesn't run in sbatch
source /apps/ohpc/pub/apps/conda/3/etc/profile.d/conda.sh
conda activate viromelib
export PATH="/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/tools/shapemapper2:$PATH"

DMSROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
REF=$DMSROOT/data/refseqs/virome
TRIM=$DMSROOT/work/02_trim
OUT=$DMSROOT/work/04_align/virome/260930
SM_OUT=$DMSROOT/work/04_shapemapper/virome/260930
NAME=virome_Xrn1passing_260930_dmsmode
MOD_IDS="A3455 A3453 A3465 A3442"
CTL_IDS="A3469 A3468 A3422 A3464"

FULL_FA=$REF/pilot_library_20260319.uniqueIDs.fa
IDX=$REF/pilot_library_full_idx
TARGET=$REF/20260903_pilot_library_20260319_Xrn1resistant_passing_nogenomes.safe.fa
mkdir -p "$OUT" "$SM_OUT"

# triage against the full library, keep reads on passing features
[[ -e $IDX.1.bt2 || -e $IDX.1.bt2l ]] || bowtie2-build --threads 8 "$FULL_FA" "$IDX"

for id in $MOD_IDS $CTL_IDS; do
  for R1 in "$TRIM"/260930-*-"$id"_R1.insert.fastq.gz; do
    R2=${R1/_R1.insert.fastq.gz/_R2.insert.fastq.gz}
    BASENAME=$(basename "$R1" _R1.insert.fastq.gz)
    if [[ -s $OUT/${BASENAME}_R2.recruited.fastq.gz ]]; then echo "skip $BASENAME (done)"; continue; fi
    echo "=== triage $BASENAME ==="

    bowtie2 --local -p 8 -x "$IDX" -1 "$R1" -2 "$R2" \
      2> "$OUT/${BASENAME}.triage.bt2.log" \
      | samtools sort -@ 8 -o "$OUT/${BASENAME}.triage.sorted.bam" -
    samtools index "$OUT/${BASENAME}.triage.sorted.bam"

    samtools view "$OUT/${BASENAME}.triage.sorted.bam" \
      $(tr '\n' ' ' < "$REF/20260903passing_features.txt") \
      | cut -f1 | sort -u > "$OUT/${BASENAME}.recruited_readnames.txt"

    seqkit grep -f "$OUT/${BASENAME}.recruited_readnames.txt" "$R1" -o "$OUT/${BASENAME}_R1.recruited.fastq.gz"
    seqkit grep -f "$OUT/${BASENAME}.recruited_readnames.txt" "$R2" -o "$OUT/${BASENAME}_R2.recruited.fastq.gz"
  done
done

# ShapeMapper, 4 replicates pooled per condition
mod_R1=(); mod_R2=(); ctl_R1=(); ctl_R2=()
for id in $MOD_IDS; do
  mod_R1+=("$OUT"/260930-*-"$id"_R1.recruited.fastq.gz)
  mod_R2+=("$OUT"/260930-*-"$id"_R2.recruited.fastq.gz)
done
for id in $CTL_IDS; do
  ctl_R1+=("$OUT"/260930-*-"$id"_R1.recruited.fastq.gz)
  ctl_R2+=("$OUT"/260930-*-"$id"_R2.recruited.fastq.gz)
done
echo "modified: ${#mod_R1[@]}  control: ${#ctl_R1[@]}"     # 4 and 4
(( ${#mod_R1[@]} == 4 && ${#ctl_R1[@]} == 4 )) || { echo "wrong file count - stopping" >&2; exit 1; }

shapemapper \
  --name "$NAME" \
  --target "$TARGET" \
  --modified  --R1 "${mod_R1[@]}" --R2 "${mod_R2[@]}" \
  --untreated --R1 "${ctl_R1[@]}" --R2 "${ctl_R2[@]}" \
  --dms \
  --per-read-histograms \
  --output-parsed-mutations \
  --nproc 8 \
  --overwrite \
  --out "$SM_OUT/$NAME"
