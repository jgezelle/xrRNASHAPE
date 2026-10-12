#!/usr/bin/env bash
#SBATCH --job-name=dms_virome_pooled_md2000_dmsmode
#SBATCH --output=dms_virome_pooled_md2000_dmsmode_%j.out
#SBATCH --error=dms_virome_pooled_md2000_dmsmode_%j.err
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G         # standard pooled peaked 60.7G; --dms used ~1.5x memory on 260930 alone
#SBATCH --partition=cpu
# ShapeMapper on the 8 V2/V3 libraries, pooling reads from 260903 and 260930 for each library.
# 260930 triage outputs are reused from step 05. 260903 triage outputs are reused from
# OUT_903 if present; any missing ones are made here.
# Same as dms_virome_pooled_md2000.sbatch plus --dms (DMS mode: A/C and G/U normalized separately).
# Input for SuperFold --DMS (step 07), which expects ShapeMapper --dms profiles.
# Reuses the triage outputs, so no new alignment is needed.
set -euo pipefail
shopt -s nullglob

source /apps/ohpc/pub/apps/conda/3/etc/profile.d/conda.sh
conda activate viromelib
export PATH="/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/tools/shapemapper2:$PATH"

DMSROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
REF=$DMSROOT/data/refseqs/virome
TRIM=$DMSROOT/work/02_trim
OUT_930=$DMSROOT/work/04_align/virome/260930
OUT_903=$DMSROOT/work/04_align/virome/combined      # where the 260903 triage outputs live
SM_OUT=$DMSROOT/work/04_shapemapper/virome/260903-260930
NAME=virome_Xrn1passing_260903-260930_md2000_dmsmode
MOD_IDS="A3455 A3453 A3465 A3442"
CTL_IDS="A3469 A3468 A3422 A3464"

IDX=$REF/pilot_library_full_idx
TARGET=$REF/20260903_pilot_library_20260319_Xrn1resistant_passing_nogenomes.safe.fa
mkdir -p "$OUT_903" "$SM_OUT"

# triage any 260903 files that don't have recruited reads yet (same settings as step 05)
for id in $MOD_IDS $CTL_IDS; do
  for R1 in "$TRIM"/260903-*-"$id"_R1.insert.fastq.gz; do
    R2=${R1/_R1.insert.fastq.gz/_R2.insert.fastq.gz}
    BASENAME=$(basename "$R1" _R1.insert.fastq.gz)
    if [[ -s $OUT_903/${BASENAME}_R2.recruited.fastq.gz ]]; then echo "skip $BASENAME (done)"; continue; fi
    echo "=== triage $BASENAME ==="
    bowtie2 --local -p 8 -x "$IDX" -1 "$R1" -2 "$R2" \
      2> "$OUT_903/${BASENAME}.triage.bt2.log" \
      | samtools sort -@ 8 -o "$OUT_903/${BASENAME}.triage.sorted.bam" -
    samtools index "$OUT_903/${BASENAME}.triage.sorted.bam"
    samtools view "$OUT_903/${BASENAME}.triage.sorted.bam" \
      $(tr '\n' ' ' < "$REF/20260903passing_features.txt") \
      | cut -f1 | sort -u > "$OUT_903/${BASENAME}.recruited_readnames.txt"
    seqkit grep -f "$OUT_903/${BASENAME}.recruited_readnames.txt" "$R1" -o "$OUT_903/${BASENAME}_R1.recruited.fastq.gz"
    seqkit grep -f "$OUT_903/${BASENAME}.recruited_readnames.txt" "$R2" -o "$OUT_903/${BASENAME}_R2.recruited.fastq.gz"
  done
done

# collect both dates per library
mod_R1=(); mod_R2=(); ctl_R1=(); ctl_R2=()
for id in $MOD_IDS; do
  mod_R1+=("$OUT_930"/260930-*-"$id"_R1.recruited.fastq.gz "$OUT_903"/260903-*-"$id"_R1.recruited.fastq.gz)
  mod_R2+=("$OUT_930"/260930-*-"$id"_R2.recruited.fastq.gz "$OUT_903"/260903-*-"$id"_R2.recruited.fastq.gz)
done
for id in $CTL_IDS; do
  ctl_R1+=("$OUT_930"/260930-*-"$id"_R1.recruited.fastq.gz "$OUT_903"/260903-*-"$id"_R1.recruited.fastq.gz)
  ctl_R2+=("$OUT_930"/260930-*-"$id"_R2.recruited.fastq.gz "$OUT_903"/260903-*-"$id"_R2.recruited.fastq.gz)
done
echo "modified: ${#mod_R1[@]}  control: ${#ctl_R1[@]}"     # 8 and 8 (4 libraries x 2 dates)
printf '  %s\n' "${mod_R1[@]}" "${ctl_R1[@]}"
(( ${#mod_R1[@]} == 8 && ${#ctl_R1[@]} == 8 )) || { echo "wrong file count - stopping" >&2; exit 1; }

shapemapper \
  --name "$NAME" \
  --target "$TARGET" \
  --modified  --R1 "${mod_R1[@]}" --R2 "${mod_R2[@]}" \
  --untreated --R1 "${ctl_R1[@]}" --R2 "${ctl_R2[@]}" \
  --min-depth 2000 \
  --dms \
  --per-read-histograms \
  --output-parsed-mutations \
  --nproc 8 \
  --overwrite \
  --out "$SM_OUT/$NAME"
