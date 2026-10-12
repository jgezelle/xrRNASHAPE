# DMS-MaP of the virome library

Draft 1, Oct 7, 2026. Updated as the pipeline runs.

The work is split across two repos:

- **viromelib** (`xrrna_seq/viromelib`) runs steps 01-03: download and link. The scripts handle the
  whole sequencing run, which also had a scnv sample.
  - `scripts/`: `config_20260930.sh`, `01_filter_manifest.sh`, `02_download.sh(.sbatch)`, `03_link_raw.sh`
  - `data/metadata/`, `data/manifests/`: sample sheet and manifests
  - `workflows/viromelib_DMS.md`: a short pointer to this doc
- **DMS** (`xrRNASHAPE/DMS`) runs step 04 onward: trim, triage, ShapeMapper and analysis.
  - `workflows/viromelib_DMS.md`: this doc
  - `scripts/`:
    - `dms_virome_260930.sbatch`: step 05, 260930 only
    - `dms_virome_260930_dmsmode.sbatch`: step 05 with `--dms`
    - `dms_virome_pooled.sbatch`: step 05b, 260903 + 260930
    - `dms_virome_pooled_md2000.sbatch`: step 05b with `--min-depth 2000` (working cutoff)
  - `work/01_raw` (links made by step 03) through `work/04_shapemapper`

Step 03 is the handoff between them: it links the DMS samples into `DMS/work/01_raw`.

- Raw data: `/groups/as6282_gp/data_bkup/jgg2144/20260930_Aviti_150x150_DMS-virome-scnv`
- Run log: `README_20260930.md` (in the raw data dir, linked in `viromelib/data/manifests/`)
- Sample metadata: `samples20260930.xlsx`, `metadata20260903.xlsx`

## Samples

4 replicates per condition: V2 and V3 of r0367 (DMS 6/26) and r0328 (DMS 7/9).

```bash
MOD_IDS="A3455 A3453 A3465 A3442"   # DMS (m)
CTL_IDS="A3469 A3468 A3422 A3464"   # ethanol (c)
```

The same 8 libraries (same barcodes) were also sequenced in 20260903, under different replicate
numbers in the link names. V1 was dropped this time. Step 05 uses 260930 only; step 05b pools both
runs for each library, matched by A-ID.

---

## 01. Filter the manifest (login node)

```bash
S=/groups/as6282_gp/scratch_bkup/jgg2144/xrrna_seq/viromelib/scripts
C=$S/config_20260930.sh
# chmod +x $S/*.sh       # one-time only
$S/01_filter_manifest.sh $C          # expect 27 lines
```

## 02. Download (sbatch)

```bash
cd /groups/as6282_gp/data_bkup/jgg2144/20260930_Aviti_150x150_DMS-virome-scnv
sbatch -J dl_260930 $S/02_download.sbatch $C
squeue -u $USER
tail -f dl_<jobid>.out       # Ctrl-C to stop watching (this run: dl_835671.out)
```

Check:
```bash
cat failed.log                            # should be empty
find . -name "*_R1.fastq.gz" | wc -l      # 9
du -sh ngs_data                           # 19G
```

## 03. Link (login node)

```bash
DRY_RUN=1 $S/03_link_raw.sh $C
$S/03_link_raw.sh $C
ls /groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS/work/01_raw/260930-* | wc -l   # 16
```

Done Oct 7. (A3480, the scnv sample from this run, goes to `viromelib/work/01_raw` instead.)

---

## Setup for 04 onward

```bash
DMSROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
REF=$DMSROOT/data/refseqs/virome
RAW=$DMSROOT/work/01_raw
TRIM=$DMSROOT/work/02_trim
MOD_IDS="A3455 A3453 A3465 A3442"
CTL_IDS="A3469 A3468 A3422 A3464"
```

## 04. Trim (compute node)

```bash
srun --pty -t 06:00:00 -c 8 --mem=16G --chdir=$DMSROOT /bin/bash -l
conda activate viromelib
# set the variables from "Setup" again in this shell
```

```bash
mkdir -p "$TRIM/logs"
cd "$TRIM"
shopt -s nullglob

LEAD5=GGATTAATATAAT
END3=AAAGAAACAACAACAACAAC
LEAD5_RC=ATTATATTAATCC
END3_RC=GTTGTTGTTGTTGTTTCTTT
I7_ADAPTER=AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC
I7_ADAPTER_RC=GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT
I5_ADAPTER=ACACTCTTTCCCTACACGACGCTCTTCCGATCT
I5_ADAPTER_RC=AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT

for id in $MOD_IDS $CTL_IDS; do
  for R1 in "$RAW"/260930-*-"$id"_R1.fastq.gz; do
    R2=${R1/_R1.fastq.gz/_R2.fastq.gz}
    BASENAME=$(basename "$R1" _R1.fastq.gz)
    if [[ -s $TRIM/${BASENAME}_R2.insert.fastq.gz ]]; then echo "skip $BASENAME (done)"; continue; fi
    echo "=== $BASENAME ==="

    # pass 1: cloning handles
    cutadapt -j 8 \
      -g "^${LEAD5}" -G "^${END3_RC}" \
      -a "${END3}" -A "${LEAD5_RC}" \
      -m 20 --pair-filter=any \
      -o "$TRIM/${BASENAME}_R1.pass1.fastq.gz" -p "$TRIM/${BASENAME}_R2.pass1.fastq.gz" \
      "$R1" "$R2" > "$TRIM/logs/${BASENAME}.cutadapt.pass1.txt"

    # pass 2: i5/i7 adapters, both orientations, both reads
    cutadapt -j 8 \
      -a "$I7_ADAPTER" -a "$I7_ADAPTER_RC" -a "$I5_ADAPTER" -a "$I5_ADAPTER_RC" \
      -A "$I7_ADAPTER" -A "$I7_ADAPTER_RC" -A "$I5_ADAPTER" -A "$I5_ADAPTER_RC" \
      -m 20 --pair-filter=any \
      -o "$TRIM/${BASENAME}_R1.insert.fastq.gz" -p "$TRIM/${BASENAME}_R2.insert.fastq.gz" \
      "$TRIM/${BASENAME}_R1.pass1.fastq.gz" "$TRIM/${BASENAME}_R2.pass1.fastq.gz" \
      > "$TRIM/logs/${BASENAME}.cutadapt.pass2.txt"

    rm "$TRIM/${BASENAME}_R1.pass1.fastq.gz" "$TRIM/${BASENAME}_R2.pass1.fastq.gz"
  done
done
ls "$TRIM"/260930-*_R1.insert.fastq.gz | wc -l   # 8
```

Then QC, in the same srun shell (same layout as `work/03_qc/260903`):
```bash
cd $DMSROOT
mkdir -p work/03_qc/260930
fastqc -t 8 -o work/03_qc/260930 work/02_trim/260930-*.insert.fastq.gz
multiqc -o work/03_qc/260930 work/03_qc/260930   # check R2 adapter content in multiqc_report.html
exit                                             # frees the node
```

Done Oct 8. Pass 1 kept 98-99% of pairs in every sample. Read depth came in under the 30M per
sample requested, and unevenly (raw pairs):

```
A3453 m 32.0M   A3455 m 15.6M   A3442 m 9.4M   A3465 m 9.0M
A3422 c  8.9M   A3464 c  8.5M   A3469 c 7.8M   A3468 c 6.4M
```

About 98M pairs total (66M DMS, 32M control). To see what was kept after both passes:
```bash
cd $TRIM/logs
for f in 260930-*.cutadapt.pass1.txt; do
  s=${f%.cutadapt.pass1.txt}
  raw=$(awk '/Total read pairs processed/{gsub(",","",$NF); print $NF}' "$f")
  p2=$(awk '/Pairs written/{gsub(",","",$5); print $5}' "$s.cutadapt.pass2.txt")
  printf "%-28s %12s %12s %6.1f%%\n" "$s" "$raw" "$p2" "$(awk -v a=$p2 -v b=$raw 'BEGIN{print 100*a/b}')"
done
```

## 05. Triage, recruit, ShapeMapper (sbatch)

Gives a reactivity profile (`*_profile.txt`) for each hit RNA. Reads are first aligned to the full
pilot library so cross-mapping resolves, then only reads on Xrn1-passing features go to ShapeMapper.

The script is saved at `$DMSROOT/scripts/dms_virome_260930.sbatch` (contents below). Submit from
the login node, from `$DMSROOT`, so the logs land there:
```bash
cd /groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
sbatch scripts/dms_virome_260930.sbatch
tail -f dms_virome_<jobid>.out      # this run: dms_virome_838456.out
```
The log should show `=== triage ... ===` for each of the 8 samples, then `modified: 4  control: 4`
before ShapeMapper starts.

```bash
#!/usr/bin/env bash
#SBATCH --job-name=dms_virome
#SBATCH --output=dms_virome_%j.out
#SBATCH --error=dms_virome_%j.err
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G          # peaks: 31.4G standard, 47.0G with --dms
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
NAME=virome_Xrn1passing_260930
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
  --per-read-histograms \
  --output-parsed-mutations \
  --nproc 8 \
  --overwrite \
  --out "$SM_OUT/$NAME"
```

## 05b. Pooled with 260903 (sbatch)

The 260930 run alone is short on depth, especially for the controls. The same 8 libraries
(same A-IDs) were sequenced in 260903, so this pools both runs for each library. V1 stays out.
Script: `$DMSROOT/scripts/dms_virome_pooled.sbatch`. It reuses the 260930 triage from step 05 and the
260903 triage in `work/04_align/virome/combined` (making any that are missing). Then it runs ShapeMapper
with 8 modified and 8 control files. Output: `work/04_shapemapper/virome/260903-260930/`.

```bash
cd /groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
sbatch scripts/dms_virome_pooled.sbatch
```

Ran Oct 9: job 843522, 3h19m, peak 60.7G (raised to 96G in the script). Pairing confirmed in the log:
each A-ID with one 260930 and one 260903 file. ShapeMapper flagged 154 RNAs (down from 168 with
260930 alone; 14 now pass, none newly fail). Controls are still the limiting side.
Coverage, pooled vs 260930 alone (`coverage_930_vs_pooled.png`). RNAs with >=50% of nts at depth in
both conditions: 79 vs 49 at 5,000; 134 vs 102 at 2,000; 157 vs 139 at 1,000. Median depth per RNA
went up about 1.7x on both sides.

**Working depth cutoff: 2,000** (chosen Oct 9). ShapeMapper only normalizes positions above its
`--min-depth` (default 5,000), so the pooled run is repeated with `--min-depth 2000`:
`scripts/dms_virome_pooled_md2000.sbatch` -> `work/04_shapemapper/virome/260903-260930/virome_Xrn1passing_260903-260930_md2000`.
Working set for 06: RNAs with >=50% of nts at depth >=2,000 in both conditions (134 of 186).
```bash
cd /groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
sbatch scripts/dms_virome_pooled_md2000.sbatch
tail -f dms_virome_pooled_md2000_<jobid>.out
```

## 06. Analysis of the profiles (not started)

- Can the hit-RNA profiles be sorted into clusters?
- Can the Infernal CM classes be combined with reactivity clustering?
- Supplementary: replicate correlation. Run ShapeMapper on each m/c pair separately (r0367 V2:
  A3455+A3469, V3: A3453+A3468; r0328 V2: A3465+A3422, V3: A3442+A3464), reusing the step 05 triage
  outputs. Then compare reactivities between replicates for well-covered RNAs (scatter for examples,
  correlation heatmap or per-RNA distribution overall).

---

## Notes

- Job IDs / results: 02 download job 835671 (19G); 04 trim done Oct 8 (srun); 05 job 838456 completed Oct 8 (3h15m, peak 31.4G)
- 05 reads recruited to Xrn1-passing features (of raw pairs): A3455 2.6M (17%), A3453 8.4M (26%),
  A3465 2.0M (22%), A3442 2.2M (23%); controls A3469 1.6M (21%), A3468 1.3M (20%), A3422 2.4M (27%),
  A3464 2.3M (27%). Pooled: 15.2M modified, 7.6M control. ShapeMapper flagged 168 RNAs as possible
  poor quality (135 3UTR, 33 intergenic).
- 186/186 targets got a profile. The 168 "poor quality" flags use ShapeMapper's whole-reference
  checks, which don't mean much for a tiled library.
- Mismatch rate in the triage BAMs (samtools stats): DMS 3.2-4.7% (A3453 3.7%), controls 0.6-0.8%.
  All 4 DMS samples are modified. A3453's high FastQC duplication (77%) is not a failed reaction.
- ShapeMapper warned that A/C are much more reactive than G/U. Planned: a second ShapeMapper run with
  `--dms` to compare (`scripts/dms_virome_260930_dmsmode.sbatch`; reuses the triage outputs).
- `--dms` run: job 839895 completed Oct 8 (1h19m, peak 47.0G of 48G; use 64G next time). Output
  `work/04_shapemapper/virome/260930/virome_Xrn1passing_260930_dmsmode`. 179 RNAs flagged: the same
  168 as the standard run plus 11.
- Standard vs `--dms` comparison (Oct 9; `mode_comparison_260930.png`, `mode_comparison_per_rna.tsv`):
  - DMS signal (modified - control rate, well-covered nts): A 3.0%, C 1.4%, U 0.45%, G 0.26% (medians).
  - A/C profiles agree between modes (median r 0.93); G/U don't (r 0.65). `--dms` normalizes G/U
    separately, scaling up a weak signal, and it also counts fewer mutations (G about 80% fewer).
  - Coverage is the main limit, and the control side is what's short. RNAs with >=50% of nts at
    depth in both conditions: 49 at 5,000; 102 at 2,000; 139 at 1,000.
- Later steps from the 260903 run (stall-region checks, spreadsheet merges, ShapeKnots) are in
  `README_DMS_virome_pipeline.md`. Not part of this plan for now.

Things learned on the 260903 run:
- No `--dms` and no `--star-aligner` in ShapeMapper. STAR tanked depth; `--dms` is wrong for this
  four-base reactivity experiment.
- The target FASTA needs headers without `|` (`.safe.fa` + `.namemap.tsv`); `|` crashes ShapeMapper.
- R2 has adapter contamination, hence the i5/i7 trim on both reads. Check MultiQC's adapter curves,
  not just PASS/FAIL.
- Before multi-target ShapeMapper runs, make sure the recursion-limit patch is in `cli.py`:
  `grep -n setrecursionlimit .../shapemapper2-2.3/internals/python/cli.py`
- ShapeMapper's whole-reference PASS/FAIL doesn't mean much for a tiled library.
- Replicate numbers in link names changed between runs; the A-ID at the end of the name is the
  reliable ID.
