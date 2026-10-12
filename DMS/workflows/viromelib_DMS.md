# DMS-MaP of the virome library

Draft 1, Oct 7, 2026. Last updated Oct 12, 2026 (see "Changes" at the end).

The work is split across two repos:

- **viromelib** (`xrrna_seq/viromelib`) runs steps 01-03: download and link. The scripts handle the
  whole sequencing run, which also had a scnv sample.
  - `scripts/`: `config_20260930.sh`, `01_filter_manifest.sh`, `02_download.sh(.sbatch)`, `03_link_raw.sh`
  - `data/metadata/`, `data/manifests/`: sample sheet and manifests
  - `workflows/viromelib_DMS.md`: a short pointer to this doc
- **DMS** (`xrRNASHAPE/DMS`) runs step 04 onward: trim, triage, ShapeMapper and analysis.
  - `workflows/viromelib_DMS.md`: this doc
  - `workflows/06d_figures.Rmd`: step 06d, figures and report (R Markdown, run on your laptop)
  - `scripts/`:
    - `dms_virome_260930.sbatch`: step 05, 260930 only
    - `dms_virome_260930_dmsmode.sbatch`: step 05 with `--dms`
    - `dms_virome_pooled.sbatch`: step 05b, 260903 + 260930
    - `dms_virome_pooled_md2000.sbatch`: step 05b with `--min-depth 2000` (working cutoff; "md" = minimum depth, see 05b)
    - `dms_virome_pooled_md2000_dmsmode.sbatch`: the same plus `--dms`, input for SuperFold `--DMS` (step 07)
    - `06_cluster_profiles.py`: step 06, clustering (whole RNA)
    - `06b_stall_windows.py`: step 06b, the xrRNA window at each stall site
    - `06c_shannon_entropy.py`: step 06c, Shannon entropy of the stall windows (RNAstructure)
    - `06c_shannon_entropy.sbatch`: runs step 06c
    - `06d_fetch_inputs.sh`: step 06d, downloads the tables for `workflows/06d_figures.Rmd` (laptop)
    - `06_run_all.sh`: runs the cluster part of step 06 (06, 06b, 06c) with one command
  - `work/01_raw` (links made by step 03) through `work/04_shapemapper`; step 06 output in `work/06_analysis` (layout in step 06)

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

**Working depth cutoff: 2,000 reads ("md2000"), chosen Oct 9.**

`md` stands for **minimum depth**, ShapeMapper's `--min-depth`. ShapeMapper only gives a reactivity
to positions with at least that many reads, in both DMS and control. The rest get no value
(`nan`). The default is 5,000. Any file or folder with `md2000` in its name was made from profiles
run with `--min-depth 2000`.

Why 2,000:
- **5,000 (default) leaves too few RNAs.** Even after pooling, only 79 of 186 RNAs have >=50% of
  nts at that depth in both conditions. The control libraries are the limiting side.
- **2,000 keeps 134 RNAs** (+55) and is still precise enough. Counting statistics give a standard
  error of about 0.4 percentage points on the DMS - control difference at 2,000 reads. That's small
  next to the median DMS signal (A 3.0%, C 1.4%; step 05 notes): about 4x the error for C, the
  weaker base. At 5,000 it would be about 6x.
  (Binomial error with the same depth in both conditions, a control rate of 0.7% and a DMS rate
  of control + signal. This is a check added Oct 12; the decision itself was made on the coverage
  counts.)
- **1,000 adds little.** Only 23 more RNAs (157), and the error grows to about 0.5 points (C signal
  about 2.7x the error), so the weakest positions get noisy.

The same 2,000-read cutoff is used throughout step 06:
- whole-RNA working set: >=50% of nts at >=2,000 reads (06)
- stall windows kept: >=70% of the window at >=2,000 reads (06b)
- RNAstructure restraints: A/C at >=2,000 reads only (06c)

Script: `scripts/dms_virome_pooled_md2000.sbatch`, the same as `dms_virome_pooled.sbatch` plus
`--min-depth 2000`. Output: `work/04_shapemapper/virome/260903-260930/virome_Xrn1passing_260903-260930_md2000`.
Working set for 06: 134 of 186 RNAs.
```bash
cd /groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
sbatch scripts/dms_virome_pooled_md2000.sbatch
tail -f dms_virome_pooled_md2000_<jobid>.out
```

## 06. Cluster the profiles

Step 06 has four parts. 06, 06b and 06c are Python scripts that run on the cluster and write
tables. 06d draws every figure from those tables in R, **locally on your laptop**, as .svg and .pdf.
The scripts are in `$DMSROOT/scripts/` (tracked in git); each Python script prints its full method
with `-h`.

**On the cluster, one command** (from the login node; it sets the paths and conda env itself):

```bash
bash /groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS/scripts/06_run_all.sh test   # 06c on 3 windows
bash /groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS/scripts/06_run_all.sh        # everything
```

It runs 06 and 06b right away and submits 06c as an sbatch job. Paths and the env name
(`PY_ENV=viromelib`) are at the top of `06_run_all.sh`. One-time setup first: the RNAstructure env
name in `06c_shannon_entropy.sbatch`.

**Then on your laptop**, once 06c has finished (see 06d):

```bash
```
open workflows/06d_figures.Rmd in RStudio -> Knit   (downloads the tables, draws the figures, writes the report)
```

**Where the results go.** Step 06 has its own folder, mirroring step 04 (input dates, then the
ShapeMapper minimum depth, `md2000` = `--min-depth 2000`, see 05b):

```
DMS/work/
├── 04_shapemapper/virome/260903-260930/virome_Xrn1passing_260903-260930_md2000/   <- input profiles (05b)
└── 06_analysis/virome/260903-260930/md2000/
    ├── clusters/        06   whole-RNA clustering
    ├── stall_windows/   06b  stall-site windows
    ├── entropy_test/    06c  test run (3 windows)
    ├── entropy/         06c  all windows
    └── 06_clusters.log, 06b_stall_windows.log
```

On the laptop, 06d keeps the same layout under
`~/Desktop/viromelib/figures/viromelib_DMS/260903-260930/md2000/`, with a `figures/` folder added
inside each step folder.

If you rerun with other profiles (another date or depth cutoff), change `PROF` and `VIS` at the top
of `06_run_all.sh`, `PROFILES` and `VIS` in `06c_shannon_entropy.sbatch`, and `VIS` in
`06d_fetch_inputs.sh`, following the same `<dates>/md<depth>` pattern.

The same steps by hand:

```bash
cd /groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
conda activate viromelib
PROF=work/04_shapemapper/virome/260903-260930/virome_Xrn1passing_260903-260930_md2000
VIS=work/06_analysis/virome/260903-260930/md2000

python3 scripts/06_cluster_profiles.py --profiles $PROF --out $VIS/clusters            # 06: whole RNAs
python3 scripts/06b_stall_windows.py --profiles $PROF \
  --peaks data/123_peaks_annotated20260721-apply-cutoffs20260824.xlsx \
  --out $VIS/stall_windows                                                              # 06b: stall windows
sbatch --export=ALL,LIMIT=3 scripts/06c_shannon_entropy.sbatch                          # 06c: test
sbatch scripts/06c_shannon_entropy.sbatch                                               # 06c: all windows
```

06 and 06b take seconds to a minute, so the login node is fine. 06c needs 06b's `windows.tsv`.
Details for each part follow.


Script: `$DMSROOT/scripts/06_cluster_profiles.py`. It runs in seconds, so the login node is fine.
It needs numpy, pandas and scipy (check with
`python3 -c "import numpy, pandas, scipy"` in the viromelib env). Run
`python3 06_cluster_profiles.py -h` for the full description.

```bash
cd /groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
conda activate viromelib
python3 scripts/06_cluster_profiles.py \
  --profiles work/04_shapemapper/virome/260903-260930/virome_Xrn1passing_260903-260930_md2000 \
  --out work/06_analysis/virome/260903-260930/md2000/clusters
```

How it works:
1. **Working set.** RNAs with >=50% of nucleotides at >=2,000 reads in both DMS and control
   (`--min-depth`, `--min-frac`).
2. **Features.** Each RNA's A/C reactivities (HQ positions) are summarized into 6 numbers. G/U are
   left out because their signal is 5-10x weaker. The RNAs differ in sequence and length, so their
   profiles can't be compared position by position; these features describe each RNA regardless of
   length.
   - `mean_rate`: mean DMS minus control mutation rate (absolute signal)
   - `gini`: how unevenly reactivity is spread; higher = more structured (as in DMS-MaPseq)
   - `frac_high`, `frac_low`: fraction of A/C above 0.85 / below 0.40 normalized reactivity
   - `log2_A_over_C`: A vs C reactivity
   - `lag1_corr`: whether reactive and protected positions come in runs along the RNA
3. **Clustering.** Features are z-scored, then clustered hierarchically (Ward). The number of
   clusters is the one with the best silhouette score (2-8), unless set with `--k`.
4. **CM classes (optional).** `--cm-table rna_cm.tsv` (columns `rna`, `cm_class`) adds a CM class x
   cluster table. Still to build from the peak spreadsheet's `.cm_hit` columns + the `.namemap.tsv`.

Outputs: `working_set.tsv`, `clusters.tsv` (features + cluster for each RNA), `cluster_summary.tsv`,
`silhouette.tsv`, `pca_scores.tsv`, `pca_loadings.tsv`, `pca_variance.tsv`, `features_zscored.tsv`,
`run_info.txt`. Figures (06d): `clusters/figures/clusters_pca`, `clusters_heatmap`.

**First result (Oct 12, md2000 profiles): 134 RNAs in the working set, best k = 2, but the clusters
are weak** (silhouette 0.29; 0.25-0.5 counts as weak). Most of the variation (PC1, 64%) is one axis:
structured-looking (high gini, many protected A/C) vs open-looking (high signal, many reactive A/C).
The RNAs spread along that axis rather than forming separate groups, and k = 2 just cuts it in two.
- Cluster 1 (49 RNAs): more reactive, less structured-looking
- Cluster 2 (85 RNAs): more protected, more structured-looking
- Not driven by coverage (features vs fraction covered: |r| <= 0.11).
- Partly related to length (gini vs length r = -0.28). The features average over the whole
  reference, which often extends well past the ~70-80 nt xrRNA, so flanking sequence dilutes the
  signal. Step 06b restricts the analysis to the region at each Xrn1 stall site.

Next:
- Within each CM family, align RNAs with Infernal `cmalign` so reactivities can be compared
  position by position. This is the direct way to combine CM classes with reactivity.
- Supplementary: replicate correlation. Run ShapeMapper on each m/c pair separately (r0367 V2:
  A3455+A3469, V3: A3453+A3468; r0328 V2: A3465+A3422, V3: A3442+A3464), reusing the triage
  outputs, and compare replicates for well-covered RNAs.

## 06b. Stall-site windows

Xrn1 stops at the 5' edge of an xrRNA, so the structure should sit at the mapped stall site and
~80 nt downstream. This step takes that window for every passing stall in the peak table.

Script: `$DMSROOT/scripts/06b_stall_windows.py` (about a minute; login node is fine; reading the
.xlsx needs `openpyxl`). `-h` prints the full description.

```bash
cd /groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
conda activate viromelib
python3 scripts/06b_stall_windows.py \
  --profiles work/04_shapemapper/virome/260903-260930/virome_Xrn1passing_260903-260930_md2000 \
  --peaks data/123_peaks_annotated20260721-apply-cutoffs20260824.xlsx \
  --out work/06_analysis/virome/260903-260930/md2000/stall_windows
```

How it works:
1. **Stalls.** Rows with empty `fail_reasons` (271 peaks), matched to profiles by `accession`
   (`|` -> `_`). `stall_position` is a 0-based index into the reference: profile Nucleotide =
   `stall_position` + 1. Checked: `downstream_seq` matches the profile sequence there for all
   peaks (3 that start at the tile edge instead also line up), so no strand flip. Stalls within
   10 nt in the same RNA are merged (`--merge-within`); other multi-stall RNAs have stalls >= 62 nt
   apart (likely tandem xrRNAs) and each gets its own window.
2. **Window.** Stall to +80 nt (`--upstream 0 --downstream 80`, 81 nt). Kept if >= 70% of
   positions have >= 2,000 reads in DMS and control (`--min-window-cov`, `--min-depth`).
   The CM hits support this window: they start at the stall (median -1 to +3) and end 41-84 nt
   downstream.
3. **Window vs rest of RNA.** Same 6 features as step 06, inside the window vs outside it in the
   same RNA (paired Wilcoxon).
4. **Landscape.** Normalized A/C reactivity at each offset from the stall, smoothed over 5 nt
   (`--smooth`). Windows are compared by correlation of their landscapes and clustered
   (average linkage).
5. **CM class.** Best (lowest E-value) Infernal hit among the window's peak rows (`*.cm_hit`
   columns are E-values). Tested directly: are windows of one CM class more similar to each other
   than random windows? (permutation test, `cm_similarity.tsv`; independent of the clustering).
   Pairs of windows from the same RNA are left out, so tandem xrRNAs in one virus don't count.
6. **Taxonomy.** The same test by viral genus and family (from the peak table's `genus`/`family`
   columns), for the windows without a CM hit and for all windows (`taxon_similarity.tsv`, with
   Benjamini-Hochberg q-values). 'Unannotated' is skipped; a group needs >= 3 windows from >= 2
   RNAs. Some `genus` values are subfamilies (e.g. Comovirinae); they're used as given.

Outputs: `windows.tsv` (every window, kept or not and why), `window_features.tsv`,
`window_vs_outside.tsv`, `landscapes.tsv`, `window_clusters.tsv` (with `tree_order`, the heatmap row
order), `cm_vs_cluster.tsv`, `cm_similarity.tsv`, `taxon_similarity.tsv`, `run_info.txt`.
Figures (06d): `stall_windows/figures/window_vs_outside`, `landscape_heatmap`, `cluster_landscapes`,
`cm_landscapes`, `taxon_landscapes`.

**Results (Oct 12, md2000 profiles):** 228 distinct stall windows in 186 RNAs; 153 windows in
126 RNAs pass coverage. CM classes of kept windows: none 99, Class 1b 24, Class 1a 17, cl3 9, cl4 4.
- **The stall windows look more structured than the rest of their RNA.** More protected A/C
  (`frac_low` higher in 79% of windows, p = 1e-14), higher gini (71%, p = 2e-10), lower DMS signal
  (p = 4e-11). This supports both the stall mapping and the DMS data.
- **Windows of the same CM class share a reactivity pattern** (`cm_landscapes`):

  | CM class | Windows (RNAs) | Shared-pattern p |
  |---|---|---|
  | Class 1b | 24 (13) | 0.0005 |
  | cl3 | 9 (9) | 0.0005 |
  | Class 1a | 17 (13) | 0.006 |
  | cl4 | 4 (4) | 0.07 (too few) |
  | none | 99 (91) | 0.29 |

  Class 1b has a strongly reactive stretch ~5-9 nt after the stall; 15 of its 24 windows group
  together in the heatmap (cluster 1, Fisher p = 1e-7). The windows without a CM hit don't
  resemble each other, consistent with a mix of different or new structure types.
- **Among windows without a CM hit, some genera share a pattern** (`taxon_landscapes`).
  Sinaivirus is the strongest: 7 windows from 7 viruses, q = 0.006. Their sequences are no more
  alike than random windows (rough identity ~0.46 vs ~0.42), so this looks like a conserved
  structure with divergent sequence: a candidate xrRNA type that Infernal doesn't model.

  | Genus (no-CM windows) | Windows (RNAs) | p | q |
  |---|---|---|---|
  | Sinaivirus | 7 (7) | 0.0005 | 0.006 |
  | Torradovirus | 3 (3) | 0.004 | 0.02 |
  | Pestivirus | 6 (3) | 0.01 | 0.03 |
  | Betabotoulivirus | 3 (3) | 0.03 | 0.08 |
  | others (7 genera) | | > 0.07 | > 0.15 |

  At family level the signal mostly disappears (families are too broad), except Sinhaliviridae,
  which is just the Sinaivirus windows. Across all windows, Polerovirus, Pegivirus and Flaviviridae
  also share patterns, largely through their CM-hit windows.
- **No clear clusters overall** (best silhouette 0.13). The clusters order the heatmap; the
  CM-class test above is the result to rely on.

Next:
- Sinaivirus (and Torradovirus, Pestivirus) no-CM windows: align them (e.g. LocARNA, or a
  structure-aware alignment guided by the DMS data) and check for covariation. That is the step
  toward a new CM.
- Look at the no-CM-hit windows that group near a CM class in the heatmap: candidates for that
  structure type without a CM hit.
- Within each CM class, align windows with `cmalign` for an exact position-by-position comparison.
- Optionally widen the window (e.g. `--downstream 90`): Class 1b hits reach ~84 nt.

## 06c. Shannon entropy of the stall windows

Question: are the windows with a CM hit more confidently folded than the windows without one?
Shannon entropy per nucleotide, S_i = -sum_j p_ij log10 p_ij (Siegfried et al. 2014), measures how
spread out a nucleotide's pairing options are across the folding ensemble. Low entropy = one
well-defined pairing state. Low reactivity + low entropy = a confidently folded region.

Script: `$DMSROOT/scripts/06c_shannon_entropy.py`. Input: the kept windows from 06b
(`windows.tsv`). For each window it folds the window plus 20 nt on each side (`--flank`) with
RNAstructure `partition` twice, first sequence-only and then with the DMS reactivities as
restraints. Restraints are A/C normalized reactivity at >= 2,000 reads, and -999 everywhere else.
`ProbabilityPlot -t` gives the pair probabilities, and entropy is averaged over the window (the
flank is not counted). It then compares CM-hit and no-hit windows (Mann-Whitney), and correlates
entropy with reactivity inside each window.

**Not yet run on real data.** The workflow and the entropy math were tested with stand-in
programs, since RNAstructure isn't available outside the cluster. So run the 3-window test first.

Runs as an sbatch job. Python runs in the viromelib env (pandas, scipy);
`partition` and `ProbabilityPlot` come from the RNAstructure env (`RS_ENV`, check the name with
`conda env list`). The job uses `-dms` if this RNAstructure's `partition` supports it, otherwise
`-sh`; the log says which. Saved as `$DMSROOT/scripts/06c_shannon_entropy.sbatch`:

```bash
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
```

Run it from `$DMSROOT`, test first:

```bash
cd /groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
sbatch --export=ALL,LIMIT=3 scripts/06c_shannon_entropy.sbatch    # -> .../entropy_test
cat dms_entropy_<jobid>.out                                         # restraint used, results
head -5 work/06_analysis/virome/260903-260930/md2000/entropy_test/work/*/seq.prob.txt
sbatch scripts/06c_shannon_entropy.sbatch                           # all windows -> .../entropy
```

Test run, Oct 12 (job 860383, 3 windows, all fine): each window folded as stall-20 to stall+100
(e.g. stall 62 -> nts 43-163); 59-67 positions restrained per window (A/C at >=2,000 reads); the DMS
fold lowered mean entropy in all 3 (e.g. 0.18 -> 0.08); within-window entropy-reactivity correlation
-0.10 to -0.47. The restraint type used (`-dms` or SHAPE) is printed on the first lines of
`dms_entropy_<jobid>.out`.

Outputs: `entropy_windows.tsv` (per window: CM class, mean/median entropy for seq and DMS folds,
entropy-reactivity correlation), `entropy_per_nt.tsv`, `entropy_cm_vs_none.tsv`, `work/<window>/`
(inputs, pair probabilities, RNAstructure log), `run_info.txt`. Figures (06d):
`entropy/figures/entropy_by_cm`, `entropy_vs_reactivity`.

How to read entropy: it is low whenever a position's state is certain, whether that is paired
**or** unpaired. It is high when the ensemble is split between alternatives. So low entropy means
"well-defined", not "structured".

**Results (Oct 12, job 861555, all 153 windows, ~8 min).** This run used SHAPE-style restraints
(`-sh`) on the A/C DMS reactivities, because `partition` in RNAstructure 6.5 (`rnastruct` env) has
no DMS option (`partition -h` lists none; `Fold` has `-dms` and `-dmsnt`).

| Fold | CM hit (n=54) median | No hit (n=99) median | Mann-Whitney p |
|---|---|---|---|
| sequence only | 0.184 | 0.130 | 0.002 |
| with DMS | 0.120 | 0.093 | 0.03 |

- **CM-hit windows have higher entropy than no-hit windows.** That's the opposite of the
  starting expectation. The DMS data narrows the gap (p 0.002 -> 0.03) but doesn't reverse it.
- **DMS restraints lower entropy** (median -0.035, lower in 73% of windows). The data narrows the
  ensemble, as expected.
- **Within windows, more reactive positions have lower entropy** (median Spearman rho -0.19).
  Reactive positions get pushed to confidently unpaired, while protected positions stay split
  between possible partners. The starting expectation of a positive correlation was wrong for the
  reason above.

Caveat on the comparison itself: every window here is an Xrn1 stall site. "No CM hit" means no
*known* xrRNA class, not "not an xrRNA", so CM hit vs no hit is a comparison within hits (known vs
unknown classes) and need not differ. The question that matters is stall windows vs background:
(a) the rest of the same RNAs, and (b) library RNAs that were *not* Xrn1 hits. 06c can't answer
either, because it folds only the windows. Step 07 (SuperFold, whole RNAs) is set up for both.

Possible reasons CM hits score higher (not yet tested):
1. `partition` cannot model pseudoknots. The xrRNA fold depends on one, so its ensemble may
   spread over partial folds.
2. No-hit windows may be low-entropy because they are less structured (confidently unpaired), not
   because they are better folded. The fraction of each window predicted paired would separate
   these two cases, and it can be computed from the existing `work/<window>/` pair probabilities
   without refolding.

Note: entropy uses the pairs `ProbabilityPlot -t` writes out. If it leaves out very low-probability
pairs, entropy is slightly underestimated, but equally for all windows.

## 06d. Figures (R Markdown, on your laptop)

All step 06 figures are drawn in R from the tables written by 06, 06b and 06c, so they can be
redrawn or restyled without rerunning the analysis. This runs **locally**, in one R Markdown file:
open `workflows/06d_figures.Rmd` in RStudio and click **Knit**. Knitting:
1. downloads the input tables from the cluster (it runs `scripts/06d_fetch_inputs.sh` for you),
2. draws every figure, saved as `.svg` and `.pdf` in a `figures/` folder inside each step folder,
3. writes the report `workflows/06d_figures.html`: input checklist, each figure, and the statistics
   tables behind them (window vs rest of RNA, CM-class and taxon similarity, entropy CM vs none).
   Code is folded in; click "Code" to show it. The report shows the saved .svg files.

**Files on your laptop**, in the same layout as the DMS repo, under
`~/Desktop/viromelib/figures/viromelib_DMS/`:
- `workflows/06d_figures.Rmd`
- `scripts/06d_fetch_inputs.sh` (the Rmd calls it from `../scripts/`)

**One-time setup:**
- R packages (R >= 4.0; in R or RStudio):
  ```r
  install.packages(c("ggplot2", "svglite", "rmarkdown", "knitr"))
  ```
- An SSH key from your Mac to the cluster, so the download can log in without a password (Knit
  can't type one). Test in Terminal: `ssh jgg2144@hpc.c2b2.columbia.edu "echo ok"` should print
  `ok` without asking for a password. If it asks, run once:
  `ssh-copy-id jgg2144@hpc.c2b2.columbia.edu`

**Options** (the `params:` block at the top of the .Rmd):

| Param | Default | Meaning |
|---|---|---|
| `vis` | `~/Desktop/viromelib/figures/viromelib_DMS/260903-260930/md2000` | local results folder |
| `fetch` | `true` | download/refresh the tables first; `false` = use what's already on disk |
| `host` | `jgg2144@hpc.c2b2.columbia.edu` | cluster address |

If the download fails (e.g. no SSH key yet), knitting stops with the reason. Then either set up the
key, or run `bash scripts/06d_fetch_inputs.sh` in Terminal (it can ask for your password) and knit
with `fetch: false`.

The tables it downloads (~300 KB in total), keeping the folder layout, all under
`$DMSROOT/work/06_analysis/virome/260903-260930/md2000/` on the cluster:

| Folder | Files |
|---|---|
| `clusters/` | `pca_scores.tsv`, `pca_loadings.tsv`, `pca_variance.tsv`, `features_zscored.tsv` |
| `stall_windows/` | `window_features.tsv`, `window_vs_outside.tsv`, `window_clusters.tsv`, `landscapes.tsv`, `cm_similarity.tsv`, `taxon_similarity.tsv` |
| `entropy/` (and `entropy_test/` if present) | `entropy_windows.tsv`, `entropy_cm_vs_none.tsv` |

plus each folder's `run_info.txt`. A report section is skipped (and marked) if any of its files is
missing. If `entropy/` is absent, `entropy_test/` is used.

Figures:

| Folder | Figures | From |
|---|---|---|
| `clusters/figures/` | `clusters_pca`, `clusters_heatmap` | `pca_*.tsv`, `features_zscored.tsv` |
| `stall_windows/figures/` | `window_vs_outside` | `window_features.tsv`, `window_vs_outside.tsv` |
| | `landscape_heatmap`, `cluster_landscapes` | `landscapes.tsv`, `window_clusters.tsv` |
| | `cm_landscapes` | + `cm_similarity.tsv` |
| | `taxon_landscapes` | + `taxon_similarity.tsv` |
| `entropy/figures/` | `entropy_by_cm`, `entropy_vs_reactivity` | `entropy_windows.tsv`, `entropy_cm_vs_none.tsv` |

Colors are fixed per CM class and per cluster (defined in the setup chunk of `06d_figures.Rmd`), so the same
class has the same color in every figure.

## 07. SuperFold (in progress)

Why: 06c folds only the stall window ±20 nt, cannot model pseudoknots, and scores entropy alone.
SuperFold (Weeks lab; Smola et al. 2015, Nat Protoc) is the standard SHAPE-MaP approach. It folds
the whole RNA with the reactivity data (RNAstructure `partition`/`Fold`), computes per-nt Shannon entropy, and reports low-reactivity/low-entropy regions.
Each library RNA is a short tile (~300-550 nt), so each is folded whole. SuperFold is configured
here as its own conda env, separate from RNAvigate. Note: SuperFold itself does not predict
pseudoknots (see below).

**1. One-time setup** (login node). SuperFold needs Python 2.7 and matplotlib, and the RNAstructure
programs on `PATH` plus `DATAPATH`.

```bash
cd /groups/as6282_gp/scratch_bkup/jgg2144
git clone https://github.com/Weeks-UNC/Superfold.git
source /apps/ohpc/pub/apps/conda/3/etc/profile.d/conda.sh
conda create -n superfold -c conda-forge python=2.7 numpy matplotlib
RS=$(conda env list | awk '$1=="rnastruct"{print $NF}')
ls $RS/bin | grep -i -E '^(partition|fold|shapeknots|probabilityplot)$'   # which RNAstructure programs exist
conda activate superfold
export PATH=$RS/bin:$PATH DATAPATH=$RS/share/rnastructure/data_tables
ls Superfold                                     # the script name (case matters)
python Superfold/Superfold.py --help > Superfold_help.txt 2>&1; cat Superfold_help.txt
```

**Setup result (Oct 12).** The `superfold` env works. SuperFold is at
`/groups/as6282_gp/scratch_bkup/jgg2144/Superfold` (outside the DMS repo); the script is
`Superfold/Superfold.py`. Notes from `--help` and its source:
- `--DMS` is for profiles from ShapeMapper **with `--dms`**. It passes `-dmsnt` to RNAstructure
  `partition`/`Fold` (nucleotide-specific DMS restraints, all four bases). Without `--DMS` it uses
  SHAPE restraints (`-sh`, slope 1.8, intercept -0.6).
- RNAstructure to use: the `rnastruct` conda env, **version 6.5** (June 2024). Its `Fold` has `-dms`
  and `-dmsnt`; its `partition -h` lists no DMS option, so whether `partition` accepts `-dmsnt` is
  tested before running SuperFold `--DMS` (test below). The build in `~/tools/RNAstructure` is **5.8.1** (2016), too old (no DMS options), and
  should not be used.
- RNAstructure is found via `PATH` and `DATAPATH` (`Fold`, `partition`, `ProbabilityPlot`).
- SuperFold does **not** predict pseudoknots itself (no ShapeKnots call); it only adds pairs given in
  `--pkRegion`. Pseudoknots would be a separate ShapeKnots run.
- RNAs shorter than ~1,400 nt are folded as one window, so each library tile is folded whole.
- Use `--noPVclient` on the cluster (otherwise it tries to draw structures through a web service).
- Outputs, in `results/`: `shannon_<name>.txt` (per-nt entropy), `merged_<name>.dp` (pair
  probabilities), `merged_<name>.ct` (structure), `shannonShape_<name>.pdf`, `arcPlot_<name>.pdf`,
  and the low-SHAPE/low-entropy regions (51-nt median windows, both below their medians, >=40 nt)
  in the log and `regions/`.

**Profiles for SuperFold (decided Oct 12):** SuperFold `--DMS` expects ShapeMapper `--dms`
normalization (A/C and G/U normalized separately), and the md2000 profiles were run without it. So
the pooled md2000 run is repeated with `--dms`, reusing the triage outputs:

```bash
cd /groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
sbatch scripts/dms_virome_pooled_md2000_dmsmode.sbatch
```
Output: `work/04_shapemapper/virome/260903-260930/virome_Xrn1passing_260903-260930_md2000_dmsmode`.

**Check before relying on `--DMS`:** does RNAstructure 6.5 `partition` accept `-dmsnt`? (SuperFold
passes it to both `partition` and `Fold`.) Quick test on a toy RNA:
```bash
source /apps/ohpc/pub/apps/conda/3/etc/profile.d/conda.sh; conda activate superfold
RS=$(conda env list | awk '$1=="rnastruct"{print $NF}')
export PATH=$RS/bin:$PATH DATAPATH=$RS/share/rnastructure/data_tables
cd $(mktemp -d)
printf ';\ntest\nGGGGAAACCCCAAAAGGGGAAACCCC1\n' > t.seq
printf '5 1.5\n6 1.2\n7 0.9\n' > t.shape
partition t.seq t.pfs -dmsnt t.shape && echo PARTITION_DMSNT_OK
Fold t.seq t.ct -dmsnt t.shape && echo FOLD_DMSNT_OK
```

Result with RNAstructure 6.5 (Oct 12): `Fold` accepts `-dmsnt`; `partition` prints
**"Flag -dmsnt does not exist."** but still exits 0 (so the `&& echo OK` is misleading; read the
message). With 6.5, SuperFold `--DMS` would therefore not apply the DMS data in `partition`, which is
the step that gives the pair probabilities and entropy. Next: test RNAstructure 6.6 (bioconda) in
its own env, `rnastruct66`:
```bash
conda create -n rnastruct66 -c bioconda -c conda-forge rnastructure=6.6
RS66=$(conda env list | awk '$1=="rnastruct66"{print $NF}')
$RS66/bin/partition -v
$RS66/bin/partition -h 2>&1 | grep -i dms
```

**2. Inputs, run, and window summary:** scripts to follow. Plan:
- one `.map` per RNA from the md2000 profiles at >=2,000 reads (low-depth positions -999)
- SuperFold on each RNA as an sbatch job
- main comparison, all stall windows (XR hits, with or without a CM hit) vs background:
  1. the rest of the same RNA (paired), and
  2. library RNAs not reported as Xrn1 hits. These have no profiles yet: step 05 kept only reads on
     passing features. Needs a ShapeMapper run on non-passing features from the same triage reads.
- per window: mean entropy, mean reactivity, overlap with SuperFold's low-reactivity/low-entropy
  regions; CM class (known class vs none) as a secondary split only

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

## Changes

- **Oct 12: step 06 results folder renamed.** It was `work/05_data_vis/virome/260903-260930_md2000`.
  That didn't match step 04's layout (dates as a folder, depth cutoff below it), and `05_data_vis`
  wrongly suggested figures only, when step 06 mostly writes analysis tables. It's now
  `work/06_analysis/virome/260903-260930/md2000` (layout in step 06). All scripts and this doc use
  the new path. Results made before the change (06, 06b, 06c test) were moved once, before the 06c full run:
  ```bash
  cd /groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
  mkdir -p work/06_analysis/virome/260903-260930
  mv work/05_data_vis/virome/260903-260930_md2000 work/06_analysis/virome/260903-260930/md2000
  rmdir work/05_data_vis/virome 2>/dev/null; rmdir work/05_data_vis 2>/dev/null   # only if now empty
  ```
  `work/05_fold` (earlier folding work) is unrelated to step 06 and stays as it is.
- **Oct 12: figures moved to the laptop.** R is not used on the cluster at all.
  `06_run_all.sh` runs 06 and 06b, submits 06c, then prints the two laptop commands
  (`06d_fetch_inputs.sh`, then the R figures). An older copy of `06_run_all.sh` still called R in a
  conda env `rplots` and failed with `EnvironmentNameNotFound: rplots` (06 and 06b had already
  finished; 06c was not submitted). Fix: use the current `06_run_all.sh` from git. Check with
  `grep -n rplots scripts/*.sh scripts/*.sbatch`, which should print nothing.
- **Oct 12: laptop layout.** Files in `~/Desktop/viromelib/figures/viromelib_DMS/`
  (`scripts/06d_fetch_inputs.sh`, `workflows/06d_figures.Rmd`); downloaded tables and figures in
  `~/Desktop/viromelib/figures/viromelib_DMS/260903-260930/md2000/`.
- **Oct 12: runs.** 06 + 06b with `06_run_all.sh test`: same results as before (134 RNAs in the
  working set, 153 of 228 stall windows kept). 06c test job 860383 OK (see 06c). 06c full run:
  `sbatch scripts/06c_shannon_entropy.sbatch` (job 861555, ~8 min, all 153 windows; results in 06c).
- **Oct 12: figures are now an R Markdown report.** `06d_plots.R` was replaced by
  `workflows/06d_figures.Rmd` (R Markdown lives in `workflows/`, scripts in `scripts/`): the same
  figures (.svg + .pdf), plus an HTML report with the statistics tables. Knitting also downloads the
  tables (it calls `scripts/06d_fetch_inputs.sh`), so no Terminal step is needed. Delete
  `06d_plots.R` from `scripts/` (`git rm scripts/06d_plots.R`).
- **Oct 12: RNAstructure versions.** `rnastruct` conda env = 6.5 (June 2024): `Fold` has `-dms` and
  `-dmsnt`, `partition` has neither (so 06c correctly used SHAPE-style restraints).
  `~/tools/RNAstructure` = 5.8.1 (2016), too old, don't use. Tested: 6.5 `partition` rejects
  `-dmsnt` ("Flag -dmsnt does not exist", exit code 0), `Fold` accepts it. Testing 6.6 next (step 07).
