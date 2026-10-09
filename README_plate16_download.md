# Plate16 flaviLib-DMS — Download & QC Log

**Run directory:** `/groups/as6282_gp/data_bkup/jgg2144/20260903_Aviti_150x150_flaviLib-DMS`
**Date:** September 3, 2026
**Sequencing run:** `20260829_AV100007_082926_Sternberg_Aviti` (Element Biosciences Aviti, AV100007)

## 1. Source data

Data was provided as a pre-signed S3 manifest (`manifest.tsv`, one file per row: relative
path + expiring signed URL, links valid 7 days from generation). The manifest covered a
full sequencing run; only Plate16 samples were needed for this project.

## 2. Filtering to Plate16

Sample indices for Plate16 came from `Plate16_barcodes.xlsx` (96 sample IDs, `A3401`–`A3513`
range, with a gap where index sets weren't used). All 96 sample IDs were matched against
folder names in `manifest.tsv`, yielding a filtered manifest:

- `manifest_plate16.tsv` — 288 lines (96 samples × R1 + R2 + stats.json)
- 96/96 sample IDs matched, 0 missing

## 3. Download

Downloaded via a resumable, parallel SLURM batch job on the C2B2 cluster:

- `download_plate16.sh` — resumable curl-based downloader (skips existing files, retries
  on failure, logs failures to `failed.log`)
- `download_plate16.sbatch` — SLURM wrapper (`--partition=cpu`, the C2B2 default partition;
  `general` was tried first and doesn't exist on this cluster)

```bash
sbatch download_plate16.sbatch
```

Job `300003` completed successfully — all 288 files downloaded, `failed.log` empty.

**Verification:**

```bash
find . -name "*_R1.fastq.gz"  | wc -l   # 96
find . -name "*_R2.fastq.gz"  | wc -l   # 96
find . -name "*_stats.json"   | wc -l   # 96
du -sh .                                 # 46G
```

Data landed under the original S3 key structure (left nested, not flattened):

```
ngs_data/Element_Biosciences_Aviti/AV100007/20260829_AV100007_082926_Sternberg_Aviti/083126_Bases2FastQ/Samples/<sample_id>/
```

## 4. Classifying real vs. background samples

Fastq sizes turned out to be strongly bimodal: a cluster of samples with essentially no
data (true empty/background wells) and a cluster of well-sequenced libraries, with a clean
gap between them (nothing between ~0.2 MB and ~16.5 MB combined R1+R2 size).

`classify_samples.sh` (run from inside the `Samples/` directory) computes combined R1+R2
size per sample and splits on a 5 MB threshold (comfortably inside the gap):

```bash
./classify_samples.sh
# real:       33
# background: 63
```

Outputs (written into `Samples/`):
- `sample_sizes.tsv` — every sample, combined size, and real/background call
- `real_samples.txt` — the 33 real samples
- `background_samples.txt` — the 63 background samples

This matched the expected sample list exactly, including confirmation that `A3448`
(included in the expected list but sized in the background range) is a genuine no-read
well and not a dropped/misassigned sample.

## Files in this directory

| File | Purpose |
|---|---|
| `manifest_plate16.tsv` | Filtered manifest: Plate16 files + signed URLs (expired after ~Sept 10, 2026) |
| `download_plate16.sh` | Resumable parallel downloader |
| `download_plate16.sbatch` | SLURM batch wrapper |
| `download.log` / `failed.log` | Download run logs |
| `dl_plate16_300003.out` / `.err` | SLURM job stdout/stderr |
| `ngs_data/.../Samples/` | The 96 downloaded sample folders (fastq.gz ×2 + stats.json each) |
| `ngs_data/.../Samples/classify_samples.sh` | Real vs. background classifier |
| `ngs_data/.../Samples/sample_sizes.tsv` | Per-sample size + classification table |
| `ngs_data/.../Samples/real_samples.txt` | 33 real sample IDs |
| `ngs_data/.../Samples/background_samples.txt` | 63 background sample IDs (incl. A3448) |
