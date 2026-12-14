# DMS-MaP analysis of USUV 3UTR

## Run log
| date | change |
|---|---|
| 2026-07-30 | part1 test run analyzed, R1 only (single-end). Truncated to 300 nt due to 3' depth drop. |
| 2026-12-12 | part2 data located: `20261029_azenta-30-1358888413-TS02-usutu-test` (run 30-1358888413-TS02), contains only `pos2part2` (re-sequenced modified part2). |
| 2026-12-12 | Raw read-end inspection done (results in 02_trim). Findings: (1) 300-nt depth drop was R1 read length; R1+R2 cover all 393 nt of part1. (2) R2 is not adapter/poly-G trimmed; R1 appears adapter-trimmed. Trimming with cutadapt added (2026-12-14: changed from fastp to cutadapt). (3) part2 modified library: ~80% of pairs are short products (primer dimers + inserts < ~290 nt); expected amplicon ~407 nt. (4) part2 untreated is from the July run (`neg1part2`), part2 modified from the October run. |
| 2026-12-12 | Strategy: map both amplicons to one full-3'UTR reference. Per-amplicon runs (QC, overlap concordance) + one combined run (joint normalization). Fold with RNAstructure (Fold/partition/ShapeKnots), optionally SuperFold. Figure: R arc diagram + reactivity (`usuv3utr_dms_plots.Rmd`) and VARNA. |
| 2026-12-14 | Full 3'UTR sequence, amplicon and primer coordinates taken from `USUV_3UTR_DMS_MaP.dna`. `usuv3utr-full.fa` created; all primer placeholders filled. |
| 2026-12-14 | Part sequences from the primer list checked against `usuv3utr-full.fa`: part1 (391 nt, without T7 `GG`) = full 3-393; part2 (407 nt) = full 259-665; full = `GG` + part1 + part2 3' of the overlap. Primer list copy error corrected (part2 fwd = `...CGATCTgaaccgtttcggagaggg`). |
| 2026-12-14 | Final primer list confirmed (table under "Construct, amplicons and primers"). part1 = 393 nt including the T7/primer-introduced `GG` = full 1-393. No change to reference or primer files. |
| 2026-12-14 | Trimming tool changed from fastp to cutadapt (02_trim). |
| 2026-12-14 | Trimming need confirmed from read-end inspection: R1 is adapter-trimmed by Azenta (<0.5% adapter), R2 is not (15-25% part1, ~80% part2 adapter + poly-G). 2026-07-30 check showed 0 because it searched R1 only, with full-length adapter strings. `usuv3utr-2.fa` added. |
| 2026-12-14 | Executed: reference files + primer files created in `$REF` (full 665 nt, part2 407 nt, part1 found at pos 1). 01_raw links created (2 "File exists" for July R1 links, expected). md5 all OK. Read counts R1 = R2 for all pairs (table in 01_raw). neg1part2 inspected (table in 02_trim). |
| 2026-12-14 | Full-length inserts (393, 407 nt) are longer than the reads, so in a full-length pair neither read contains adapter and R1 is not shortened. cutadapt changed to discard any pair with adapter (`--discard-trimmed`) and pairs with R1 < 280 / R2 < 250 nt, i.e. keep full-length inserts only. Short-insert pairs start at the forward primer and end at the reverse primer but are 171-263 nt (internal deletion products); content to be checked (02_trim diagnostic). |
| 2026-12-14 | Short-product diagnostic added (`short_product_junctions.py`, 02_trim) to identify deleted segments and whether they are sample- or run-specific. Trimming split into `02_trim/fl` (full-length only) and `02_trim/all` (short products kept); keep/remove decision after comparing 04c on both. |
| 2026-12-14 | Short-product diagnostic run (results in 02_trim). part2 untreated: internal mispriming of the part2 RT/rev primer at `GGUGG`-like sites (62.6% of reads). part2 modified: 47% primer dimers + truncated-cDNA chimeras. Same junctions in July and October runs: library/sample issue, not sequencing. Full-length pairs (20-51k per sample) used for primary analysis (`02_trim/fl`). |
| 2026-12-14 | Prep history: part2 modified (October) = same RNA, new optimized RT, correct single band on gel; July pos2part2 was a failed sequencing attempt. Interpretation of part2 modified updated (molar vs mass on gels; October prep/library composition most likely). |
| 2026-12-14 | cutadapt run (fl and all). Full-length pairs: part1 c 45,772, m 49,347; part2 c 19,901, m 18,713. |
| 2026-12-14 | FastQC/MultiQC on `fl`: no adapter, quality pass; amplicon-expected fails only; per-tile fail in part1 untreated R1 noted. |
| 2026-12-14 | 04b (part1 vs full reference) run. Depth >= 5000 for 98.3% of measurable part1 positions (log FAIL is due to uncovered part2 positions in the full reference). Clear modified/untreated separation; C low reactivity as before. Profile accepted. |
| 2026-12-14 | 04c (part2 vs full reference) run. 98.4% of measurable part2 positions >= 5000; 94% merged at 407 nt; no high background despite different runs. A/C normalization factors higher than part1; overlap comparison required before using 04d. |
| 2026-12-14 | 04d (combined) run: all QC checks pass. C normalization factor driven by part2; overlap comparison pending before folding. |
| 2026-12-14 | Overlap check: Pearson 0.976, Spearman 0.919, slope 1.13 (n = 88). Same raw signal level in both amplicons; combined profile (04d) used for folding. |
| 2026-12-14 | 05_fold rewritten for the combined profile: A/C-only and all-4 restraint files from the profile, ShapeKnots on both, RNAstructure DMS restraints as comparison, SuperFold using the existing virome setup (07b command line). |
| 2026-12-14 | 05_fold: environment check added; SuperFold via existing `07b_superfold.sbatch` with `S07_DIR`; July 300-nt fold/VARNA notes kept as 05f. |
| 2026-12-14 | Environments checked: rnastruct, rnastruct66, superfold all present and working. |
| 2026-12-14 | 05a simplified: ShapeMapper's own `.map`/`.dms` used directly; only an A/C-only copy is derived. |
| 2026-12-14 | 05_fold simplified: one restraint set (ShapeMapper `.dms` for ShapeKnots, `.map` for SuperFold); virome-specific settings removed. |
| 2026-12-14 | Folding run: ShapeKnots 10 models, SuperFold ok. Models agree; one pseudoknot (490-494/551-555); no xrRNA pseudoknots predicted (to be added from the July manual dbn). |
| 2026-12-14 | Manual pseudoknots on the full-UTR model: xrRNA1 (146-220) transferred from the July manual dbn with `transfer_pairs.py`; xrRNA2 pseudoknot 329-332/349-352 added (3 pairs of helix 302-306/347-351 removed to free 349-351). Output `shapeknots_1_xr1_xr2manual.dbn`, 217 pairs. |
| 2026-12-14 | `add_pseudoknot.py` added; xrRNA2 edit scripted (same result as the hand edit). VARNA download and launch commands recorded. |
| 2026-12-14 | Local folder layout recorded (`dbn/`, `dms/`, `profiles/`, `varna_colors/`); Rmd `dbn` param set to `dbn/shapeknots_1_xr1_xr2manual.dbn`. In `$ROOT/scripts/`: `add_pseudoknot.py`, `short_product_junctions.py`. `transfer_pairs.py` still to be copied there. The two manual-pseudoknot `.dbn` files were produced off-cluster; rerun both scripts on the cluster to regenerate them in `$FOLD`. |
| 2026-12-14 | After first VARNA look: `--unpair` added to `add_pseudoknot.py`; 305-307 and the 14-20/381-387 helix unpaired -> `shapeknots_1_xr1_xr2manual_v2.dbn` (208 pairs). PK1 helices (146-147/190-191, 305-306/340-341) verified complementary, command recorded, not yet applied. |
| 2026-12-14 | `$SM` file list recorded (no `.dmsnt`; `.dms` + `.map` + varna/ribosketch colour files). `SM`, `DMSF`, `MAPF`, `SF` moved into 00_setup after a rerun with an unset `$DMSF` (ShapeKnots exited with "File required for option -sh does not exist", so `shapeknots.ct` was NOT overwritten and the 10 models and energies are still from the restrained 13:05 run; `ct2dot` simply reconverted them). `add_pseudoknot.py` rerun on the cluster reproduced `shapeknots_1_xr1_xr2manual.dbn` exactly (217 pairs). The `--unpair` edit (v2) is not yet rerun there. |
| 2026-12-14 | Corrected again: the combined profile has data at 617 of 665 positions; only 1-24 and 642-665 (plus 220) are blank, so the two internal primer sites keep their values and their helices are data-supported. Positions 7-13 unpaired -> `shapeknots_1_xr1_xr2manual_v3.dbn` (201 pairs). `shapeknots_1_noprimerpairs.dbn` is a comparison only. |
| 2026-12-14 | `shapeknots_1_noprimerpairs.dbn` (all four primer sites unpaired, 171 pairs) made for comparison; caveat noted that this also removes the 3'-terminal stem-loop. |
| 2026-12-14 | `fill_primer_sites.py` added (named `splice_profiles.py` at first; renamed to avoid confusion with RNA splicing): the internal primer sites (259-276, 371-393) are measured in the single-amplicon runs, so they can be filled into the combined profile on the combined normalization scale. Refold on the filled restraints before fixing the `--unpair` edits. Outputs named `usuv3utr_primerfill.*` / `shapeknots_primerfill_*`. |
| 2026-12-14 | Helix 412-416/541-545 added (displaces the 410-411/415-416 hairpin stem) -> `shapeknots_1_xr1_xr2manual_v4.dbn`, 204 pairs, four crossing helices. `add_pseudoknot.py` now takes `--pair` sides in either order. |
| 2026-12-14 | Hairpin 376-378/383-385 (GAAA tetraloop) added -> `shapeknots_1_xr1_xr2manual_v5.dbn`, 207 pairs. Nonreactive unpaired stretches now only 371-375 and 386-387. |
| 2026-12-14 | VARNA figure drawn from `shapeknots_1_xr1_xr2manual_v5.dbn` with the combined-run colour map; exported as `261214image_shapeknots_1_xr1_xr2manual_v5.svg`. Analysis complete; remaining work is the figure (layout, legend) and the methods text. |

## Current state (2026-12-14)
Analysis complete. Final structure model: `$FOLD/shapeknots_1_xr1_xr2manual_v5.dbn` (207 pairs) = ShapeKnots model 1 on the combined DMS restraints, with manual edits (table below). Reactivity colour map: `$SM/r0437_both_full_DMS_usuv3utr_varna_colors.txt`. VARNA export: `261214image_shapeknots_1_xr1_xr2manual_v5.svg`.

Manual edits, in order (each reproducible with one command, see 05e-2):
| step | edit | file | pairs |
|---|---|---|---|
| 0 | ShapeKnots model 1, combined restraints | `shapeknots_1.dbn` | 217 |
| 1 | xrRNA1 146-220 replaced by the July manual structure (incl. PK 175-181/199-205) | `shapeknots_1_xr1manual.dbn` | 216 |
| 2 | + xrRNA2 PK 329-332/349-352 | `shapeknots_1_xr1_xr2manual.dbn` | 217 |
| 3 | - 305-307, - 14-20/381-387 | `..._v2.dbn` | 208 |
| 4 | - 7-13 (data-free 5' region) | `..._v3.dbn` | 201 |
| 5 | + 412-416/541-545 | `..._v4.dbn` | 204 |
| 6 | + 376-378/383-385 (GAAA tetraloop) | `..._v5.dbn` | 207 |

Not applied, recorded only: xrRNA PK1 helices (146-147/190-191, 305-306/340-341); `shapeknots_1_noprimerpairs.dbn` (all primer sites unpaired, comparison only).

### Rebuild the final model on the cluster
Steps 3-6 were done off-cluster; `$FOLD` currently holds up to step 2. To bring the cluster in line (after 00_setup):
```bash
cd "$FOLD"
python3 "$SCRIPTS/add_pseudoknot.py" shapeknots_1_xr1_xr2manual.dbn \
  --unpair 305-307 --unpair 14-20 -o shapeknots_1_xr1_xr2manual_v2.dbn
python3 "$SCRIPTS/add_pseudoknot.py" shapeknots_1_xr1_xr2manual_v2.dbn \
  --unpair 7-13 -o shapeknots_1_xr1_xr2manual_v3.dbn
python3 "$SCRIPTS/add_pseudoknot.py" shapeknots_1_xr1_xr2manual_v3.dbn \
  --pair 541-545:412-416 -o shapeknots_1_xr1_xr2manual_v4.dbn
python3 "$SCRIPTS/add_pseudoknot.py" shapeknots_1_xr1_xr2manual_v4.dbn \
  --pair 376-378:383-385 -o shapeknots_1_xr1_xr2manual_v5.dbn
tail -1 shapeknots_1_xr1_xr2manual_v5.dbn | tr -cd '()[]{}' | wc -c   # 414 brackets = 207 pairs
```
Also copy the current `add_pseudoknot.py` (it gained `--unpair` and either-order `--pair`) and `transfer_pairs.py` into `$SCRIPTS`.

### Scripts written for this project (`$ROOT/scripts/`)
| script | purpose |
|---|---|
| `short_product_junctions.py` | classify R1 reads (full-length / deletion / primer dimer) and locate deletion junctions |
| `transfer_pairs.py` | replace one region of a structure with the same region from a donor dot-bracket |
| `add_pseudoknot.py` | add helices (`--pair`, either side order) and remove pairs (`--unpair`) in a dot-bracket |
| `fill_primer_sites.py` | fill blank positions of a combined profile from single-amplicon runs, on the combined scale |

### Outstanding
- Rebuild steps 3-6 on the cluster (above).
- Figure: VARNA layout, legend, panel assembly.
- Methods text.
- Optional: SuperFold entropy / pairing probability (`$FOLD/superfold/usuv3utr/results/`) not yet examined; Rmd sections 5-6 not yet used for a figure.
- Next prep: raise RT/PCR annealing temperature or lower primer concentration (part2 reverse primer misprimes at internal `GGUGG` sites); size-select to remove primer dimers; molar QC of the library before submission.

### Numbers for the methods section
- Sequencing: Azenta 2x300, runs 30-1358888413 (July: part1 modified + untreated, part2 untreated) and 30-1358888413-TS02 (October: part2 modified).
- Trimming (cutadapt 5.1, full-length pairs only): part1 45,772 untreated / 49,347 modified; part2 19,901 untreated / 18,713 modified.
- ShapeMapper 2.3.0, `--amplicon --primers`, `--dms`, paired-end. Combined run: 86.0% / 85.2% alignment; depth 49k (part1 amplicon) and 18k (part2 amplicon); all DMS-mode QC checks pass for A, C, U, G.
- Normalization factors (combined): A 0.15021, C 0.064307, U 0.021585, G 0.0091825.
- Reactivity at 617 of 665 positions; no data at 1-24, 642-665 and 220.
- Amplicon agreement in the 135-nt overlap: Pearson r = 0.976, Spearman rho = 0.919, slope 1.13 (n = 88).
- Folding: ShapeKnots (RNAstructure, `rnastruct` env) with `-sh` on the ShapeMapper `.dms`, `-m 10 -p 20 -w 5`; 10 models, -438.5 to -432.3 kcal/mol. SuperFold (Weeks-UNC) on the `.map` for pairing probability and Shannon entropy.

## Construct, amplicons and primers
Source: SnapGene file `USUV_3UTR_DMS_MaP.dna` (construct 740 nt; T7 promoter 35-53; 3'UTR 52-716).
Coordinates below are 3'UTR positions (UTR pos 1 = construct pos 52 = first G of the T7 `GG` start). The existing `usuv3utr-1.fa` (393 nt) equals UTR 1-393 exactly.

| feature | UTR coordinates | length |
|---|---|---|
| full 3'UTR | 1-665 | 665 |
| part1 amplicon | 1-393 | 393 (incl. primers) |
| part2 amplicon | 259-665 | 407 (incl. primers) |
| overlap | 259-393 | 135; 277-370 excluding primer sites |
| xrRNA1 | 149-220 | 72 |
| xrRNA2 | 302-366 | 65 (inside overlap; covered by both amplicons) |

Gene-specific primer sequences (Illumina adapter tails removed). Forward primers carry the i5-side tail (`ACACTCTTTCCCTACACGACGCTCTTCCGATCT`), reverse primers the i7-side tail (`GACTGGAGTTCAGACGTGTGCTCTTCCGATCT`). RT primers = PCR reverse primers.

| primer | sequence (5'->3') | length | UTR binding site |
|---|---|---|---|
| P1 fwd | `GGATAAGTGTTTAGGGTTTTG` | 21 | 1-21 |
| P1 rev / DMS_part1_RT | `CCGTGGGGGCCTTTCGGCTTTGG` | 23 | 371-393 (rev. comp.) |
| P2 fwd | `GAACCGTTTCGGAGAGGG` | 18 | 259-276 |
| P2 rev / DMS_part2_RT | `GATCCTGTGTTCTTCTCCACC` | 21 | 645-665 (rev. comp.) |

Numbering: UTR pos 1-2 is the `GG` introduced by the P1 fwd primer and required by T7 RNA polymerase (part of the transcript; present at read starts, so kept in the reference). part1 = 393 nt including `GG`. Native USUV 3'UTR numbering = position in this log - 2. Positions 1-2 are inside the P1 fwd primer site and have no reactivity data.

Final primer list (2026-12-14):
| name | sequence (5'->3') |
|---|---|
| Forward DMS Part 1 + Illumina | `ACACTCTTTCCCTACACGACGCTCTTCCGATCTGGataagtgtttagggttttg` |
| Reverse DMS Part 1 + Illumina | `GACTGGAGTTCAGACGTGTGCTCTTCCGATCTccgtgggggcctttcggctttgg` |
| DMS_part1_RT | `ccgtgggggcctttcggctttgg` |
| Forward DMS Part 2 + Illumina | `ACACTCTTTCCCTACACGACGCTCTTCCGATCTgaaccgtttcggagaggg` |
| Reverse DMS Part 2 + Illumina | `GACTGGAGTTCAGACGTGTGCTCTTCCGATCTgatcctgtgttcttctccacc` |
| DMS_part2_RT | `gatcctgtgttcttctccacc` |

## Detailed notes
Azenta run `30-1358888413` (July, part1 + part2) and `30-1358888413-TS02` (October, part2 modified re-sequenced). Data downloaded by sFTP (**FileZilla**), copied to `/groups/as6282_gp/data_bkup/jgg2144/`.

Azenta naming: PCR ('part1', 'part2') and treatment ('pos' = DMS-treated, 'neg' = control).
- update naming convention when ordering to reflect sample parameters

File inventory (`00_fastq`):
| run | file | size (R1) | use |
|---|---|---|---|
| July | neg1part1_R1/R2 | 1.8 MB | part1 untreated |
| July | pos2part1_R1/R2 | 4.0 MB | part1 modified |
| July | neg1part2_R1/R2 | 2.0 MB | part2 untreated |
| July | pos2part2_R1/R2 | 46 KB | not used (failed; re-sequenced in October) |
| October | pos2part2_R1/R2 | 3.8 MB | part2 modified |

Each run dir also has `01_fastp/` (origin to confirm: `ls /groups/as6282_gp/data_bkup/jgg2144/2026*_azenta-*/01_fastp`). Not used; trimming is done with cutadapt in 02_trim.

Working dir: `/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS/work-Helen`. Files are linked with **symlinks**, renamed to `YYMMDD-<prep>-<c|m>-<rep>-<amplicon>_<R1|R2>.fastq.gz`, where YYMMDD = sequencing run date.

### TODO: insert specs of sequencing runs here (instrument, read length, chemistry):
```
July (30-1358888413):      2x300 (R2 300 nt; R1 298-300 after Azenta trimming)
October (30-1358888413-TS02): 2x300
```

# 00_setup (every session)
```bash
srun --pty -t 04:00:00 -c 8 --mem=16G \
    --chdir=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS \
    /bin/bash -l
```
`-c 8` matches `-t 8` / `--nproc 8` / `--thread 8` below (was `-c 4`).

```bash
conda activate viromelib

ROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
WORK="$ROOT/work-Helen"
RAW="$WORK/01_raw"
TRIM="$WORK/02_trim"
QC="$WORK/03_qc"
REF="$ROOT/data/refseqs/usuv"
OUT="$WORK/04_shapemapper/out"
FOLD="$WORK/05_fold"
SCRIPTS="$ROOT/scripts"
SM="$OUT/r0437_both_full_DMS"
DMSF="$SM/r0437_both_full_DMS_usuv3utr.dms"
MAPF="$SM/r0437_both_full_DMS_usuv3utr.map"
SF=/groups/as6282_gp/scratch_bkup/jgg2144/Superfold

P1_SRC=/groups/as6282_gp/data_bkup/jgg2144/20260730_azenta-30-1358888413-usutu-test/00_fastq
P2_SRC=/groups/as6282_gp/data_bkup/jgg2144/20261029_azenta-30-1358888413-TS02-usutu-test/00_fastq
```

# 01_raw
```bash
mkdir -p "$RAW" && cd "$RAW"

# part1, July run
ln -s "$P1_SRC/neg1part1_R1_001.fastq.gz" 260730-r0437-c-01-part1_R1.fastq.gz
ln -s "$P1_SRC/neg1part1_R2_001.fastq.gz" 260730-r0437-c-01-part1_R2.fastq.gz
ln -s "$P1_SRC/pos2part1_R1_001.fastq.gz" 260730-r0437-m-01-part1_R1.fastq.gz
ln -s "$P1_SRC/pos2part1_R2_001.fastq.gz" 260730-r0437-m-01-part1_R2.fastq.gz

# part2 untreated, July run
ln -s "$P1_SRC/neg1part2_R1_001.fastq.gz" 260730-r0437-c-01-part2_R1.fastq.gz
ln -s "$P1_SRC/neg1part2_R2_001.fastq.gz" 260730-r0437-c-01-part2_R2.fastq.gz

# part2 modified, October run
ln -s "$P2_SRC/pos2part2_R1_001.fastq.gz" 261029-r0437-m-01-part2_R1.fastq.gz
ln -s "$P2_SRC/pos2part2_R2_001.fastq.gz" 261029-r0437-m-01-part2_R2.fastq.gz

ls -l   # confirm every link resolves
```
The single-end R1 links from 2026-07-30 (same names) already exist; `ln -s` will report "File exists" for those two, which is expected.

md5 check:
```bash
cd "$P1_SRC" && md5sum -c *part[12]_R[12]_001.fastq.gz.md5
cd "$P2_SRC" && md5sum -c *.md5
```

Read counts (R1 must equal R2 within each pair). Result 2026-12-14 (R1 = R2 for all):
| sample | read pairs |
|---|---|
done
```
How to read the result:
- Same deletion coordinates in part2 untreated (July run) and part2 modified (October run): the deletion is in the library/sample (RT or PCR on this RNA/template), not a sequencing-run artifact.
- Deletions only in the modified sample: associated with DMS treatment or that RT reaction.
- Junctions with microhomology (identical sequence at both ends): template switching during RT or PCR.
- Deleted segments that coincide with stable helices (both ends paired to each other in the structure): RT skipping across a hairpin.
- Many different junctions at low counts: random breakage/degradation rather than a specific product.
- Compare part1 samples: same type of products in part1 indicates a general prep issue; absent indicates part2-specific.

Result (2026-12-14), R1 reads, all reads per file:

| class | c-part1 (Jul) | m-part1 (Jul) | c-part2 (Jul) | m-part2 (Oct) |
|---|---|---|---|---|
| reads | 55,553 | 66,169 | 69,713 | 111,852 |
| full_length | 83.6% (46,452) | 76.5% (50,597) | 30.7% (21,368) | 17.9% (20,043) |
| deletion | 15.1% | 19.7% | 62.6% | 33.5% |
| primer_dimer | 0.0% | 1.8% | 4.1% | 47.0% |
| unplaced | 1.3% | 2.1% | 2.6% | 1.6% |
| deletion median length | 234 | 132 | 202 | 101 |

Deletion patterns:
- c-part2 (July): top junctions all end at UTR 642-644, i.e. the right block starts at the P2 rev / RT primer site (645-665). Left blocks end at 356, 408, 439, 446, 500, 515, ... The deleted segment starts with `GGTGG`/`GGTG`/`GGAGG`/`GGTTAG` in each case, complementary to the 3' end of the primer (`...CCACC`). Interpretation: the part2 RT/rev primer anneals at internal `GGUGG`-like sites and primes there (internal mispriming). The product is the sequence from P2 fwd to the internal site, joined to the primer. Because the RT primer and the PCR rev primer are the same sequence, this cannot be assigned to RT vs PCR from sequence alone.
- m-part2 (October): 47% primer dimers. Deletions mostly join UTR ~290-334 to ~621-629 (P2 fwd + 15-60 nt, joined to 15-25 nt upstream of the RT primer); median product 101 nt. Interpretation: very short cDNA extension from the RT primer (RT stops within ~20-25 nt) and recombination with short P2-fwd extension products. The 501-644 mispriming product is also present (1.5%), so the same primer-specific artifact occurs in both runs.
- part1: 77-84% full-length. Deletions are diverse, often with 3-11 nt microhomology (template switching / PCR recombination; e.g. 213-359 between the repeated `GGACTGGGTT` motifs). m-part1 has more products whose right block starts at the RT primer (UTR ~366-371) than c-part1, and more primer dimers (1.8% vs 0.0%).

Conclusions:
- Not a sequencing-run problem: the specific junctions (e.g. 501-644) occur in both the July and October runs, and read quality of the full-length reads is normal.
- part2 untreated: dominated by internal mispriming of the part2 RT/rev primer.
- part2 modified (October): 47% primer dimers plus truncated-cDNA chimeras. Prep history (2026-12-14): same modified RNA as July; new RT (optimized) on a different day; PCR product was a single band of the correct size on the gel. The July pos2part2 file (46 KB) is from a failed sequencing attempt and says nothing about library quality.
  - A clean gel band and a read set dominated by short fragments are compatible: gels show mass, reads count molecules. A 45-bp dimer gives ~1/9 the signal of a 407-bp product per molecule, so a faint or invisible dimer band can be a large molar fraction; short fragments also cluster more efficiently on Illumina flow cells. Further short products can be generated or enriched during the sequencing provider's adapter/index steps.
  - The same RNA gave 76.5% full-length reads for part1 (July RT), so global RNA degradation is unlikely at that time; degradation between July and October (storage, freeze-thaw) is not excluded. Most likely source: the October RT/PCR/library composition rather than the RNA.
  - Check: library QC trace from the provider, if available (Fragment Analyzer/TapeStation, molar view), and the provider's Data Report html.
- Usable full-length pairs: part1 46-51k, part2 20-21k per sample; all above the 5,000 depth minimum.
- Signal in short products: in internal-mispriming products the left block (UTR 259 to the priming site) is real RNA sequence and can carry modifications, but these come mainly from the untreated sample; the modified part2 short products contain only primer + 15-60 nt. Primary analysis uses full-length pairs (`02_trim/fl`). The `all` comparison is optional.
- For future preps: higher RT/PCR annealing temperature or lower primer concentration (part2 primer mispriming at `GGUGG` sites); RNA integrity check before RT; bead cleanup with size selection (e.g. 0.8x beads) or gel extraction to remove primer dimers; fragment-analyzer (molar) QC of the final library before submission.

### Effect of keeping vs removing short products (optional, see conclusions above)
- ShapeMapper counts deletions as mutations, but a 100+ nt gap is not expected to be aligned as a deletion by bowtie2. Such reads are more likely aligned partially (one block, rest soft-clipped) or not aligned. With `--amplicon`, reads are assigned by primer location; whether partial alignments still add depth/mutations over one block is checked by the comparison runs below, not assumed.
- Two trimmed read sets:
  - `02_trim/fl`: full-length pairs only (cutadapt below, `--discard-trimmed`, `-m 280:250`)
  - `02_trim/all`: adapters and poly-G removed, short products kept (`-m 60:60` removes primer dimers; no `--discard-trimmed`)
- Run 04c (part2) on both; compare effective depth and reactivity per position in the Rmd (same as overlap concordance). If profiles agree, the short products add depth without bias; if not, use `fl`.

### cutadapt trimming (full-length filter)
Full-length inserts (part1 393 nt, part2 407 nt) are longer than the 300-nt reads, so in a full-length pair neither read reaches the adapter and R1 is not shortened by Azenta's trimming. Filter on that:
- `-a` / `-A`: 3' adapters for R1 / R2 (i7-side tail in R1 read-through, i5-side tail in R2).
- `--discard-trimmed --pair-filter=any`: discard the pair if an adapter is found in either read (insert shorter than the read).
- `-m 280:250`: discard the pair if R1 < 280 nt (Azenta already trimmed R1 at the adapter, so a short R1 = short insert) or R2 < 250 nt after quality trimming.
- `--nextseq-trim=20`: 3' quality trimming that treats G as low quality (2-color dark cycles).
```bash
mkdir -p "$TRIM/fl" "$TRIM/all"
which cutadapt && cutadapt --version

ADAPT_R1=AGATCGGAAGAGCACACGTCTGAACTCCAGTCA   # i7-side, read-through in R1
ADAPT_R2=AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT   # i5-side, read-through in R2

for r1 in "$RAW"/*_R1.fastq.gz; do
  base=$(basename "$r1" _R1.fastq.gz)
  r2="$RAW/${base}_R2.fastq.gz"

  # fl: full-length pairs only
  cutadapt \
    -a "$ADAPT_R1" -A "$ADAPT_R2" \
    --discard-trimmed --pair-filter=any \
    -m 280:250 \
    --nextseq-trim=20 \
    -j 8 \
    -o "$TRIM/fl/${base}_R1.fastq.gz" -p "$TRIM/fl/${base}_R2.fastq.gz" \
    --json "$TRIM/fl/${base}_cutadapt.json" \
    "$r1" "$r2" > "$TRIM/fl/${base}_cutadapt.log"

  # all: adapters and poly-G removed, short products kept (primer dimers removed by length)
  cutadapt \
    -a "$ADAPT_R1" -A "$ADAPT_R2" \
    -m 60:60 \
    --nextseq-trim=20 \
    -j 8 \
    -o "$TRIM/all/${base}_R1.fastq.gz" -p "$TRIM/all/${base}_R2.fastq.gz" \
    --json "$TRIM/all/${base}_cutadapt.json" \
    "$r1" "$r2" > "$TRIM/all/${base}_cutadapt.log"
done

grep -H -e "Total read pairs processed" -e "Pairs that were too short" -e "Pairs discarded" -e "Pairs written" "$TRIM"/*/*_cutadapt.log
```
Check that the kept reads are full-length: R1 should start at the forward primer and end at UTR 298 (part1) / 557 (part2); R2 should end at UTR 94 (part1) / 366 (part2). Rerun the read-end inspection loop on `$TRIM/*.fastq.gz`.

Expected pairs kept for part2: untreated ~25-30% of 69,713 (~17,000-21,000); modified ~15-20% of 111,852 (~17,000-22,000). Above the 5,000 minimum depth, but lower than part1.

Result (2026-12-14, cutadapt 5.1). In `fl`, most adapter-containing pairs are counted as "too short" because the length filter is applied to the trimmed reads before the adapter filter.

| sample | pairs in | fl: too short | fl: adapter | fl: written | all: written |
|---|---|---|---|---|---|
| 260730-r0437-c-01-part1 | 55,553 | 9,752 (17.6%) | 29 | 45,772 (82.4%) | 55,289 (99.5%) |
| 260730-r0437-m-01-part1 | 66,169 | 16,564 (25.0%) | 258 | 49,347 (74.6%) | 63,258 (95.6%) |
| 260730-r0437-c-01-part2 | 69,713 | 49,436 (70.9%) | 376 | 19,901 (28.5%) | 66,695 (95.7%) |
| 261029-r0437-m-01-part2 | 111,852 | 93,051 (83.2%) | 88 | 18,713 (16.7%) | 58,483 (52.3%) |

`fl` counts agree with the full-length fractions from the junction diagnostic (part1 c 83.6%, m 76.5%; part2 c 30.7%, m 17.9%).

# 03_qc
```bash
mkdir -p "$QC/raw" "$QC/trim"
fastqc -t 8 -o "$QC/raw"  "$RAW"/*.fastq.gz
fastqc -t 8 -o "$QC/trim" "$TRIM"/*.fastq.gz
multiqc "$QC/raw"  -o "$QC/raw"
multiqc "$QC/trim" -o "$QC/trim"
multiqc "$TRIM" -o "$QC/trim" -n cutadapt_multiqc   # cutadapt log summary
```
Run 2026-12-14 on `02_trim/fl` (`$QC/trim_fl`, MultiQC 1.31). All 8 files: mean length 298-300 nt, 0 adapter (adapter_content pass), per_sequence_quality pass, N content pass.

| FastQC module | result | assessment |
|---|---|---|
| per_base_sequence_content, per_sequence_gc_content | fail, all | expected: single amplicon, every read has the same sequence |
| sequence_duplication_levels, overrepresented_sequences | fail, all | expected: amplicon reads are identical by design |
| sequence_length_distribution | warn, all | expected: lengths 280-300 after trimming |
| per_base_sequence_quality | warn: c-part1 R2, m-part1 R2 | R2 3' end quality drop; ShapeMapper counts mutations only at basecall quality >= 30 (default), low-quality bases are not counted |
| per_tile_sequence_quality | fail: c-part1 R1; warn: c-part1 R2 | quality drop on some flow-cell tiles in the part1 untreated sample; handled by the same quality threshold. If the part1 untreated mutation rate is high or uneven in 04b, check this first |

QC passes for ShapeMapper.

# Reference sequences
Strategy: one full-3'UTR reference for all mapping. Both amplicons align in one coordinate system; the 135-nt overlap (part1 pos 259-393) aligns to the same positions, so no sequence is duplicated in the reference and no reads are split between two near-identical targets.

part1 (393 nt): `usuv3utr-1.fa` (exists). part1 first 300 nt: `usuv3utr-1-300.fa` (exists, single-end analysis only).

Full 3'UTR (665 nt): construct positions 52-716 from `USUV_3UTR_DMS_MaP.dna`.
```bash
cat > "$REF/usuv3utr-full.fa" << 'EOF'
>usuv3utr
GGATAAGTGTTTAGGGTTTTGTAATTTAATTGAATATGCAATGTGATTTGGTTGTAAATAATTGATTGTGTAGCTTCATTTAGTATTATTTTAGGATAGTAGAAGTTAAGGCTTTATTCAGTTATTTTATTTAATTGAATTTGATAGTCAGGCCAGGGTAACCTGCCACCGGAAGTTGAGTAGACGGTGCTGCCTGCGACTCAACCCCAGGCGGACTGGGTTAACAAAGCTGACCGTTGATGATAGGAAAGCCCCTCAGAACCGTTTCGGAGAGGGACCCTGCTTATTGGAAGCGTCCAGCCCGTGTCAGGCCGCAAAGCGCCACTTCGCCAAGGAGTGCAGCCTGTATGGCCCCAGGAGGACTGGGTTACCAAAGCCGAAAGGCCCCCACGGCCCAAGCGAACAGACGGTGATGCGAACTGTTCGTGGAAGGACTAGAGGTTAGAGGAGACCCCGTGGAACTTAGGTGCGGCCCAAGCCGTTTCCGAAGCTGTAGGAACGGTGGAAGGACTAGAGGTTAGAGGAGACCCCGCATCATAAGCATCAAGAAACAGCATATTGACACCTGGGAATTAGACTAGGAGATCTCCTGCTCTATTCCAACATCAACCACAAGGCACAGAGCGCCGAAAATTGTGGTTGGTGGTGGAGAAGAACACAGGATC
EOF
```
Checks: length 665; part1 must start at position 1; primer sites at 1, 371, 259, 645 (rev primers searched as reverse complement).
```bash
full=$(grep -v '^>' "$REF/usuv3utr-full.fa" | tr -d '\n')
p1=$(grep -v '^>' "$REF/usuv3utr-1.fa" | tr -d '\n')
echo "full length: ${#full}"
for q in "$p1" GGATAAGTGTTTAGGGTTTTG CCAAAGCCGAAAGGCCCCCACGG GAACCGTTTCGGAGAGGG GGTGGAGAAGAACACAGGATC; do
  echo "${q:0:20}... start: $(awk -v a="$full" -v b="$q" 'BEGIN{print index(a,b)}')   (0 = not found)"
done
```
Optional check of the part2 3' sequence (UTR 394-665) against the reads: build a consensus from part2 R2 reads that reach part1 (full-length inserts), then compare to `GGATAAGTGTTTAGGGTTTTGTAATTTAATTGAATATGCAATGTGATTTGGTTGTAAATAATTGATTGTGTAGCTTCATTTAGTATTATTTTAGGATAGTAGAAGTTAAGGCTTTATTCAGTTATTTTATTTAATTGAATTTGATAGTCAGGCCAGGGTAACCTGCCACCGGAAGTTGAGTAGACGGTGCTGCCTGCGACTCAACCCCAGGCGGACTGGGTTAACAAAGCTGACCGTTGATGATAGGAAAGCCCCTCAGAACCGTTTCGGAGAGGGACCCTGCTTATTGGAAGCGTCCAGCCCGTGTCAGGCCGCAAAGCGCCACTTCGCCAAGGAGTGCAGCCTGTATGGCCCCAGGAGGACTGGGTTACCAAAGCCGAAAGGCCCCCACGGCCCAAGCGAACAGACGGTGATGCGAACTGTTCGTGGAAGGACTAGAGGTTAGAGGAGACCCCGTGGAACTTAGGTGCGGCCCAAGCCGTTTCCGAAGCTGTAGGAACGGTGGAAGGACTAGAGGTTAGAGGAGACCCCGCATCATAAGCATCAAGAAACAGCATATTGACACCTGGGAATTAGACTAGGAGATCTCCTGCTCTATTCCAACATCAACCACAAGGCACAGAGCGCCGAAAATTGTGGTTGGTGGTGGAGAAGAACACAGGATC`:
```bash
SET=fl
zcat "$TRIM/$SET"/261029-r0437-m-01-part2_R2.fastq.gz | awk 'NR%4==2' \
  | grep 'GCCTTTCGGCTTTGGTAACC' | head -2000 > /tmp/p2_full_R2.txt
wc -l /tmp/p2_full_R2.txt
# per-position majority base, then reverse complement
awk '{ for (i=1;i<=length($0);i++) c[i, substr($0,i,1)]++; if (length($0)>m) m=length($0) }
     END { for (i=1;i<=m;i++) { best="N"; n=0
             split("A C G T", b, " ")
             for (k=1;k<=4;k++) if (c[i,b[k]]>n) { n=c[i,b[k]]; best=b[k] }
             printf "%s", best } print "" }' /tmp/p2_full_R2.txt \
  | rev | tr ACGT TGCA
```

part2 amplicon alone (407 nt, UTR 259-665), same form as `usuv3utr-1.fa`. Not required for 04b-04d (all map to the full reference); kept for per-amplicon runs if needed:
```bash
cat > "$REF/usuv3utr-2.fa" << 'EOF'
>usuv3utrpt2
GAACCGTTTCGGAGAGGGACCCTGCTTATTGGAAGCGTCCAGCCCGTGTCAGGCCGCAAAGCGCCACTTCGCCAAGGAGTGCAGCCTGTATGGCCCCAGGAGGACTGGGTTACCAAAGCCGAAAGGCCCCCACGGCCCAAGCGAACAGACGGTGATGCGAACTGTTCGTGGAAGGACTAGAGGTTAGAGGAGACCCCGTGGAACTTAGGTGCGGCCCAAGCCGTTTCCGAAGCTGTAGGAACGGTGGAAGGACTAGAGGTTAGAGGAGACCCCGCATCATAAGCATCAAGAAACAGCATATTGACACCTGGGAATTAGACTAGGAGATCTCCTGCTCTATTCCAACATCAACCACAAGGCACAGAGCGCCGAAAATTGTGGTTGGTGGTGGAGAAGAACACAGGATC
EOF
```

RNA versions for folding (T->U on sequence lines only):
```bash
for f in usuv3utr-1 usuv3utr-2 usuv3utr-full; do
  sed '/^>/!s/T/U/g' "$REF/$f.fa" > "$REF/$f-RNA.fa"
done
```

Primer files. Format (ShapeMapper 2 `docs/file_formats`): `>` + target name (must match the fasta header), then one pair per line, forward and reverse separated by a space. The reverse primer is written as ordered (reverse complement of the target), as in the ShapeMapper U1 example. Adapter tails are not included.
```bash
printf ">usuv3utr\nGGATAAGTGTTTAGGGTTTTG CCGTGGGGGCCTTTCGGCTTTGG\n" > "$REF/primers-part1.txt"
printf ">usuv3utr\nGAACCGTTTCGGAGAGGG GATCCTGTGTTCTTCTCCACC\n" > "$REF/primers-part2.txt"
printf ">usuv3utr\nGGATAAGTGTTTAGGGTTTTG CCGTGGGGGCCTTTCGGCTTTGG\nGAACCGTTTCGGAGAGGG GATCCTGTGTTCTTCTCCACC\n" > "$REF/primers-both.txt"
```

# 04_shapemapper
shapemapper is a manual install, not conda:
`/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/tools/shapemapper2/shapemapper`

## 04a. part1, single-end (historical, 2026-07-30)
Results in `$OUT/r0437`, `$OUT/r0437_DMS_mode`, `$OUT/r0437_300_DMS`.
- 4-base mode: read depth FAIL (76.3%, 300/393 nt >= 5000); WARNING A/C much more reactive than G/U -> DMS mode recommended.
- `--dms`: A and C failures after normalization.
- `mapped_depths.pdf`: depth drops at ~300 nt (= R1 read length; confirmed 2026-12-12).
- 300-nt `--dms`: improved; C still fails reactivity check, not due to depth.

## Analysis design (2026-12-12)
| run | reads | reference | purpose |
|---|---|---|---|
| 04b `r0437_p1_full_DMS` | part1 m/c | full 3'UTR | part1 QC; overlap comparison |
| 04c `r0437_p2_full_DMS` | part2 m/c | full 3'UTR | part2 QC; overlap comparison |
| 04d `r0437_both_full_DMS` | part1+part2 m/c concatenated | full 3'UTR | final profile, joint normalization |

- 04b and 04c are normalized independently. Positions outside each amplicon have no data.
- 04d normalizes over the whole UTR in one step. This is valid if 04b and 04c agree in the overlap (part1 pos 259-393, excluding primer sites). Check with `usuv3utr_dms_plots.Rmd` (section "Overlap concordance").
- If they disagree in scale but correlate, use 04b and 04c with part2 rescaled to part1 by the linear fit in the overlap, and report that.
- Caveat: part2 untreated (July) and modified (October) come from different sequencing runs. Background mutation rates can differ between runs. Compare untreated mutation rates of part1 vs part2 in the overlap (same RNA, same July run) and modified depth/rates in the 04c log.

Read set: `SET=fl` (full-length pairs) for all runs below. For the keep-vs-remove comparison, rerun 04c with `SET=all` and `--name`/`--out` suffixed `_all`.

## 04b. part1 vs full reference
```bash
SET=fl
mkdir -p "$OUT"

shapemapper \
  --name r0437_p1_full_DMS \
  --target "$REF/usuv3utr-full.fa" \
  --amplicon --primers "$REF/primers-part1.txt" \
  --modified  --R1 "$TRIM/$SET/260730-r0437-m-01-part1_R1.fastq.gz" --R2 "$TRIM/$SET/260730-r0437-m-01-part1_R2.fastq.gz" \
  --untreated --R1 "$TRIM/$SET/260730-r0437-c-01-part1_R1.fastq.gz" --R2 "$TRIM/$SET/260730-r0437-c-01-part1_R2.fastq.gz" \
  --dms \
  --output-parsed-mutations \
  --per-read-histograms \
  --nproc 8 \
  --overwrite \
  --out "$OUT/r0437_p1_full_DMS"
```
The read depth QC check reports the fraction over the whole reference; for per-amplicon runs, read depth over the amplicon span only (Rmd depth plot).

Result 2026-12-14 (ShapeMapper v2.3.0, `fl` reads):

| metric | modified | untreated |
|---|---|---|
| input pairs | 49,347 | 45,772 |
| merged (BBMerge) | 78.3% | 77.0% |
| merge ambiguous | 21.6% | 23.0% |
| insert mode / mean | 393 / 391.6 | 393 / 392.7 |
| overall alignment | 82.5% | 81.7% |
| amplicon depth (primer pair 1) | 49k | 45k |
| reads with 0 mutations | 2.8% | 81.0% |
| median mutations per read | 5 | 0 |

Normalization factors: A 0.129, C 0.036, U 0.0195, G 0.0089.

| nt | depth >= 5000 (log) | depth pass within part1 (UTR 22-370) | high bg (>0.02) | above bg | highly reactive |
|---|---|---|---|---|---|
| A | 87/172 FAIL | 87/90 | 0 | 100% | 31.0% PASS |
| C | 68/127 FAIL | 68/68 | 0 | 83.8% | 4.4% FAIL |
| U | 95/146 FAIL | 95/98 | 0 | 89.5% | 26.3% PASS |
| G | 93/176 FAIL | 93/93 | 1 | 93.5% | 36.6% PASS |

Interpretation:
- Read depth FAIL is caused by the reference: the check counts all non-primer positions of the 665-nt full reference, including UTR 394-665 which this run does not cover. Within the part1 measurable span (22-370), 343/349 positions (98.3%) pass 5000. Not a data problem. The same FAIL is expected in 04c; 04d is the run where this check is meaningful.
- Unmerged pairs (~22%, BBMerge "ambiguous"): 96% of them do not align as pairs and ~50% of their mates do not align at all. Most likely R2 is quality-trimmed by ShapeMapper's QualityTrimmer to below the minimum length (R2 3' quality warnings and per-tile fail in FastQC), so only R1 aligns. These reads contribute R1 only (UTR 1-298); read-length bin 250-299 = 15-18%. Full-length merged reads = 78%.
- Signal: clear separation of modified vs untreated (median 5 vs 0 mutations per read; mutation rate above background for 84-100% of each nucleotide; background low).
- C "highly reactive" FAIL: same result as the 2026-07-30 single-end run. C has 3.6x lower normalization factor than A, but 84% of C positions are above background, so C signal is present but low. Possible causes: low N3-C reactivity under these conditions, many C in paired GC-rich helices (xrRNA region), or RT read-through of m3C (RT enzyme dependent). Does not prevent use of the profile.
- Profile accepted for part1.
- Reference choice (full vs part1-only): per-position mutation rates, depth and normalization use only positions with data, so they are expected to be the same with `usuv3utr-1.fa`; only the depth-check denominator and coordinates differ. Optional check: run 04b with `--target usuv3utr-1.fa` and compare `Norm_profile` for UTR 1-393.
- DMS mode is the correct mode for 4-nucleotide DMS conditions: it normalizes A, C, U, G separately and uses nucleotide-specific QC thresholds. Normalized values are relative within each nucleotide (C = 1 means as reactive as the most reactive Cs, not as A). The "highly reactive" threshold for C (0.05) is the same as for A, so a low C count fails it without indicating a problem. G (N7) signal is the weakest (factor 0.009); interpret G with care. Raw per-nucleotide rates: Rmd section 3b.

## 04c. part2 vs full reference
```bash
shapemapper \
  --name r0437_p2_full_DMS \
  --target "$REF/usuv3utr-full.fa" \
  --amplicon --primers "$REF/primers-part2.txt" \
  --modified  --R1 "$TRIM/$SET/261029-r0437-m-01-part2_R1.fastq.gz" --R2 "$TRIM/$SET/261029-r0437-m-01-part2_R2.fastq.gz" \
  --untreated --R1 "$TRIM/$SET/260730-r0437-c-01-part2_R1.fastq.gz" --R2 "$TRIM/$SET/260730-r0437-c-01-part2_R2.fastq.gz" \
  --dms \
  --output-parsed-mutations \
  --per-read-histograms \
  --nproc 8 \
  --overwrite \
  --out "$OUT/r0437_p2_full_DMS"
```

Result 2026-12-14 (04c, ShapeMapper v2.3.0, `fl` reads):

| metric | modified (Oct) | untreated (Jul) |
|---|---|---|
| input pairs | 18,713 | 19,901 |
| merged (BBMerge) | 94.4% | 93.6% |
| insert mode / mean | 407 / 405.7 | 407 / 401.3 |
| overall alignment | 96.7% | 94.5% |
| amplicon depth (primer pair 1) | 18k | 18k |
| reads with 0 mutations | 1.9% | 74.7% |
| median mutations per read | 8 | 0 |

Normalization factors: A 0.169, C 0.068, U 0.0213, G 0.0078 (part1, 04b: A 0.129, C 0.036, U 0.0195, G 0.0089).

| nt | depth >= 5000 within part2 (UTR 277-644) | high bg (>0.02) | above bg | highly reactive |
|---|---|---|---|---|
| A | 100/101 | 0 | 100% | 48.0% PASS |
| C | 94/96 | 0 | 89.4% | 10.6% PASS |
| U | 62/63 | 0 | 71.0% | 22.6% PASS |
| G | 106/108 | 0 | 89.6% | 33.0% PASS |

Interpretation:
- Depth: 362/368 measurable part2 positions (98.4%) pass 5000. Log FAIL is the full-reference denominator (as in 04b).
- Merging 94% (vs 78% in part1): part2 R2 quality is better; nearly all reads are full-length merged 407-nt reads.
- Background: no high-background positions, although untreated (July) and modified (October) are from different sequencing runs. Untreated has 74.7% zero-mutation reads (part1 untreated 81.0%; part2 reads are 14 nt longer).
- Untreated has a small group of reads with 9-11 mutations (~0.4% of reads), which is the modified-read range. Possible low-level carry-over of modified reads (e.g. index misassignment in the July run, which also contained a part2 modified library). Effect on background < 1e-4 per nt; not corrected.
- Modified part2 reads carry more mutations (median 8 vs 5 in part1) and the A and C normalization factors are higher than in part1 (A 1.3x, C 1.9x). This can reflect different structure/composition of the regions or a different overall modification/RT read-through level (October RT). The overlap comparison (UTR 277-370; A 19, C 29, U 17, G 29 positions) decides whether 04d joint normalization is valid or part2 must be rescaled.
- Profile accepted for part2.

## 04d. combined
ShapeMapper takes one R1/R2 file per flag; concatenate amplicons per sample (gzip files concatenate directly). Same file order for R1 and R2 keeps mates paired.
```bash
CAT="$WORK/02_trim_combined"
mkdir -p "$CAT" && cd "$CAT"

for r in R1 R2; do
  cat "$TRIM/$SET"/260730-r0437-m-01-part1_${r}.fastq.gz "$TRIM/$SET"/261029-r0437-m-01-part2_${r}.fastq.gz \
      > r0437-m-01-both_${r}.fastq.gz
  cat "$TRIM/$SET"/260730-r0437-c-01-part1_${r}.fastq.gz "$TRIM/$SET"/260730-r0437-c-01-part2_${r}.fastq.gz \
      > r0437-c-01-both_${r}.fastq.gz
done

for fq in *.fastq.gz; do echo "$fq $(( $(zcat "$fq" | wc -l) / 4 ))"; done   # R1 = R2 per sample
```
These are real files in scratch; reproducible from `02_trim`, delete after the run if space is needed.

```bash
shapemapper \
  --name r0437_both_full_DMS \
  --target "$REF/usuv3utr-full.fa" \
  --amplicon --primers "$REF/primers-both.txt" \
  --modified  --R1 "$CAT/r0437-m-01-both_R1.fastq.gz" --R2 "$CAT/r0437-m-01-both_R2.fastq.gz" \
  --untreated --R1 "$CAT/r0437-c-01-both_R1.fastq.gz" --R2 "$CAT/r0437-c-01-both_R2.fastq.gz" \
  --dms \
  --output-parsed-mutations \
  --per-read-histograms \
  --nproc 8 \
  --overwrite \
  --out "$OUT/r0437_both_full_DMS"
```
Not measurable (2026-12-14, from `fill_primer_sites.py` on the combined profile): 48 positions, **1-24 and 642-665** only, plus position 220. So ShapeMapper's `--amplicon` with two primer pairs blanks a window at each end of the reference (each primer site plus 3 nt) and leaves the two internal primer sites with data: the other amplicon's reads cover them and the profile keeps their values. 617 of 665 positions carry a reactivity value.

| site | in the combined profile |
|---|---|
| 1-21 (P1 fwd), blanked as 1-24 | no data |
| 259-276 (P2 fwd) | has data (from the part2 reads of this run) |
| 371-393 (P1 rev) | has data |
| 645-665 (P2 rev), blanked as 642-665 | no data |

(An earlier reading of the QC denominators, A 159 + C 122 + U 140 + G 161 = 582, was taken to mean all four sites were blanked. The profile itself shows 617 positions with values, so the QC checks must apply a further filter of their own; what that filter is has not been established. The profile is what the restraint files are built from.)

Record from each log: alignment rate, % nt >= 5000 depth within amplicon, reactivity QC by nucleotide.
```
run                    align_rate   depth_pass   notes
r0437_p1_full_DMS
r0437_p2_full_DMS
r0437_both_full_DMS
```

Result 2026-12-14 (04d, combined): all DMS-mode QC checks PASS for A, C, U, G.

| metric | modified | untreated |
|---|---|---|
| input pairs | 68,060 | 65,673 |
| merged | 82.8% | 82.1% |
| overall alignment | 86.0% | 85.2% |
| depth, primer pair 1 / 2 | 49k / 18k | 45k / 18k |

| nt | depth >= 5000 | high bg | above bg | highly reactive |
|---|---|---|---|---|
| A | 157/159 | 0 | 100% | 40.1% |
| C | 122/122 | 0 | 87.7% | 9.0% |
| U | 139/140 | 0 | 84.2% | 25.9% |
| G | 158/161 | 1 | 92.4% | 35.4% |

Normalization factors (combined / part1 / part2): A 0.150 / 0.129 / 0.169; C 0.064 / 0.036 / 0.068; U 0.0216 / 0.0195 / 0.0213; G 0.0092 / 0.0089 / 0.0078.
- C factor in the combined run is set mainly by part2 C positions. If part2 has a higher overall signal level than part1 (October vs July RT), part1 C values are compressed ~1.8x in the combined profile. The overlap comparison (Rmd section 4, UTR 277-370) tests this.

Overlap result 2026-12-14 (Rmd, un-normalized `Reactivity_profile`, positions with depth >= 5000 in both runs, n = 88):
- Pearson r = 0.976, Spearman rho = 0.919, slope part1 ~ part2 (through origin) = 1.126.
- Median untreated rate: part1 0.00052, part2 0.00048. Median modified rate: part1 0.0019, part2 0.0023.
- The two amplicons measure the same raw signal level in the overlap (part1 ~13% higher). The higher part2 normalization factors therefore come from the region 394-665 containing more highly reactive nucleotides, not from a different signal level in the October prep.
- Consequence: joint normalization (04d) is valid and is the consistent choice. Separate normalization would scale each amplicon to its own most reactive positions, putting part1 values (especially C, factor 0.036 vs 0.068) on a ~1.8x higher scale than part2 for the same raw signal.
- Decision: use `r0437_both_full_DMS` for folding and figures.

# 05_fold
Input: combined profile `r0437_both_full_DMS` (joint normalization validated by the overlap check).
Tools as set up for the virome analysis (separate samples; same tools): RNAstructure in `rnastruct` env; SuperFold clone at `/groups/as6282_gp/scratch_bkup/jgg2144/Superfold`, `superfold` env (Python 2.7), set up Oct 12.

```bash
ROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
WORK="$ROOT/work-Helen"
REF="$ROOT/data/refseqs/usuv"
SM="$WORK/04_shapemapper/out/r0437_both_full_DMS"
FOLD="$WORK/05_fold"
SF=/groups/as6282_gp/scratch_bkup/jgg2144/Superfold
mkdir -p "$FOLD"
ls "$SM"      # record which restraint files ShapeMapper wrote (.map, .shape, .dms, .dmsnt, _varna_colors.txt)
```

### 05.0 Environment check (cluster installs can be removed; check before running)
```bash
source /apps/ohpc/pub/apps/conda/3/etc/profile.d/conda.sh
conda env list | grep -e rnastruct -e superfold

conda activate rnastruct
which ShapeKnots ct2dot Fold partition ProbabilityPlot
echo "DATAPATH=$DATAPATH"; ls "$CONDA_PREFIX/share/rnastructure/data_tables" | head -3

conda activate superfold
python --version                                   # 2.7.x
python -c "import numpy, matplotlib; print('numpy', numpy.__version__, 'matplotlib', matplotlib.__version__)"
ls /groups/as6282_gp/scratch_bkup/jgg2144/Superfold/Superfold.py
conda deactivate
```
If missing, reinstall (as on Oct 12):
```bash
# RNAstructure (ShapeKnots, Fold, partition, ct2dot)
conda create -n rnastruct -c bioconda rnastructure
# SuperFold
cd /groups/as6282_gp/scratch_bkup/jgg2144
git clone https://github.com/Weeks-UNC/Superfold.git
conda create -n superfold -c conda-forge python=2.7 numpy matplotlib
```
Result 2026-12-14: all present. Envs `rnastruct`, `rnastruct66`, `superfold`. ShapeKnots, ct2dot, Fold, partition, ProbabilityPlot in `~/.conda/envs/rnastruct/bin/`. superfold: Python 2.7.15, numpy 1.16.5, matplotlib 2.2.5; `Superfold.py` present. `07b_superfold.sbatch` uses `rnastruct` (RNAstructure 6.5); `rnastruct66` is a second RNAstructure install, check which one offers DMS-specific options (05c).

### 05a. Restraint files
ShapeMapper writes the restraint files for the combined run; used directly:
- `$SM/r0437_both_full_DMS_usuv3utr.dms`: ShapeKnots / RNAstructure input (`-sh`, as in July).
- `$SM/r0437_both_full_DMS_usuv3utr.map`: SuperFold input (nt, normalized reactivity, stderr, base; -999 = no data).
```bash
DMSF="$SM/r0437_both_full_DMS_usuv3utr.dms"
MAPF="$SM/r0437_both_full_DMS_usuv3utr.map"
wc -l "$DMSF" "$MAPF"
awk '$2 != -999 { n[$4]++ } END { for (b in n) print b, n[b] }' "$MAPF"   # restrained positions per base
```
Files in `$SM` (2026-12-14): `*_usuv3utr.dms`, `*_usuv3utr.map`, `*_usuv3utr_profile.txt`, `*_usuv3utr_varna_colors.txt`, `*_usuv3utr_ribosketch_colors.txt`, `*_usuv3utr_per-amplicon_abundance.txt`, `*_usuv3utr_profiles.pdf`, `*_usuv3utr_mapped_depths.pdf`, `*_usuv3utr_histograms.pdf`, `*_{Modified,Untreated}_usuv3utr_parsed.mut`. No `.dmsnt` and no `.shape`, so ShapeKnots uses the `.dms` with `-sh` (as in July) and SuperFold uses the `.map`.

### 05b. ShapeKnots (pseudoknots)
```bash
conda activate rnastruct
ShapeKnots \
  "$REF/usuv3utr-full-RNA.fa" \
  "$FOLD/shapeknots.ct" \
  -sh "$DMSF" \
  -m 10 -p 20 -w 5

n=$(grep -c "ENERGY" "$FOLD/shapeknots.ct"); echo "$n structures"
for i in $(seq 1 "$n"); do
  ct2dot "$FOLD/shapeknots.ct" "$i" "$FOLD/shapeknots_${i}.dbn"
done
grep ENERGY "$FOLD/shapeknots.ct"
```

### 05c. RNAstructure DMS-specific restraints (optional comparison, no pseudoknots)
```bash
for env in rnastruct rnastruct66; do
  conda activate "$env"
  echo "== $env"; Fold -h 2>&1 | grep -i dms; ShapeKnots -h 2>&1 | grep -i dms
done
conda activate rnastruct
# if a DMS option is listed (e.g. -dms / -dmsnt), fold with it and compare to 05b:
#   Fold "$REF/usuv3utr-full-RNA.fa" "$FOLD/fold_dms.ct" -dms "$DMSF"
```

### 05d. SuperFold (pairing probability, Shannon entropy)
Pipeline from the virome analysis: `scripts/07b_superfold.sbatch` (SuperFold call `python Superfold.py <rna>.map --np <cpus> --noPVclient`, RNAstructure from `rnastruct`). The sbatch reads `$S07_DIR/maps/<rna>.map` and `$S07_DIR/rnas.txt`.
```bash
SFW="$FOLD/superfold"
mkdir -p "$SFW/maps"
cp "$MAPF" "$SFW/maps/usuv3utr.map"
echo "usuv3utr" > "$SFW/rnas.txt"

cd "$ROOT"; mkdir -p logs
sbatch --array=1 --export=ALL,S07_DIR="$SFW" scripts/07b_superfold.sbatch
squeue -u jgg2144
```
Output: `$SFW/superfold/usuv3utr/results/` (`shannon_*.txt`, `merged_*.dp`, `merged_*.ct`, figures, `superfold_status.txt`). Logs: `$ROOT/logs/superfold_<job>_1.out/.err`. `regions_step_failed` in the status file still leaves the entropy, probability and structure files usable.

### 05e. Compare models and export
```bash
conda activate rnastruct
cat "$SFW"/superfold/usuv3utr/results/superfold_status.txt
ct2dot "$SFW"/superfold/usuv3utr/results/merged_*.ct 1 "$FOLD/superfold_mfe.dbn"
for f in "$FOLD"/shapeknots_1.dbn "$FOLD"/shapeknots_2.dbn "$FOLD"/shapeknots_3.dbn "$FOLD"/superfold_mfe.dbn; do
  echo "== $f"; tail -1 "$f"
done
```
Check per model: xrRNA1 (UTR 149-220) and xrRNA2 (302-366) pseudoknots present; primer-site ends (no data) not forced into helices that drive the fold.

Download to local `usuv_dms/dms/`: selected `.dbn` files, `$SM/r0437_both_full_DMS_usuv3utr_varna_colors.txt`, and SuperFold `shannon_*.txt` / `merged_*.dp`. VARNA exports and manually edited `.dbn` files go to `$WORK/05_datavis_varna/` (as for the July 300-nt structure).

Result 2026-12-14:
- ShapeKnots (`-sh` with ShapeMapper `.dms`, -m 10 -p 20 -w 5): 10 structures, pseudo-free energies -438.5 to -432.3.
- SuperFold (job 2077944): status ok, exit 0.
- Agreement: SuperFold MFE shares all 212 of its pairs with ShapeKnots model 1 (217 pairs); models 2 and 3 share 209 and 199 pairs with model 1. Differences are confined to UTR ~140-160 and ~290-375 (helix closure between the two xrRNA regions).
- Only pseudoknot predicted (ShapeKnots models 1-3): UTR 490-494 `GCUGU` with 551-555 `ACAGC`, in the downstream region that contains the duplicated sequence (426-447 / 502-523). Not present in the SuperFold MFE (SuperFold does not predict pseudoknots).
- No pseudoknot predicted in xrRNA1 (149-220) or xrRNA2 (302-366), as in the July 300-nt fold. Model 1 pairs UTR 170-172 with 377-379 and 353 with 367 (pairs leaving the annotated xrRNA spans).
- Next: transfer the manually added xrRNA pseudoknot pairs from `05_datavis_varna/r0437_300_DMS_3-manual.dbn` (UTR 1-300 = same coordinates) onto the full-UTR model; VARNA with `r0437_both_full_DMS_usuv3utr_varna_colors.txt`.

### 05e-2. Manual xrRNA pseudoknots on the full-UTR model
Domain boundaries (inclusive, UTR coordinates): xrRNA1 146-220, xrRNA2 305-367.

**xrRNA1** - transferred from `05_datavis_varna/r0437_300_DMS_3-manual.dbn` (July, UTR 1-300, same coordinates). Pseudoknot there: 175-181 `GUUGAGU` with 199-205 `CAACUCA` (7 bp). Script `$ROOT/scripts/transfer_pairs.py` (standard-library Python 3) removes every model pair with an end in the region, adds the donor pairs inside it (bracket types kept), checks the sequence and lists what it dropped.
```bash
python3 "$ROOT/scripts/transfer_pairs.py" \
  "$FOLD/shapeknots_1.dbn" \
  "$WORK/05_datavis_varna/r0437_300_DMS_3-manual.dbn" \
  --start 146 --end 220 \
  -o "$FOLD/shapeknots_1_xr1manual.dbn"
```
Result: 27 pairs removed, 26 added, 216 total. Boundary-crossing pairs removed: 142-150, 143-149, 144-148 (small hairpin) and 170-379, 171-378, 172-377 (so 377-379 become unpaired).

**xrRNA2** - pseudoknot 329-332 `GCCA` with 349-352 `UGGC` (4 bp; reverse complement confirmed against the reference, exact over 4 nt, breaks at 5). 329-332 are unpaired in ShapeKnots model 1, but 349, 350 and 351 are paired there in the helix 302-306/347-351 (`CCGUG`/`UAUGG`). Script `$ROOT/scripts/add_pseudoknot.py` (standard-library Python 3) adds a helix and removes whatever occupied those positions; it checks complementarity, re-letters bracket types so the output parses back to the intended pairs, and reports removed and orphaned positions.
```bash
python3 "$ROOT/scripts/add_pseudoknot.py" \
  "$FOLD/shapeknots_1_xr1manual.dbn" \
  --pair 329-332:349-352 \
  -o "$FOLD/shapeknots_1_xr1_xr2manual.dbn"
```
Result 2026-12-14: 3 pairs removed (302-351, 303-350, 304-349; 302-304 now unpaired), 4 added (329G-352C, 330C-351G, 331C-350G, 332A-349U), 217 total. Crossing helices in the output: 175-181/199-205 (xrRNA1), 329-332/349-352 (xrRNA2), 490-494/551-555 (ShapeKnots, downstream repeat). Only `()` and `[]` are used, so VARNA reads the file.

Resulting region (positions 302-370):

Resulting region (positions 302-370):
```
seq  CCGUGUCAGGCCGCAAAGCGCCACUUCGCCAAGGAGUGCAGCCUGUAUGGCCCCAGGAGGACUGGGUUA
in   (((((.((((((((...))).((((((.....))))))..)))))))))).(((((.....)))))...
out  ...((.((((((((...))).(((((({{{{.))))))..)))))))}}}}(((((.....)))))...
```
Combined model: `shapeknots_1_xr1_xr2manual.dbn` (ShapeKnots model 1 + manual xrRNA1 + manual xrRNA2 pseudoknot). Save in `05_datavis_varna/` with the VARNA exports.

To add a further helix by hand later, rerun `add_pseudoknot.py` on the output with another `--pair`; several `--pair` options in one call are also allowed.

**Edits after the first VARNA look (2026-12-14)** - `add_pseudoknot.py` extended with `--unpair A-B` (removes every pair with an end in the range; applied before `--pair`). Copy the updated script to `$ROOT/scripts/`.
```bash
python3 "$ROOT/scripts/add_pseudoknot.py" \
  "$FOLD/shapeknots_1_xr1_xr2manual.dbn" \
  --unpair 305-307 --unpair 14-20 \
  -o "$FOLD/shapeknots_1_xr1_xr2manual_v2.dbn"
```
- 305-307 unpaired: removed 305-348 and 306-347 (307 was already unpaired). These are the 5' bases of xrRNA2's PK1, left unpaired for now.
- 14-20 / 381-387 removed (7 bp, `GGGUUUU`/`AAGGCCC`): a long-range helix between the 5' end and the end of part1 that obscured the diagram.
- 9 pairs removed, 208 total. The three crossing helices are unchanged (175-181/199-205, 329-332/349-352, 490-494/551-555).

**PK1 helices, for later** - both are complementary in the reference: xrRNA1 146A-191U, 147G-190C; xrRNA2 305U-341A, 306G-340C. Adding them is one command (tested, 212 pairs):
```bash
python3 "$ROOT/scripts/add_pseudoknot.py" \
  "$FOLD/shapeknots_1_xr1_xr2manual_v2.dbn" \
  --pair 146-147:190-191 --pair 305-306:340-341 \
  -o "$FOLD/shapeknots_1_pk1pk2.dbn"
```
Adding them makes the enclosing helices 149-153/192-196 and 308-312/342-346 crossing (the 5' bases thread through them, the expected xrRNA topology), so the output needs three bracket types `()`, `[]`, `{}`.

**Unpaired data-free positions (2026-12-14)** - only 1-24 and 642-665 lack reactivity, so only helices there rest on sequence alone. Positions 7-13 unpaired on request:
```bash
python3 "$SCRIPTS/add_pseudoknot.py" \
  "$FOLD/shapeknots_1_xr1_xr2manual_v2.dbn" \
  --unpair 7-13 \
  -o "$FOLD/shapeknots_1_xr1_xr2manual_v3.dbn"
```
Removed 7-544 ... 13-538 (7 bp); 201 pairs. Model after this step: `shapeknots_1_xr1_xr2manual_v3.dbn`.

Pairs remaining in the data-free regions of v3:
| region | pairs |
|---|---|
| 1-24 | 24-140 only |
| 642-665 | 19 pairs with 584-607: the 3'-terminal stem-loop |

The 3' stem-loop is well supported independently of these data, so keep it. `shapeknots_1_noprimerpairs.dbn` (all four sites unpaired, 171 pairs) removes it and also removes data-supported helices at 259-276 and 371-393; it is kept only as a comparison and is **not** the figure model.

Helices at 259-276 (253-257/272-276, hairpin 262-264/268-270) and 371-393 (388-393/454-459) **are** restrained by data in this run, so they stay.

Note on the two domains: UTR 213-222 and 360-369 share `GGACUGGGUU`; 147-154 and 306-313 share `GUCAGGCC`. The helix 353-357/363-367 (`CCCAG`/`CUGGG`) is the same sequence and helix as xrRNA1 206-210/216-220, and in both domains the pseudoknot 3' side sits immediately upstream of it (xrRNA1 199-205, xrRNA2 349-352), consistent with the two xrRNAs being duplicated copies.

### 05f. Historical: part1 300-nt fold (2026-07-31, single-end data)
- ShapeKnots in `rnastruct` on `usuv3utr-1-300-RNA.fa` with `-sh r0437_300_DMS_usuv3utrpt1_300.dms -m 10 -p 20 -w 5`; output in `$WORK/04_shapemapper/out/r0437_300base_DMS_mode/` (note: the ShapeMapper run itself was named `r0437_300_DMS`).
- 10 structures; all converted with `ct2dot` (`r0437_300_DMS_1..10.dbn`); structures 1-3 and `r0437_300_DMS_usuv3utrpt1_300_varna_colors.txt` downloaded.
- VARNA: open `.dbn`; Color map > Load values > `_varna_colors.txt`; style white (low) to dark red (high).
- xrRNA pseudoknot added manually to the dot-bracket: `r0437_300_DMS_3-manual.dbn`, `r0437_300_DMS_3-manual-2.dbn`.
- Files in `$WORK/05_datavis_varna/`: the `.dbn` files above, `r0437-300base-DMSmode-usuv-manualxr-20260731(-2).png/.svg`.
- Result: reactivity matched known structured regions; xrRNA2 cut off at 300 nt.

# 06_figures
### Arc diagram + reactivity + depth + overlap concordance (R)
`usuv3utr_dms_plots.Rmd`. Download locally:
- `r0437_both_full_DMS_usuv3utr_profile.txt`, `r0437_p1_full_DMS_usuv3utr_profile.txt`, `r0437_p2_full_DMS_usuv3utr_profile.txt` (from `$OUT/*/`)
- selected `.dbn` (e.g. `shapeknots_1.dbn` or `probknot.dbn`) and `pairprob.txt` from `$F`
Local layout, `/Users/jeaninegezelle/Desktop/xrrna_shape/usuv_dms/` (paths in the Rmd `params` are relative to this folder):
```
usuv3utr_dms_plots.Rmd        usuv3utr_dms_plots.html
profiles/     r0437_{p1,p2,both}_full_DMS_usuv3utr_profile.txt
dms/          r0437_{p1,p2,both}_full_DMS_usuv3utr.dms
varna_colors/ r0437_{p1,p2,both}_full_DMS_usuv3utr_varna_colors.txt
dbn/          shapeknots_1.dbn  shapeknots_2.dbn  shapeknots_3.dbn
              shapeknots_1_xr1manual.dbn  shapeknots_1_xr1_xr2manual.dbn
logs/
```
Rmd `params`: `prof_*` -> `profiles/`, `dbn` -> `dbn/shapeknots_1_xr1_xr2manual.dbn`. Cluster source: `$OUT = .../work-Helen/04_shapemapper/out`, `$FOLD = .../work-Helen/05_fold`. Section 6 (arc diagram) runs only when `params$dbn` is set.

### Secondary structure drawing
- VARNA (as before). Download to local `usuv_dms/dms/`: `shapeknots_1_xr1_xr2manual.dbn` (and `shapeknots_1.dbn`, `shapeknots_2.dbn`, `shapeknots_3.dbn` for comparison) and `$SM/r0437_both_full_DMS_usuv3utr_varna_colors.txt`.
```bash
# on the cluster: list what to fetch
ls "$FOLD"/shapeknots_1_xr1_xr2manual.dbn "$FOLD"/shapeknots_[123].dbn "$SM"/*_varna_colors.txt
```
```bash
# locally
mkdir -p ~/Desktop/xrrna_shape/usuv_dms/dms
scp "jgg2144@<cluster-host>:/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS/work-Helen/05_fold/shapeknots_1_xr1_xr2manual.dbn" ~/Desktop/xrrna_shape/usuv_dms/dms/
scp "jgg2144@<cluster-host>:/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS/work-Helen/05_fold/shapeknots_[123].dbn" ~/Desktop/xrrna_shape/usuv_dms/dms/
scp "jgg2144@<cluster-host>:/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS/work-Helen/04_shapemapper/out/r0437_both_full_DMS/r0437_both_full_DMS_usuv3utr_varna_colors.txt" ~/Desktop/xrrna_shape/usuv_dms/varna_colors/

java -jar /Users/jeaninegezelle/Applications/VARNA.jar
```
In VARNA: right click > File > Open > the `.dbn`; right click > Color map > Load values > `_varna_colors.txt`; Style: remove the intermediate colors, white (low) to dark red (high). The colors file covers all 665 positions, so it matches any full-UTR `.dbn`.
- For the full UTR, RNAcanvas (rnacanvas.app, web) handles long structures, allows manual layout of each domain, and accepts a per-nucleotide value list for coloring.
- Manual xrRNA pseudoknot edits: save as `*-manual.dbn` in `05_datavis_varna`.

### Figure made 2026-12-14
`261214image_shapeknots_1_xr1_xr2manual_v5.svg` - VARNA drawing of `shapeknots_1_xr1_xr2manual_v5.dbn`, nucleotides coloured by normalized DMS reactivity from `r0437_both_full_DMS_usuv3utr_varna_colors.txt` (white 0 to dark red 1). Whole 665-nt UTR, pseudoknot pairs drawn as straight lines across the layout. Domains visible: xrRNA1 around 146-220, xrRNA2 around 305-367, the duplicated downstream region 409-555 with the 490-494/551-555 and 412-416/541-545 crossing helices, and the 3'-terminal stem-loop 584-665. Still to do: arrange the domains, label xrRNA1/xrRNA2 and the pseudoknots, add the reactivity scale bar and a legend.

### 2026-07-30 result (part1, 300 nt, single-end)
Reactivity corresponds to known structured regions; xrRNA2 cut off at 300 nt. Full-UTR result should cover both xrRNAs.
