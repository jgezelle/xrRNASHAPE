# DMS-MaP analysis of USUV 3UTR
## test Azenta run analyzed Jul 30, 2026 
## detailed notes: 
Azenta run number `30-1358888413`
downloaded data by sFTP (I use **FileZilla**).

Azenta provides host, UN, PW. Either download locally (I did), or directly to cluster (I then copied it to HPC dir: `/groups/as6282_gp/data_bkup/jgg2144/20260730_azenta-30-1358888413-usutu-test`)

fastq files are under `/groups/as6282_gp/data_bkup/jgg2144/20260730_azenta-30-1358888413-usutu-test/00_fastq`

currently, they are named by PCR ('part1', 'part2') and DMS-treated or control ('pos'=treated, 'neg'=control)
- update naming convention when ordering to more clearly reflect sample parameters 

Link these imported files to the working directory: `/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS/work-Helen`

(using **symlinks**, from the data directory, and altering the naming convention in the process): 

### TODO: insert specs of sequencing run here: 
```
```

# 01_raw 
currently, only links the two files that actually had reads and can be compared to one another, the part 1 samples. 
```bash
ROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
WORK="$ROOT/work-Helen"
RAW="$WORK/01_raw"
mkdir -p "$RAW" && cd "$RAW"

SRC=/groups/as6282_gp/data_bkup/jgg2144/20260730_azenta-30-1358888413-usutu-test/00_fastq

ln -s "$SRC/neg1part1_R1_001.fastq.gz" \
260730-r0437-c-01-part1_R1.fastq.gz

ln -s "$SRC/pos2part1_R1_001.fastq.gz" \
260730-r0437-m-01-part1_R1.fastq.gz
```

also checked the md5 files quickly to see their integrity verification (azenta's):
```bash
cd "$SRC"
md5sum -c neg1part1_R1_001.fastq.gz.md5
md5sum -c pos2part1_R1_001.fastq.gz.md5
```
# 02_trim
### do a quick check for the partial adapter sequences, not sure if azenta removes these or not. 
```bash
cd "$RAW"

I5_SEQ="ACACTCTTTCCCTACACGACGCTCTTCCGATCT"
I7_SEQ="AGATCGGAAGAGCACACGTCTGAACTCCAGTC" # reverse complement

for fq in *_R1.fastq.gz; do
  total=$(zcat "$fq" | awk 'NR%4==2' | wc -l)
  i5_hits=$(zcat "$fq" | awk 'NR%4==2' | grep -c "$I5_SEQ")
  i7_hits=$(zcat "$fq" | awk 'NR%4==2' | grep -c "$I7_SEQ")
  echo "$fq: total=$total  i5_partial=$i5_hits  i7_partial=$i7_hits"
done
```

#### 0 counts for either, looks like Azenta already trimmed. So, do qc (which will also confirm this): 

### make sure `conda` environment is activated, and begin interactive job: 

```bash
srun --pty -t 04:00:00 -c 4 --mem=16G \
    --chdir=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS \
    /bin/bash -l
```
```bash
conda activate viromelib # my personal conda environment containing the necessary tools 
```
```bash
ROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
WORK="$ROOT/work-Helen"
RAW="$WORK/01_raw"
QC="$WORK/03_qc"
mkdir -p "$QC/raw"

fastqc -t 8 -o "$QC/raw" "$RAW"/*.fastq.gz
multiqc "$QC/raw" -o "$QC/raw"
```

local download of the html files, open for qc. 

quality is good, move forward with shapemapper. Need to have the proper reference sequence: 
"part 1" refseq: 
saved under `data/refseqs/usuv/usuv3utr-1.fa`
```
>usuv3utrpt1
GGATAAGTGTTTAGGGTTTTGTAATTTAATTGAATATGCAATGTGATTTGGTTGTAAATAATTGATTGTGTAGCTTCATTTAGTATTATTTTAGGATAGTAGAAGTTAAGGCTTTATTCAGTTATTTTATTTAATTGAATTTGATAGTCAGGCCAGGGTAACCTGCCACCGGAAGTTGAGTAGACGGTGCTGCCTGCGACTCAACCCCAGGCGGACTGGGTTAACAAAGCTGACCGTTGATGATAGGAAAGCCCCTCAGAACCGTTTCGGAGAGGGACCCTGCTTATTGGAAGCGTCCAGCCCGTGTCAGGCCGCAAAGCGCCACTTCGCCAAGGAGTGCAGCCTGTATGGCCCCAGGAGGACTGGGTTACCAAAGCCGAAAGGCCCCCACGG
```
RNA sequence is then: `data/refseqs/usuv/usuv3utr-1-RNA.fa`
```
>usuv3utrpt1
GGAUAAGUGUUUAGGGUUUUGUAAUUUAAUUGAAUAUGCAAUGUGAUUUGGUUGUAAAUAAUUGAUUGUGUAGCUUCAUUUAGUAUUAUUUUAGGAUAGUAGAAGUUAAGGCUUUAUUCAGUUAUUUUAUUUAAUUGAAUUUGAUAGUCAGGCCAGGGUAACCUGCCACCGGAAGUUGAGUAGACGGUGCUGCCUGCGACUCAACCCCAGGCGGACUGGGUUAACAAAGCUGACCGUUGAUGAUAGGAAAGCCCCUCAGAACCGUUUCGGAGAGGGACCCUGCUUAUUGGAAGCGUCCAGCCCGUGUCAGGCCGCAAAGCGCCACUUCGCCAAGGAGUGCAGCCUGUAUGGCCCCAGGAGGACUGGGUUACCAAAGCCGAAAGGCCCCCACGG
```


made the ref fasta files here: 
```bash
mkdir -p data/refseqs/usuv
nano data/refseqs/usuv/usuv3utr-1-RNA.fa
nano data/refseqs/usuv/usuv3utr-1.fa
```
# 04_shapemapper

note, shapemapper is not installed through conda, I had manually installed: 
```bash
which shapemapper
```
`/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/tools/shapemapper2/shapemapper`

### run shapemapper on four-base mode, since I used the higher pH conditions for mod at all four bases. 
```bash
ROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
WORK="$ROOT/work-Helen"
RAW="$WORK/01_raw"
REF="$ROOT/data/refseqs/usuv"
OUT="$WORK/04_shapemapper/out"
mkdir -p "$OUT"

shapemapper \
  --name r0437 \
  --target "$REF/usuv3utr-1.fa" \
  --modified --U "$RAW"/260730-r0437-m-*.fastq.gz \
  --untreated --U "$RAW"/260730-r0437-c-*.fastq.gz \
  --output-parsed-mutations \
  --per-read-histograms \
  --nproc 8 \
  --overwrite \
  --out "$OUT/r0437"
  ```
  in this case the globs resolve to the single `m` and `c` files each 

  `target` points at the DNA ref. 

  I also have the RNA `.fa` saved for later, for ShapeKnots folding in `05_fold`

  check the log for the alignment rate and qc warning blocks (will check/compare A/C vs. G/U reactivity)

 got warnings/fails: 

 for the read depth failure, in future amplicon with paired end might be necessary. 

 ```
Read depth check:
| 76.3% (300/393) nucleotides meet the minimum read depth of 5000
| FAIL: Read depths are too low for accurate reactivity profile creation.
|       The untreated sample is particulary low.
|       Check alignment stats to see the amount of target sequence present
|       in each sample. Better target enrichment or recovery and/or
|       additional sequencing could help solve this problem.
```
```
 Number highly reactive check:
| 50.0% (150/300) nucleotides show high apparent reactivity.
| WARNING: A/C nts are much more reactive than G/U
|          This may be a DMS experiment, in which case
|          DMS mode is recommended
 ```

 try DMS mode based on warnings: 
```bash
shapemapper \
  --name r0437_DMS_mode \
  --target "$REF/usuv3utr-1.fa" \
  --modified --U "$RAW"/260730-r0437-m-*.fastq.gz \
  --untreated --U "$RAW"/260730-r0437-c-*.fastq.gz \
  --dms \
  --output-parsed-mutations \
  --per-read-histograms \
  --nproc 8 \
  --overwrite \
  --out "$OUT/r0437_DMS_mode"
  # --output-parsed-mutations  and --per-read-histograms are diagnostic 
```
not sure DMS mode is better. now it's saying A and C has failures post-normalization. 

locally download the `r0437_DMS_mode_usuv3utrpt1_mapped_depths.pdf`

see that at 300 bases, the read count drops drastically. 

```bash
mkdir -p /groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS/data/refseqs/usuv

cat > /groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS/data/refseqs/usuv/usuv3utr-1-300.fa << 'EOF'
>usuv3utrpt1_300
GGATAAGTGTTTAGGGTTTTGTAATTTAATTGAATATGCAATGTGATTTGGTTGTAAATAATTGATTGTGTAGCTTCATTTAGTATTATTTTAGGATAGTAGAAGTTAAGGCTTTATTCAGTTATTTTATTTAATTGAATTTGATAGTCAGGCCAGGGTAACCTGCCACCGGAAGTTGAGTAGACGGTGCTGCCTGCGACTCAACCCCAGGCGGACTGGGTTAACAAAGCTGACCGTTGATGATAGGAAAGCCCCTCAGAACCGTTTCGGAGAGGGACCCTGCTTATTGGAAGCGTCCAG
EOF
```

### try shapemapper-DMS-mode with the shorter 300-base sequence: 
```bash
ROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
WORK="$ROOT/work-Helen"
RAW="$WORK/01_raw"
REF="$ROOT/data/refseqs/usuv"
OUT="$WORK/04_shapemapper/out"

shapemapper \
  --name r0437_300_DMS \
  --target "$REF/usuv3utr-1-300.fa" \
  --modified --U "$RAW"/260730-r0437-m-*.fastq.gz \
  --untreated --U "$RAW"/260730-r0437-c-*.fastq.gz \
  --dms \
  --output-parsed-mutations \
  --per-read-histograms \
  --nproc 8 \
  --overwrite \
  --out "$OUT/r0437_300_DMS"
```
look at log. 

looking a lot better. now, C is still failing at reactivity, but not due to read depth. maybe just very unreactive C bases. 

move forward with folding the 300-base version in the DMS mode. 

# 05_fold
### Run ShapeKnots in my `rnastruct` env 
use the `.dms` file (the mode's equiv of the .shape file)

**switch conda environments (RNAstructure contains ShapeKnots!)**

```bash 
conda activate rnastruct
which ShapeKnots
```
```bash
ROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
OUT="$ROOT/work-Helen/04_shapemapper/out/r0437_300base_DMS_mode"
cd "$ROOT"

ShapeKnots \
  "$ROOT/data/refseqs/usuv/usuv3utr-1-300-RNA.fa" \
  "$OUT/r0437_300_DMS.ct" \
  -sh "$OUT/r0437_300_DMS_usuv3utrpt1_300.dms" \
  -m 10 \
  -p 20 \
  -w 5
```
look at outputs: 
```bash
head -1 "$OUT/r0437_300_DMS.ct" # first row
grep -c "ENERGY" "$OUT/r0437_300_DMS.ct" 
```
how many structure entries are in the `.ct` file - each structure has one ENERGY header line 

10 possible structures were generated. (the max I set with `-m 10`)

convert all 10 structures to dot-bracket not. : 

```bash
OUT="/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS/work-Helen/04_shapemapper/out/r0437_300base_DMS_mode"

for i in $(seq 1 10); do
  ct2dot "$OUT/r0437_300_DMS.ct" "$i" "$OUT/r0437_300_DMS_${i}.dbn"
done

```
look at the free energy spread: 
```bash
for f in "$OUT"/r0437_300_DMS_*.dbn; do
  echo "== $f =="
  cat "$f"
  echo
done
```

### download and vis in VARNA 
```bash
cd $OUT
ls
```
download `r0437_300_DMS_1.dbn`, and 2 and 3 

download `r0437_300_DMS_usuv3utrpt1_300_varna_colors.txt` , will be the color map 

if not already using a local session, open VARNA: 
```bash
java -jar /Users/jeaninegezelle/Applications/VARNA.jar
```
right click, file, open -- upload structure -- choose the `.dbn` 

right click, color map, load values, open `_varna_colors.txt` to overlay DMS reactivity onto the structure 

can change depiction of the color map with the "style" -- I like to delete the rainbow colors, keep only the dark red at the end, white at the beginning. (go white to the dark red)  

manually put the xrrna into the dot bracket - see `r0437_300_DMS_3-manual.dbn` in `05_datavis_varna` dir, manually moved over from local. 

reactivity corresponds to known structured regions, but of course xr 2 is cut off at the 300-base mark. need both sequences to get full picture. but already looking good. 

