# DMS-MaP (mutational profiling) analysis of Xrn1 candidates 
### Mar 5, 2026 
### 2 RNAs (3 replicates per condition), 12 samples total <br>

**r0393 flavi nematode** <br>
`GGAUUAAUAUAAU` non-native 5'<br>

`GGCGUGAUUAUUUAGCCCGUCAGCUUGACGUUAACUGCCACUUUGGUUGAAGUGUGAUCAACCGUGCCUGGGGCGAGCAUAUCGGCCCAU` native <br>

`AAAGAAACAACAACAACAAC` non-native 3' <br>

**r0394 Beny** <br>
`GGAUUAAUAUAA` non-native 5' <br>

`UAUUUUAUUUUCUUUUGGUGUAAUCGUCCGAAGACGUUAAACUACACGUGAUUUCACGGUGUUCGGUGAGAAGAUUGUUUAACGGUGUUAC` native <br>

`AAAGAAACAACAACAACAAC` non-native 3' <br>


Stored full **DNA** reference sequences, including the non-native pieces: <br>
```bash
ROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
nano "$ROOT/data/refseqs/r0393.fa"
nano "$ROOT/data/refseqs/r0394.fa"
```

Follow naming convention: <br>
`YYMMDD-rNNNN-c/m-VV-A####_R1.fastq.gz` <br>
for Date - RNA ID - control(ethanol) vs mutant (DMS) - replicate - index code
Like replicates of c/m compared for mutational profiling. <br>

Folding conditions: 5 mM MgCl2 <br>

### establish environment: 
```bash
srun --pty -t 06:00:00 -c 4 --mem=16G \
    --chdir=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS \
    /bin/bash -l

conda activate viromelib

ROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
RAW="$ROOT/work/01_raw"
mkdir -p "$RAW" && cd "$RAW"

```
# 01_raw 
### link to raw files in data dir: 
```bash 
# from 01_raw: 

ln -s /groups/as6282_gp/data_bkup/jgg2144/20260302_Aviti_DMS_1MgVirome/Jeanine_reads/A3448/A3448_R1.fastq.gz \
260302-r0393-c-01-A3448_R1.fastq.gz
ln -s /groups/as6282_gp/data_bkup/jgg2144/20260302_Aviti_DMS_1MgVirome/Jeanine_reads/A3422/A3422_R1.fastq.gz \
260302-r0393-c-02-A3422_R1.fastq.gz
ln -s /groups/as6282_gp/data_bkup/jgg2144/20260302_Aviti_DMS_1MgVirome/Jeanine_reads/A3464/A3464_R1.fastq.gz \
260302-r0393-c-03-A3464_R1.fastq.gz
ln -s /groups/as6282_gp/data_bkup/jgg2144/20260302_Aviti_DMS_1MgVirome/Jeanine_reads/A3494/A3494_R1.fastq.gz \
260302-r0393-m-01-A3494_R1.fastq.gz
ln -s /groups/as6282_gp/data_bkup/jgg2144/20260302_Aviti_DMS_1MgVirome/Jeanine_reads/A3465/A3465_R1.fastq.gz \
260302-r0393-m-02-A3465_R1.fastq.gz
ln -s /groups/as6282_gp/data_bkup/jgg2144/20260302_Aviti_DMS_1MgVirome/Jeanine_reads/A3442/A3442_R1.fastq.gz \
260302-r0393-m-03-A3442_R1.fastq.gz
ln -s /groups/as6282_gp/data_bkup/jgg2144/20260302_Aviti_DMS_1MgVirome/Jeanine_reads/A3513/A3513_R1.fastq.gz \
260302-r0394-c-01-A3513_R1.fastq.gz
ln -s /groups/as6282_gp/data_bkup/jgg2144/20260302_Aviti_DMS_1MgVirome/Jeanine_reads/A3458/A3458_R1.fastq.gz \
260302-r0394-c-02-A3458_R1.fastq.gz
ln -s /groups/as6282_gp/data_bkup/jgg2144/20260302_Aviti_DMS_1MgVirome/Jeanine_reads/A3432/A3432_R1.fastq.gz \
260302-r0394-c-03-A3432_R1.fastq.gz
ln -s /groups/as6282_gp/data_bkup/jgg2144/20260302_Aviti_DMS_1MgVirome/Jeanine_reads/A3424/A3424_R1.fastq.gz \
260302-r0394-m-01-A3424_R1.fastq.gz
ln -s /groups/as6282_gp/data_bkup/jgg2144/20260302_Aviti_DMS_1MgVirome/Jeanine_reads/A3415/A3415_R1.fastq.gz \
260302-r0394-m-02-A3415_R1.fastq.gz
ln -s /groups/as6282_gp/data_bkup/jgg2144/20260302_Aviti_DMS_1MgVirome/Jeanine_reads/A3414/A3414_R1.fastq.gz \
260302-r0394-m-03-A3414_R1.fastq.gz
```

peek at data: 
```bash
zcat 260302-r0393-m-03-A3442_R1.fastq.gz | head -n 100
```
note 3' adaptor present: <br>
`AGATCGGAAGAGCACACGTCTGAACTCCAG` <br>

# 02_trim
 ```bash
ROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
RAW="$ROOT/work/01_raw"
TRIM="$ROOT/work/02_trim/cutadapt"
LOGS="$TRIM/logs"
mkdir -p "$TRIM" "$LOGS"
cd "$RAW"
```
define illumina adapter to trim: 
```bash
ADAPTER_3P="AGATCGGAAGAGCACACGTCTGAACTCCAG"
```
run cutadapt 
```bash
for fq in *_R1.fastq.gz; do
  base="${fq%.fastq.gz}"                    # only strips .fastq.gz from the name
  out="$TRIM/${base}.trim.fastq.gz"
  log="$LOGS/${base}.cutadapt.log"

  cutadapt \
    -a "$ADAPTER_3P" \
    -j 4 \
    -m 20 \
    --max-n 0 \
    --trim-n \
    -o "$out" \
    "$fq" \
    > "$log" 2>&1
done
```
```bash
peek: 
zcat "$TRIM/260302-r0393-m-03-A3442_R1.trim.fastq.gz" | head -n 40
```
adapter is removed. 
now, qc: 

# 03_qc
```bash
ROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
RAW="$ROOT/work/01_raw"
TRIM="$ROOT/work/02_trim/cutadapt"
QC="$ROOT/work/03_qc"
mkdir -p "$QC/post_trim"

fastqc -t 8 -o "$QC/post_trim" "$TRIM"/*.trim.fastq.gz
multiqc "$QC/post_trim" -o "$QC/post_trim"
```
# 04_shapemapper
```bash 
which shapemapper
```
`/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/tools/shapemapper2/shapemapper`

Note for future: should move intalled tools to users/jgg2144/tools for longer term storage. <br>

```bash
shapemapper --version
```
`ShapeMapper v2.3.0`

```bash
ROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
TRIM="$ROOT/work/02_trim/cutadapt"
REF="$ROOT/data/refseqs"
OUT="$ROOT/work/04_shapemapper/out"
mkdir -p "$OUT"

shapemapper \
  --name r0393_DMS \
  --target "$REF/r0393.fa" \
  --modified \
      --U "$TRIM"/260302-r0393-m-*.trim.fastq.gz \
  --untreated \
      --U "$TRIM"/260302-r0393-c-*.trim.fastq.gz \
  --dms \
  --per-read-histograms \
  --output-parsed-mutations \
  --pernt-norm-factor-threshold 10 \
  --nproc 8 \
  --overwrite \
  --out "$OUT/r0393"
```
Notes: <br>
received warning that reactivity for G and U were unexpected; this makes sense, because my pH 8 bicine buffer conditions were supposed to allow for reactivity at G and U residues also. <br>

Try without DMS mode: 
```bash 
shapemapper \
  --name r0393 \
  --target "$REF/r0393.fa" \
  --modified --U "$TRIM"/260302-r0393-m-*.trim.fastq.gz \
  --untreated --U "$TRIM"/260302-r0393-c-*.trim.fastq.gz \
  --output-parsed-mutations \
  --per-read-histograms \
  --nproc 8 \
  --overwrite \
  --out "$OUT/r0393_noDMSmode"
```
Notes: <br>
This was a passing run, no warnings. Continue with these settings for the four-base reactivity analysis. <br>

# 05_fold

### install RNAstructure (only done once)
```bash
cd /users/jgg2144
mkdir -p tools
cd tools

# Download RNAstructure (64-bit Linux text interfaces)
wget -O RNAstructureLinuxTextInterfaces64bit.tgz \
  https://rna.urmc.rochester.edu/Releases/5.8.1/RNAstructureLinuxTextInterfaces64bit.tgz

# Extract
tar -xzf RNAstructureLinuxTextInterfaces64bit.tgz

ls RNAstructure 
ls RNAstructure/exe # ls -lh RNAstructure/exe | head 
```
make the software callable anywhere (add to `.bashrc`): 
```bash 
nano ~/.bashrc
```
made these changes. <br>
below: 
```
# <<< mamba initialize <<<
export PATH="/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/tools/shapemapper2:$PATH"
```
add: 
```
# RNAstructure installation
export RNASTRUCTURE_HOME=/users/jgg2144/tools/RNAstructure
export DATAPATH=$RNASTRUCTURE_HOME/data_tables
export PATH=$RNASTRUCTURE_HOME/exe:$PATH
```
apply the changes: 
```bash
source ~/.bashrc
```
check: 
```bash
which ShapeKnots
which Fold
echo $DATAPATH
```

## Run RNAstructure
made .fa RNA version where the non-native pieces are lowercase, to force single-stranded in folding.: <br>

 `/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS/data/refseqs/r0393.shape.RNA.fa`

```bash
ROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
REF="$ROOT/data/refseqs"
OUT="$ROOT/work/04_shapemapper/out"
cd "$ROOT"
```
### Run ShapeKnots
```bash
ShapeKnots \
  "$REF/r0393.shape.RNA.fa" \
  "$OUT/r0393_noDMSmode/r0393.ct" \
  --SHAPE "$OUT/r0393_noDMSmode/r0393_r0393_flavi_nematode.shape" \
  -m 1
```
### Convert to dot bracket: 
```bash
ct2dot \
  "$OUT/r0393_noDMSmode/r0393.ct" \
  1 \
  "$OUT/r0393_noDMSmode/r0393.dbn"
```
the intended single-stranded ends still folded.. trying Shapemapper again with just the native piece. might not be the best approach but will try for folding. 
```bash
shapemapper \
  --name r0393.nat \
  --target "$REF/r0393.nat.fa" \
  --modified --U "$TRIM"/260302-r0393-m-*.trim.fastq.gz \
  --untreated --U "$TRIM"/260302-r0393-c-*.trim.fastq.gz \
  --output-parsed-mutations \
  --per-read-histograms \
  --nproc 8 \
  --overwrite \
  --out "$OUT/r0393_nat"
```
check alignment rate in log. still good <br>
try ShapeKnots again 

```bash
cd "$ROOT"

ShapeKnots \
  "$REF/r0393.nat.RNA.fa" \
  "$OUT/r0393_nat/r0393_nat.ct" \
  -sh "$OUT/r0393_nat/r0393.nat_r0393_flavi_nematode.shape" \
  -m 10 \
  -p 20 \
  -w 5
# -m 10 gives up to 10 structures ; -p 20 includes structures within 20% of the best energy; -w 5 avoids returning near-duplicates
```
Convert top structures to dot-bracket: 
```bash
ct2dot "$OUT/r0393_nat/r0393_nat.ct" 1 "$OUT/r0393_nat/r0393_nat_1.dbn"
ct2dot "$OUT/r0393_nat/r0393_nat.ct" 2 "$OUT/r0393_nat/r0393_nat_2.dbn"
```
(there were only two structures predicted). <br>

view the dot brackets: 
```bash
cat "$OUT/r0393_nat/r0393_nat_1.dbn"
cat "$OUT/r0393_nat/r0393_nat_2.dbn"
```

scp to local the dbn of the best structure, and the varna_colors.txt output of shapemapper for secondary structure visualization. <br>

launch VARNA on local: 
```bash
java -jar /Users/jeaninegezelle/Applications/VARNA.jar
```
### Mar 6, 2026 Analysis of Beny 
```bash
ROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
TRIM="$ROOT/work/02_trim/cutadapt"
REF="$ROOT/data/refseqs"
OUT="$ROOT/work/04_shapemapper/out"
```
### Shapemapper Native element: 

```bash
shapemapper \
  --name r0394.nat \
  --target "$REF/r0394.nat.fa" \
  --modified --U "$TRIM"/260302-r0394-m-*.trim.fastq.gz \
  --untreated --U "$TRIM"/260302-r0394-c-*.trim.fastq.gz \
  --output-parsed-mutations \
  --per-read-histograms \
  --nproc 8 \
  --overwrite \
  --out "$OUT/r0394_nat"
```
check alignment rate in log:  <br>
```
1324886 (99.20%) aligned exactly 1 time
```

```
| High background check:
| 2.2% (2/90) nucleotides have high background mutation rates.
| PASS: Not too many nucleotides with high background mutation rates.
| 
| Number highly reactive check:
| 57.8% (52/90) nucleotides show high apparent reactivity.
| WARNING: A/C nts are much more reactive than G/U
|          This may be a DMS experiment, in which case
|          DMS mode is recommended
```

Possible that the four-base conditions did not work for this RNA. In that case, use DMS mode...: <br>
```bash
shapemapper \
  --name r0394_nat_DMS \
  --target "$REF/r0394.nat.fa" \
  --modified \
      --U "$TRIM"/260302-r0394-m-*.trim.fastq.gz \
  --untreated \
      --U "$TRIM"/260302-r0394-c-*.trim.fastq.gz \
  --dms \
  --per-read-histograms \
  --output-parsed-mutations \
  --nproc 8 \
  --overwrite \
  --out "$OUT/r0394_nat_DMS"
  ```
```
Read depth check:
| 100.0% (21/21) nucleotides meet the minimum read depth of 5000
| PASS
| 
| High background check:
| 0.0% (0/21) nucleotides have high background mutation rates (>0.02) mutation rates.
| PASS: Not too many nucleotides with high background mutation rates.
| 
| Mutation rate check:
| 61.9% (13/21) nucleotides have mutation rates above background
| PASS: There is a clear difference in mutation rates between
|       modified and untreated samples.
| 
| Number highly reactive check:
| 9.5% (2/21) nucleotides have high modification rates (>0.002)
| PASS: The expected number of nucleotides (or more) are highly reactive
| 
| Normalized rate check:
| FAIL: No finite normalized rates present.
|       This is either due to the nucleotide failing to
|       pass the normalization factor cutoff of at least
|       0.002 or due to the nucleotide having less than
|       20 nucleotides with quality reactivity information.
|       Please refer to the NormProfile section of this log
|       file for clarification
| 
| 
| -----------------------------------------------------------------
| 
|       Nucleotide passes all quality control checks: 
|         A: False
|         C: False
|         U: False
|         G: False
| 
| 
|       A and/or C FAILURE: Possible causes:
|        - low sequencing depth
|        - DNA contamination
|        - poor mixing of chemical reagents and RNA and/or poor
|          reagent diffusion (if modifying in cells), resulting
|          in low modification rates
|        - expired reagents, resulting in low modification rates
|        - poor reverse transcription conditions, resulting in
|          low adduct read-through
|        - extremely highly structured RNA
| 
| Reactivity is none.
```
Try with norm-factor-threshold change: <br>
```bash

  shapemapper \
  --name r0394_DMS_normfactor \
  --target "$REF/r0394.nat.fa" \
  --modified \
      --U "$TRIM"/260302-r0394-m-*.trim.fastq.gz \
  --untreated \
      --U "$TRIM"/260302-r0394-c-*.trim.fastq.gz \
  --dms \
  --per-read-histograms \
  --output-parsed-mutations \
  --pernt-norm-factor-threshold 10 \
  --nproc 8 \
  --overwrite \
  --out "$OUT/r0394_DMS_normfactor"
  ```

# 05_fold
## Install RNAstructure in conda env
(some problem with exe from yesterday)
```bash
#within conda env viromelib: 
conda create -n rnastruct -c conda-forge -c bioconda rnastructure -y
conda activate rnastruct
```
```bash
find "$CONDA_PREFIX" -type d | grep data_tables
export DATAPATH="$CONDA_PREFIX/share/rnastructure/data_tables"
```
## Run RNAstructure

 `/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS/data/refseqs/r0394.nat.RNA.fa`

```bash
ROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
REF="$ROOT/data/refseqs"
OUT="$ROOT/work/04_shapemapper/out"
cd "$ROOT"
```

### ShapeKnots 
```bash

ShapeKnots \
  "$REF/r0394.nat.RNA.fa" \
  "$OUT/r0394_DMS_normfactor/r0394_DMS_normfactor.ct" \
  -sh "$OUT/r0394_DMS_normfactor/r0394_DMS_normfactor_r0394_beny.dms" \
  -m 1 \
  -w 5
# gives only best structure 
```
Convert top structure to dot-bracket: 
```bash
ct2dot \
  "$OUT/r0394_DMS_normfactor/r0394_DMS_normfactor.ct" \
  1 \
  "$OUT/r0394_DMS_normfactor/r0394_DMS_normfactor_1.dbn"
```

view the dot brackets: 
```bash
cat "$OUT/r0394_DMS_normfactor/r0394_DMS_normfactor_1.dbn"
```

scp to local the dbn of the best structure, and the varna_colors.txt output of shapemapper for secondary structure visualization. <br>

launch VARNA on local: 
```bash
java -jar /Users/jeaninegezelle/Applications/VARNA.jar
```

# analysis of viromelib DMS, 150x150
### Sep 3, 2026
### refer to metadata sheet in `data/metadata`
```bash
srun --pty -t 06:00:00 -c 4 --mem=16G \
    --chdir=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS/ \
    /bin/bash -l

conda activate viromelib

DMSROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS/
```
# 01_raw
```bash
SRC=/groups/as6282_gp/data_bkup/jgg2144/20260903_Aviti_150x150_flaviLib-DMS/ngs_data/Element_Biosciences_Aviti/AV100007/20260829_AV100007_082926_Sternberg_Aviti/083126_Bases2FastQ/Samples
VIROMERAW=/groups/as6282_gp/scratch_bkup/jgg2144/xrrna_seq/viromelib/work/01_raw
DMSRAW=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS/work/01_raw

mkdir -p "$VIROMERAW" "$DMSRAW"

ln -s ${SRC}/A3413/A3413_R1.fastq.gz $VIROMERAW/260903-r0441-10-R-3-A3413_R1.fastq.gz
ln -s ${SRC}/A3413/A3413_R2.fastq.gz $VIROMERAW/260903-r0441-10-R-3-A3413_R2.fastq.gz
ln -s ${SRC}/A3429/A3429_R1.fastq.gz $VIROMERAW/260903-r0441-10-X-3-A3429_R1.fastq.gz
ln -s ${SRC}/A3429/A3429_R2.fastq.gz $VIROMERAW/260903-r0441-10-X-3-A3429_R2.fastq.gz
ln -s ${SRC}/A3419/A3419_R1.fastq.gz $VIROMERAW/260903-r0441-10-R-4-A3419_R1.fastq.gz
ln -s ${SRC}/A3419/A3419_R2.fastq.gz $VIROMERAW/260903-r0441-10-R-4-A3419_R2.fastq.gz
ln -s ${SRC}/A3499/A3499_R1.fastq.gz $VIROMERAW/260903-r0441-10-X-4-A3499_R1.fastq.gz
ln -s ${SRC}/A3499/A3499_R2.fastq.gz $VIROMERAW/260903-r0441-10-X-4-A3499_R2.fastq.gz
ln -s ${SRC}/A3485/A3485_R1.fastq.gz $VIROMERAW/260903-r0441-01-R-3-A3485_R1.fastq.gz
ln -s ${SRC}/A3485/A3485_R2.fastq.gz $VIROMERAW/260903-r0441-01-R-3-A3485_R2.fastq.gz
ln -s ${SRC}/A3484/A3484_R1.fastq.gz $VIROMERAW/260903-r0441-01-X-3-A3484_R1.fastq.gz
ln -s ${SRC}/A3484/A3484_R2.fastq.gz $VIROMERAW/260903-r0441-01-X-3-A3484_R2.fastq.gz
ln -s ${SRC}/A3483/A3483_R1.fastq.gz $VIROMERAW/260903-r0441-01-R-4-A3483_R1.fastq.gz
ln -s ${SRC}/A3483/A3483_R2.fastq.gz $VIROMERAW/260903-r0441-01-R-4-A3483_R2.fastq.gz
ln -s ${SRC}/A3466/A3466_R1.fastq.gz $VIROMERAW/260903-r0441-01-X-4-A3466_R1.fastq.gz
ln -s ${SRC}/A3466/A3466_R2.fastq.gz $VIROMERAW/260903-r0441-01-X-4-A3466_R2.fastq.gz
ln -s ${SRC}/A3498/A3498_R1.fastq.gz $VIROMERAW/260903-r0416-10-R-1-A3498_R1.fastq.gz
ln -s ${SRC}/A3498/A3498_R2.fastq.gz $VIROMERAW/260903-r0416-10-R-1-A3498_R2.fastq.gz
ln -s ${SRC}/A3479/A3479_R1.fastq.gz $VIROMERAW/260903-r0416-10-X-1-A3479_R1.fastq.gz
ln -s ${SRC}/A3479/A3479_R2.fastq.gz $VIROMERAW/260903-r0416-10-X-1-A3479_R2.fastq.gz
ln -s ${SRC}/A3478/A3478_R1.fastq.gz $VIROMERAW/260903-r0416-10-R-2-A3478_R1.fastq.gz
ln -s ${SRC}/A3478/A3478_R2.fastq.gz $VIROMERAW/260903-r0416-10-R-2-A3478_R2.fastq.gz
ln -s ${SRC}/A3476/A3476_R1.fastq.gz $VIROMERAW/260903-r0416-10-X-2-A3476_R1.fastq.gz
ln -s ${SRC}/A3476/A3476_R2.fastq.gz $VIROMERAW/260903-r0416-10-X-2-A3476_R2.fastq.gz
ln -s ${SRC}/A3467/A3467_R1.fastq.gz $VIROMERAW/260903-r0416-01-R-1-A3467_R1.fastq.gz
ln -s ${SRC}/A3467/A3467_R2.fastq.gz $VIROMERAW/260903-r0416-01-R-1-A3467_R2.fastq.gz
ln -s ${SRC}/A3462/A3462_R1.fastq.gz $VIROMERAW/260903-r0416-01-X-1-A3462_R1.fastq.gz
ln -s ${SRC}/A3462/A3462_R2.fastq.gz $VIROMERAW/260903-r0416-01-X-1-A3462_R2.fastq.gz
ln -s ${SRC}/A3434/A3434_R1.fastq.gz $VIROMERAW/260903-r0416-01-R-2-A3434_R1.fastq.gz
ln -s ${SRC}/A3434/A3434_R2.fastq.gz $VIROMERAW/260903-r0416-01-R-2-A3434_R2.fastq.gz
ln -s ${SRC}/A3427/A3427_R1.fastq.gz $VIROMERAW/260903-r0416-01-X-2-A3427_R1.fastq.gz
ln -s ${SRC}/A3427/A3427_R2.fastq.gz $VIROMERAW/260903-r0416-01-X-2-A3427_R2.fastq.gz
ln -s ${SRC}/A3422/A3422_R1.fastq.gz $DMSRAW/260903-r0328-c-02-A3422_R1.fastq.gz
ln -s ${SRC}/A3422/A3422_R2.fastq.gz $DMSRAW/260903-r0328-c-02-A3422_R2.fastq.gz
ln -s ${SRC}/A3464/A3464_R1.fastq.gz $DMSRAW/260903-r0328-c-03-A3464_R1.fastq.gz
ln -s ${SRC}/A3464/A3464_R2.fastq.gz $DMSRAW/260903-r0328-c-03-A3464_R2.fastq.gz
ln -s ${SRC}/A3494/A3494_R1.fastq.gz $DMSRAW/260903-r0328-m-01-A3494_R1.fastq.gz
ln -s ${SRC}/A3494/A3494_R2.fastq.gz $DMSRAW/260903-r0328-m-01-A3494_R2.fastq.gz
ln -s ${SRC}/A3465/A3465_R1.fastq.gz $DMSRAW/260903-r0328-m-02-A3465_R1.fastq.gz
ln -s ${SRC}/A3465/A3465_R2.fastq.gz $DMSRAW/260903-r0328-m-02-A3465_R2.fastq.gz
ln -s ${SRC}/A3442/A3442_R1.fastq.gz $DMSRAW/260903-r0328-m-03-A3442_R1.fastq.gz
ln -s ${SRC}/A3442/A3442_R2.fastq.gz $DMSRAW/260903-r0328-m-03-A3442_R2.fastq.gz
ln -s ${SRC}/A3513/A3513_R1.fastq.gz $DMSRAW/260903-r0427-c-01-A3513_R1.fastq.gz
ln -s ${SRC}/A3513/A3513_R2.fastq.gz $DMSRAW/260903-r0427-c-01-A3513_R2.fastq.gz
ln -s ${SRC}/A3458/A3458_R1.fastq.gz $DMSRAW/260903-r0427-c-02-A3458_R1.fastq.gz
ln -s ${SRC}/A3458/A3458_R2.fastq.gz $DMSRAW/260903-r0427-c-02-A3458_R2.fastq.gz
ln -s ${SRC}/A3432/A3432_R1.fastq.gz $DMSRAW/260903-r0427-c-03-A3432_R1.fastq.gz
ln -s ${SRC}/A3432/A3432_R2.fastq.gz $DMSRAW/260903-r0427-c-03-A3432_R2.fastq.gz
ln -s ${SRC}/A3424/A3424_R1.fastq.gz $DMSRAW/260903-r0427-m-01-A3424_R1.fastq.gz
ln -s ${SRC}/A3424/A3424_R2.fastq.gz $DMSRAW/260903-r0427-m-01-A3424_R2.fastq.gz
ln -s ${SRC}/A3415/A3415_R1.fastq.gz $DMSRAW/260903-r0427-m-02-A3415_R1.fastq.gz
ln -s ${SRC}/A3415/A3415_R2.fastq.gz $DMSRAW/260903-r0427-m-02-A3415_R2.fastq.gz
ln -s ${SRC}/A3414/A3414_R1.fastq.gz $DMSRAW/260903-r0427-m-03-A3414_R1.fastq.gz
ln -s ${SRC}/A3414/A3414_R2.fastq.gz $DMSRAW/260903-r0427-m-03-A3414_R2.fastq.gz
ln -s ${SRC}/A3472/A3472_R1.fastq.gz $DMSRAW/260903-r0367-c-01-A3472_R1.fastq.gz
ln -s ${SRC}/A3472/A3472_R2.fastq.gz $DMSRAW/260903-r0367-c-01-A3472_R2.fastq.gz
ln -s ${SRC}/A3469/A3469_R1.fastq.gz $DMSRAW/260903-r0367-c-02-A3469_R1.fastq.gz
ln -s ${SRC}/A3469/A3469_R2.fastq.gz $DMSRAW/260903-r0367-c-02-A3469_R2.fastq.gz
ln -s ${SRC}/A3468/A3468_R1.fastq.gz $DMSRAW/260903-r0367-c-03-A3468_R1.fastq.gz
ln -s ${SRC}/A3468/A3468_R2.fastq.gz $DMSRAW/260903-r0367-c-03-A3468_R2.fastq.gz
ln -s ${SRC}/A3457/A3457_R1.fastq.gz $DMSRAW/260903-r0367-m-01-A3457_R1.fastq.gz
ln -s ${SRC}/A3457/A3457_R2.fastq.gz $DMSRAW/260903-r0367-m-01-A3457_R2.fastq.gz
ln -s ${SRC}/A3455/A3455_R1.fastq.gz $DMSRAW/260903-r0367-m-02-A3455_R1.fastq.gz
ln -s ${SRC}/A3455/A3455_R2.fastq.gz $DMSRAW/260903-r0367-m-02-A3455_R2.fastq.gz
ln -s ${SRC}/A3453/A3453_R1.fastq.gz $DMSRAW/260903-r0367-m-03-A3453_R1.fastq.gz
ln -s ${SRC}/A3453/A3453_R2.fastq.gz $DMSRAW/260903-r0367-m-03-A3453_R2.fastq.gz
```

#### note that these $DMSRAW links make up 3 different test RNAs: r0367 (which is a mix of RppH only viromelib RNA), r0 (also viromelib, never with RppH), both to be analyzed together as the virome library (where the alignment reference will be Xrn1-resistant hits of the viromelib). 3rd RNA is r0427, simply the orsay virus, DMS-MaP.  

# DMS-MaP of virome lib 
### Sep 3, 2026 
### make a reference file that has Xrn1-passing criteria: 
in the spreadsheet (in data dir) `123_peaks_annotated20260721-apply-cutoffs20260824.xlsx`, apply criteria `n_reps_passing == 3`, `fail_reasons` blank, so only aligning to the most confidently placed Xrn1-resistant features. 

also, in the sheet (in data dir) `accession_presence_by_sample20260820.csv`, which outputs accessions based on any detection in all X and no-X replicates, the accession must be present in all 3 X replicates. 

led to `data/refseqs/virome20260903_pilot_library_20260319_Xrn1resistant_passing.fa` and `20260903passing_features.txt` which lists the feature headers. 

result = 188 features, out of 1,558 features that had any peak call at all, out of 2,792 total entries

the DMS-treated library is NOT Xrn1-treated, (and did not undergo adapter ligation) so includes all the input as well, and all sequences have the universal ends: 

```
LEAD5=GGATTAATATAAT
END3=AAAGAAACAACAACAACAAC
LEAD5_RC=ATTATATTAATCC
END3_RC=GTTGTTGTTGTTGTTTCTTT
PLATFORM_ADAPTER=AGATCGGAAGAGC
```

Since the DMS-modified sample was drawn from the same unselected input pool (not the Xrn1-digested/adapter-ligated fraction), its reads come from all features, not just the 188 that pass 

will not align those reads only against the 188-feature FASTA, otherwise reads from the other ~2,600 features have nowhere correct to go — with Bowtie2's local, mismatch-tolerant alignment (needed for DMS mutational signal), some fraction of them will misalign into one of the 188 references instead of going unmapped, inflating background/mutation counts at real positions.

### Plan: 
**align against the full `pilot_library_20260319_uniqueIDs.fa`**

**then,  subset** the `ShapeMapper` output (.shape/.profile files, one per target) down to the 188 passing feature IDs afterward for anything downstream (SHAPEwarp conversion, correlation with the CM clusters, etc.)

The `passing_features.txt` list is exactly what to use for the subset

### inspect reads
```bash
DMSROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
RAW="$DMSROOT/work/01_raw"
cd "$RAW"


for R1 in 260903-r0367-*_R1.fastq.gz 260903-r0328-*_R1.fastq.gz; do
  R2=${R1/_R1.fastq.gz/_R2.fastq.gz}
  SAMPLE=$(basename "$R1" _R1.fastq.gz)

  echo "=== $SAMPLE ==="

  echo "--- R1, first 10 reads, first 30bp ---"
  zcat "$R1" | head -40 | awk 'NR%4==2' | cut -c1-30

  echo "--- R1, first 10 reads, last 30bp ---"
  zcat "$R1" | head -40 | awk 'NR%4==2' | rev | cut -c1-30 | rev

  echo "--- R2, first 10 reads, first 30bp ---"
  zcat "$R2" | head -40 | awk 'NR%4==2' | cut -c1-30

  echo "--- R2, first 10 reads, last 30bp ---"
  zcat "$R2" | head -40 | awk 'NR%4==2' | rev | cut -c1-30 | rev

  echo
done
```
### use `seqkit` to get sample info 
```bash
cd "$RAW"

seqkit stats -T 260903-r0367-*_R1.fastq.gz 260903-r0367-*_R2.fastq.gz \
                260903-r0328-*_R1.fastq.gz 260903-r0328-*_R2.fastq.gz \
  > read_counts_R1R2_DMS.tsv

python3 - <<'EOF'
import csv
from collections import defaultdict

rows = defaultdict(dict)
with open('read_counts_R1R2_DMS.tsv') as f:
    reader = csv.DictReader(f, delimiter='\t')
    for row in reader:
        fname = row['file']
        sample = fname.split('_R')[0]
        mate = 'R1' if '_R1.' in fname else 'R2'
        rows[sample][mate] = int(row['num_seqs'])

print(f"{'sample':<35}{'R1_reads':>12}{'R2_reads':>12}{'match':>8}")
for sample, d in sorted(rows.items()):
    r1 = d.get('R1', '?')
    r2 = d.get('R2', '?')
    match = 'OK' if r1 == r2 else 'MISMATCH'
    print(f"{sample:<35}{r1:>12}{r2:>12}{match:>8}")
EOF
```
# 02_trim

```bash
DMSROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
RAW="$DMSROOT/work/01_raw"
TRIM="$DMSROOT/work/02_trim"
LOGS="$TRIM/logs"
mkdir -p "$TRIM" "$LOGS"

LEAD5=GGATTAATATAAT
END3=AAAGAAACAACAACAACAAC
LEAD5_RC=ATTATATTAATCC
END3_RC=GTTGTTGTTGTTGTTTCTTT
I7_ADAPTER=AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC
I7_ADAPTER_RC=GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT
I5_ADAPTER=ACACTCTTTCCCTACACGACGCTCTTCCGATCT
I5_ADAPTER_RC=AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT

cd "$TRIM"

for R1 in "$RAW"/260903-r0367-*_R1.fastq.gz "$RAW"/260903-r0328-*_R1.fastq.gz; do
  R2=${R1/_R1.fastq.gz/_R2.fastq.gz}
  BASENAME=$(basename "$R1" _R1.fastq.gz)

  echo "=== $BASENAME ==="

  # --- Pass 1: trim the always-present boundary first ---
  cutadapt -j 8 \
    -g "^${LEAD5}" -G "^${END3_RC}" \
    -a "${END3}" -A "${LEAD5_RC}" \
    -m 20 --pair-filter=any \
    -o "$TRIM/${BASENAME}_R1.pass1.fastq.gz" \
    -p "$TRIM/${BASENAME}_R2.pass1.fastq.gz" \
    "$R1" "$R2" \
    > "$LOGS/${BASENAME}.cutadapt.pass1.txt"

  # --- Pass 2: fallback adapter-only trim, all four orientations, both reads ---
  cutadapt -j 8 \
    -a "${I7_ADAPTER}" -a "${I7_ADAPTER_RC}" -a "${I5_ADAPTER}" -a "${I5_ADAPTER_RC}" \
    -A "${I7_ADAPTER}" -A "${I7_ADAPTER_RC}" -A "${I5_ADAPTER}" -A "${I5_ADAPTER_RC}" \
    -m 20 --pair-filter=any \
    -o "$TRIM/${BASENAME}_R1.insert.fastq.gz" \
    -p "$TRIM/${BASENAME}_R2.insert.fastq.gz" \
    "$TRIM/${BASENAME}_R1.pass1.fastq.gz" "$TRIM/${BASENAME}_R2.pass1.fastq.gz" \
    > "$LOGS/${BASENAME}.cutadapt.pass2.txt"

  rm "$TRIM/${BASENAME}_R1.pass1.fastq.gz" "$TRIM/${BASENAME}_R2.pass1.fastq.gz"

  echo "Finished: $BASENAME"
done
```

# 03_qc
```bash
DMSROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
TRIM="$DMSROOT/work/02_trim"
QC="$DMSROOT/work/03_qc/260903"
mkdir -p "$QC"

fastqc -t 8 -o "$QC" "$TRIM"/260903-r0367-*.insert.fastq.gz "$TRIM"/260903-r0328-*.insert.fastq.gz

multiqc -o "$QC" "$QC"
```

# 04_align

```bash 
DMSROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
TRIM="$DMSROOT/work/02_trim"
REF="$DMSROOT/data/refseqs/virome"
OUT="$DMSROOT/work/04_align/virome/260903"
mkdir -p "$OUT"

# --- build index for the FULL library (one-time) ---
bowtie2-build "$REF/pilot_library_20260319.uniqueIDs.fa" "$REF/pilot_library_full_idx"

# --- initial 'triage' alignment against the full library, per replicate fastq pair ---
for R1 in "$TRIM"/260903-r0367-*_R1.insert.fastq.gz "$TRIM"/260903-r0328-*_R1.insert.fastq.gz; do
  R2=${R1/_R1.insert.fastq.gz/_R2.insert.fastq.gz}
  BASENAME=$(basename "$R1" _R1.insert.fastq.gz)

  echo "=== triage: $BASENAME ==="
  bowtie2 --local -p 8 -x "$REF/pilot_library_full_idx" \
    -1 "$R1" -2 "$R2" \
    2> "$OUT/${BASENAME}.triage.bt2.log" \
    | samtools sort -@ 8 -o "$OUT/${BASENAME}.triage.sorted.bam" -
  samtools index "$OUT/${BASENAME}.triage.sorted.bam"
done
```
```bash
# --- recruit reads landing in the passing features ---
for BAM in "$OUT"/*.triage.sorted.bam; do
  BASENAME=$(basename "$BAM" .triage.sorted.bam)
  samtools view "$BAM" $(tr '\n' ' ' < "$REF"/20260903passing_features.txt) \
    | cut -f1 | sort -u > "$OUT/${BASENAME}.recruited_readnames.txt"

  seqkit grep -f "$OUT/${BASENAME}.recruited_readnames.txt" \
    "$TRIM/${BASENAME}_R1.insert.fastq.gz" -o "$OUT/${BASENAME}_R1.recruited.fastq.gz"
  seqkit grep -f "$OUT/${BASENAME}.recruited_readnames.txt" \
    "$TRIM/${BASENAME}_R2.insert.fastq.gz" -o "$OUT/${BASENAME}_R2.recruited.fastq.gz"
done
```
#### 2 full genomes were included in this - Sindbis and Zika. Try Shapemapper simply without them first (186 features), to save computation, but note that already-recruited fastqs (from the triage step) were built using the old 188-feature region list, so they still contain reads that specifically landed in those two genome entries.

# 04_sm
submitted a test batch job: 

(uses the `test5_features.fa` in `data/refseqs/virome`): 

had to make 'safe' versions of the feature names without the `|`

remove DMS mode for now, because I used higher pH for 'all four bases' 

```bash
cat > run_shapemapper_test5_nodms.sbatch << 'SLURM'
#!/bin/bash
#SBATCH --job-name=shapemapper_test5_nodms
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --partition=cpu

set -euo pipefail

source "/apps/ohpc/pub/apps/conda/3/etc/profile.d/conda.sh"
conda activate viromelib
export PATH="/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/tools/shapemapper2:$PATH"

DMSROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
REF="$DMSROOT/data/refseqs/virome"
OUT="$DMSROOT/work/04_align/virome/260903"
TEST="$DMSROOT/work/04_shapemapper/virome/260903/test5_nodms"
mkdir -p "$TEST"

# reuse the same subsampled reads if they're still there; otherwise resample
for f in "$OUT"/260903-r0367-m-*_R1.recruited.fastq.gz "$OUT"/260903-r0367-c-*_R1.recruited.fastq.gz; do
  base=$(basename "$f" _R1.recruited.fastq.gz)
  r2=${f/_R1.recruited.fastq.gz/_R2.recruited.fastq.gz}
  seqkit sample -2 -n 100000 -s 42 "$f"  -o "$TEST/${base}_R1.test.fastq.gz"
  seqkit sample -2 -n 100000 -s 42 "$r2" -o "$TEST/${base}_R2.test.fastq.gz"
done

START=$(date +%s)

shapemapper \
  --name r0367_test5_nodms \
  --target "$REF/test5_features.safe.fa" \
  --modified   --R1 "$TEST"/260903-r0367-m-*_R1.test.fastq.gz --R2 "$TEST"/260903-r0367-m-*_R2.test.fastq.gz \
  --untreated  --R1 "$TEST"/260903-r0367-c-*_R1.test.fastq.gz --R2 "$TEST"/260903-r0367-c-*_R2.test.fastq.gz \
  --star-aligner \
  --per-read-histograms \
  --output-parsed-mutations \
  --nproc 8 \
  --overwrite \
  --out "$TEST/r0367_test5_nodms"

END=$(date +%s)
echo "TEST RUN WALLTIME (no --dms): $((END - START)) seconds for 5 targets, ~100k read pairs/replicate"
SLURM

sbatch run_shapemapper_test5_nodms.sbatch
```

once it's fully done, will grab the `TEST RUN WALLTIME` line from the .out file, since that's the actual number to apply to the full 186-target run.

**note - already seeing a high multi-mapping rate!!**

also of note, "too short" rate  - STAR's default minimum alignment-length filtering is stricter than Bowtie2's `--local` mode (used in first triage alignment), so some fraction of reads that passed triage may not clear STAR's own length threshold here

will need to check the first output log , the actual QC section (read depth / normalization pass-fail per target),

check if alignment-rate numbers translated into usable depth or not

revisit the STAR filter settings  if a lot of targets end up depth-starved despite having plenty of recruited reads to draw from (even though only aligning to a small subset)

STAR is throwing out a lot of sequences, and many (all) are failing due to lack of depth above 5000 reads. 

abandon STAR and try to avoid throw out reads: 
no `--star-aligner` mode: 

```bash
cat > run_shapemapper_virome_full.sbatch << 'SLURM'
#!/bin/bash
#SBATCH --job-name=shapemapper_virome_full
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --partition=cpu

set -euo pipefail

source "/apps/ohpc/pub/apps/conda/3/etc/profile.d/conda.sh"
conda activate viromelib
export PATH="/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/tools/shapemapper2:$PATH"

DMSROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
REF="$DMSROOT/data/refseqs/virome"
OUT="$DMSROOT/work/04_align/virome/260903"
SM_OUT="$DMSROOT/work/04_shapemapper/virome/260903"
mkdir -p "$SM_OUT"

shapemapper \
  --name r0367_Xrn1passing \
  --target "$REF/20260903_pilot_library_20260319_Xrn1resistant_passing_nogenomes.safe.fa" \
  --modified   --R1 "$OUT"/260903-r0367-m-*_R1.recruited.fastq.gz --R2 "$OUT"/260903-r0367-m-*_R2.recruited.fastq.gz \
  --untreated  --R1 "$OUT"/260903-r0367-c-*_R1.recruited.fastq.gz --R2 "$OUT"/260903-r0367-c-*_R2.recruited.fastq.gz \
  --per-read-histograms \
  --output-parsed-mutations \
  --nproc 8 \
  --overwrite \
  --out "$SM_OUT/r0367_Xrn1passing"

shapemapper \
  --name r0328_Xrn1passing \
  --target "$REF/20260903_pilot_library_20260319_Xrn1resistant_passing_nogenomes.safe.fa" \
  --modified   --R1 "$OUT"/260903-r0328-m-*_R1.recruited.fastq.gz --R2 "$OUT"/260903-r0328-m-*_R2.recruited.fastq.gz \
  --untreated  --R1 "$OUT"/260903-r0328-c-*_R1.recruited.fastq.gz --R2 "$OUT"/260903-r0328-c-*_R2.recruited.fastq.gz \
  --per-read-histograms \
  --output-parsed-mutations \
  --nproc 8 \
  --overwrite \
  --out "$SM_OUT/r0328_Xrn1passing"
SLURM

sbatch run_shapemapper_virome_full.sbatch
```
```bash
squeue -u $USER
tail -f shapemapper_virome_full_<jobid>.out
```
remaining concerns: 

```
 23.4% (186/794) nucleotides meet the minimum read depth of 5000
 ```


the reference is longer than the tiles. the coverage may not be good for all parts of the reference, because some tiles might not be represented or mapping. 

how to fix?

revisit: combine all 11 replicates,(6 treated, 5 untreated) because they are the same sample, just different 'biological' replicates? aka different source RNA, with one RppH-treated. revisit, how are replicates currently being combined?

because now, if the untreated has genuinely lower read depth, combing replicates would bring up untreated signal which is contributing to 'fails' 



### try sm with pooling all replicates
```bash
DMSROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
REF="$DMSROOT/data/refseqs/virome"
OUT="$DMSROOT/work/04_align/virome/260903"
SM_OUT="$DMSROOT/work/04_shapemapper/virome/260903"

shapemapper \
  --name virome_pooled_Xrn1passing \
  --target "$REF/20260903_pilot_library_20260319_Xrn1resistant_passing_nogenomes.safe.fa" \
  --modified   --R1 "$OUT"/260903-r0367-m-*_R1.recruited.fastq.gz "$OUT"/260903-r0328-m-*_R1.recruited.fastq.gz \
               --R2 "$OUT"/260903-r0367-m-*_R2.recruited.fastq.gz "$OUT"/260903-r0328-m-*_R2.recruited.fastq.gz \
  --untreated  --R1 "$OUT"/260903-r0367-c-*_R1.recruited.fastq.gz "$OUT"/260903-r0328-c-*_R1.recruited.fastq.gz \
               --R2 "$OUT"/260903-r0367-c-*_R2.recruited.fastq.gz "$OUT"/260903-r0328-c-*_R2.recruited.fastq.gz \
  --per-read-histograms \
  --output-parsed-mutations \
  --nproc 8 \
  --overwrite \
  --out "$SM_OUT/virome_pooled_Xrn1passing"
```

separate issue now: 
```
 23.4% (186/794) nucleotides meet the minimum read depth of 5000
```

the reference is longer than the tiles. the coverage may not be good for all parts of the reference, because some tiles might not be represented or mapping. how to fix? 

```bash

DMSROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
REF="$DMSROOT/data/refseqs/virome"
OUT="$DMSROOT/work/04_align/virome/260903"
SM_OUT="$DMSROOT/work/04_shapemapper/virome/260903"

shapemapper \
  --name virome_pooled_Xrn1passing \
  --target "$REF/20260903_pilot_library_20260319_Xrn1resistant_passing_nogenomes.safe.fa" \
  --modified   --R1 "$OUT"/260903-r0367-m-*_R1.recruited.fastq.gz "$OUT"/260903-r0328-m-*_R1.recruited.fastq.gz \
               --R2 "$OUT"/260903-r0367-m-*_R2.recruited.fastq.gz "$OUT"/260903-r0328-m-*_R2.recruited.fastq.gz \
  --untreated  --R1 "$OUT"/260903-r0367-c-*_R1.recruited.fastq.gz "$OUT"/260903-r0328-c-*_R1.recruited.fastq.gz \
               --R2 "$OUT"/260903-r0367-c-*_R2.recruited.fastq.gz "$OUT"/260903-r0328-c-*_R2.recruited.fastq.gz \
  --per-read-histograms \
  --output-parsed-mutations \
  --nproc 8 \
  --overwrite \
  --out "$SM_OUT/virome_pooled_Xrn1passing"
  ```

  #### look at coverage 

  ```bash
  SCRIPTS="$ROOT/scripts"
  python3 "$SCRIPTS/extract_covered_windows.py" --glob "$SM_OUT/virome_pooled_Xrn1passing/*_profile.txt" --out pooled_windows.tsv
  ```

  check untreated depth specifically - 
  ```bash
  python3 - <<'PYEOF'
import csv

with open("pooled_windows.tsv") as f:
    reader = csv.DictReader(f, delimiter='\t')
    rows = [r for r in reader if r['window_length'] and int(r['window_length']) > 0]

n_total = len(rows)
n_unt_pass = sum(1 for r in rows if r['unt_clears_5000'] == 'True')
n_unt_fail = n_total - n_unt_pass

print(f"Targets with a real covered window: {n_total}")
print(f"  -- of those, untreated ALSO clears 5000 in that window: {n_unt_pass}")
print(f"  -- of those, untreated still short of 5000: {n_unt_fail}")

ratios = [float(r['mod_unt_ratio']) for r in rows if r['mod_unt_ratio']]
if ratios:
    ratios.sort()
    print(f"\nmod/unt depth ratio in-window: min={ratios[0]:.2f} median={ratios[len(ratios)//2]:.2f} max={ratios[-1]:.2f}")
PYEOF
  ```

  113 of the 186 targets (61 perc) have usable, well-covered reactivity data

#### sort the outputs into .txt 
```bash
python3 - <<'PYEOF'
import csv

with open("pooled_windows.tsv") as f:
    reader = csv.DictReader(f, delimiter='\t')
    rows = [r for r in reader]

# only keep the primary window per target (skip any "_window2" secondary entries)
primary = [r for r in rows if '_window' not in r['target'] or r['target'].count('_window') == 0]

good, marginal, no_window = [], [], []
for r in primary:
    wlen = int(r['window_length']) if r['window_length'] else 0
    if wlen == 0:
        no_window.append(r['target'])
    elif r['unt_clears_5000'] == 'True':
        good.append(r['target'])
    else:
        marginal.append((r['target'], r['mod_unt_ratio'], r['unt_depth_max_in_window']))

with open("targets_good.txt", "w") as f:
    f.write('\n'.join(good) + '\n')

with open("targets_marginal.txt", "w") as f:
    f.write("target\tmod_unt_ratio\tunt_depth_max\n")
    for t, ratio, unt_max in sorted(marginal, key=lambda x: float(x[1]) if x[1] else 999):
        f.write(f"{t}\t{ratio}\t{unt_max}\n")

with open("targets_no_window.txt", "w") as f:
    f.write('\n'.join(no_window) + '\n')

print(f"good: {len(good)} -> targets_good.txt")
print(f"marginal: {len(marginal)} -> targets_marginal.txt (sorted best-ratio-first)")
print(f"no_window: {len(no_window)} -> targets_no_window.txt")
PYEOF
```

check outcome for specific failing accession - 
```bash
grep "NC_003516" pooled_windows.tsv
```

look at the decently covered accessions, and check them against known CM hits

there are 50 of the 186 features with a known CM family match — 19 Class 1b, 15 Class 1a, 12 Class 3/NAR, 4 Class 4 — versus 138 none

use `targets_good.txt` (the 102 with usable DMS reactivity) to join against the viromelib peaks table

## merge the information from the DMS reactivity (coverage), to the master sheet containing library passing hits and CM hits: 
```bash
DMSROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
REF="$DMSROOT/data/refseqs/virome"
SM_OUT="$DMSROOT/work/04_shapemapper/virome/260903"
SCRIPTS="$DMSROOT/scripts"

MASTER="$DMSROOT/data/123_peaks_annotated20260721-apply-cutoffs20260824.xlsx"
WINDOWS="$DMSROOT/pooled_windows.tsv"
NAMEMAP="$REF/20260903_pilot_library_20260319_Xrn1resistant_passing_nogenomes.namemap.tsv"
OUT="$DMSROOT/123_peaks_annotated_with_dms.csv"

python3 "$SCRIPTS/merge_dms_into_master.py" \
  --master "$MASTER" \
  --windows "$WINDOWS" \
  --namemap "$NAMEMAP" \
  --run-prefix virome_pooled_Xrn1passing_ \
  --out "$OUT"
```

## shapeKnots with select accessions with known CMs
note - it's possible that the well-covered region in DMS is NOT the xrRNA / structure of interest, in which case sorting by reactivity would be uninformative. 

### check for window in DMS relative to passing tiles:
```bash
DMSROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
SCRIPTS="$DMSROOT/scripts"

python3 "$SCRIPTS/check_window_vs_stall_site.py" \
  --master "$DMSROOT/123_peaks_annotated_with_dms.csv" \
  --buffer 25 \
  --out "$DMSROOT/window_stall_overlap_check_buf25.csv"
```
check two solid proofs of principle: 
```bash
grep -E "NC_035889|NC_015843" "$DMSROOT/window_stall_overlap_check_buf25.csv"
```

#### check on the depth in the xrRNA region 

```bash
python3 "$SCRIPTS/check_stall_region_depth.py" \
  --master "$DMSROOT/123_peaks_annotated_with_dms.csv" \
  --profiles-glob "$SM_OUT/virome_pooled_Xrn1passing/*_profile.txt" \
  --xrrna-length 80 \
  --min-depth 5000 \
  --out "$DMSROOT/stall_region_depth_check.csv"
```

### get the covered regions 
```bash
grep "COVERED" "$DMSROOT/stall_region_depth_check.csv" | grep -v NOT_COVERED > "$DMSROOT/covered_stall_regions.txt"
```

### merge stall check into master 
```bash
DMSROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
SCRIPTS="$DMSROOT/scripts"

python3 "$SCRIPTS/merge_stall_check_into_master.py" \
  --master "$DMSROOT/123_peaks_annotated_with_dms.csv" \
  --stall-check "$DMSROOT/stall_region_depth_check.csv" \
  --out "$DMSROOT/data/123_peaks_annotated_with_dms_final.csv"
```
```
Wrote 30775 rows to /groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS/data/123_peaks_annotated_with_dms_final.csv
dms_stall_region_status
not_checked    26876
NOT_COVERED     2755
COVERED         1144
```
pull the covered accessions: 
```bash
python3 - <<'PYEOF'
import pandas as pd

df = pd.read_csv("data/123_peaks_annotated_with_dms_final.csv")

# collapse to one row per accession
covered = df[df['dms_stall_region_status'] == 'COVERED']
covered_accessions = covered[['accession', 'dms_stall_region_best_pct']].drop_duplicates('accession')

print(f"n unique COVERED accessions: {len(covered_accessions)}")

# join against known family info (already present on this master as the .cm_hit columns)
cm_cols = [c for c in df.columns if c.endswith('.cm_hit')]

def which_family(row):
    hits = [c.replace('.cm_hit','') for c in cm_cols if pd.notna(row[c])]
    return ';'.join(hits) if hits else None

df['known_family'] = df.apply(which_family, axis=1)
family_lookup = df.groupby('accession').agg({
    'known_family': lambda x: ';'.join(sorted(set(v for v in x if isinstance(v, str) and v))) or None,
    'family': 'first', 'genus': 'first', 'species': 'first',
}).reset_index()

result = covered_accessions.merge(family_lookup, on='accession', how='left')
result = result.sort_values('dms_stall_region_best_pct', ascending=False)

known = result[result['known_family'].notna()]
print(f"\nn COVERED accessions with a known CM family match: {len(known)}")
print(known.to_string(index=False))

result.to_csv("covered_accessions_with_family.csv", index=False)
print("\nwrote covered_accessions_with_family.csv")
PYEOF
```
14 known-structure hits, 13 of them at 100 perc coverage, spanning 4 different xrRNA classes (1a, 1b, 2, and 3/NAR). 

## try ZIKV as proof of principle with reactivity profile: 
```bash
DMSROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/DMS
SM_OUT="$DMSROOT/work/04_shapemapper/virome/260903/virome_pooled_Xrn1passing"
SCRIPTS="$DMSROOT/scripts"
FOLD="$DMSROOT/work/05_fold/virome"
mkdir -p "$FOLD"
cd "$FOLD"

conda activate rnastruct
export DATAPATH="$CONDA_PREFIX/share/rnastructure/data_tables"

python3 "$SCRIPTS/make_shapeknots_inputs.py" \
  --profile "$SM_OUT/virome_pooled_Xrn1passing_NC_035889.1_10329-10808_inferred_3UTR_profile.txt" \
  --out-prefix zikv_NC_035889.1

ShapeKnots \
  zikv_NC_035889.1.fa \
  zikv_NC_035889.1.ct \
  -sh zikv_NC_035889.1.shape \
  -m 3 \
  -w 5

ct2dot zikv_NC_035889.1.ct 1 zikv_NC_035889.1.dbn
cat zikv_NC_035889.1.dbn
```