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
srun --pty -t 04:00:00 -c 4 --mem=16G \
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