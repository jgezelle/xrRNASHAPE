# SHAPE-MaP analysis of xrRNA sequences in varying buffer conditions 
working scripts and steps used for processing two multiplexed sequencing pools (ABC and DEF) for SHAPE-MaP analysis.  
## Reads received from Azenta 
SFTP using *`filezilla`* with Azenta addresses

Two multiplexed pools (ABC and DEF) were used.  
```
XXXpool_R1/2_001.fastq.gz
```
- `XXX` = Pool name (ABC or DEF - In this case I had two pools, with three samples and their controls per pool)

## Naming Convention, after demultiplex (`demux`)
```
# introduced by the fasta file used in file:<filepath> option of cutadapt 
YYMMDD-r0###-XX-00-m/c
```
- `YYMMDD` = date
- `r0###` = RNA that was tested
- `XX` = sample code, could be descriptive, used during assay
- `00` = replicate 
- `m` = Mutated (treated with SHAPE reagent)
- `c` = Control (untreated, DMSO)


### start SLURM shell <br>
```bash
srun --pty -t 06:00:00 -c 4 --mem=16G   --chdir=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE   /bin/bash -l
```
## **Directory setup**
### **Naming convention:**
## 01_links 
```bash
ln -s /groups/as6282_gp/data_bkup/jgg2144/20250608_SHAPE5_Azenta30-1191975845_results/ABCpool_R1_001.fastq.gz 01_links/
ln -s /groups/as6282_gp/data_bkup/jgg2144/20250608_SHAPE5_Azenta30-1191975845_results/ABCpool_R2_001.fastq.gz 01_links/
ln -s /groups/as6282_gp/data_bkup/jgg2144/20250608_SHAPE5_Azenta30-1191975845_results/DEFpool_R1_001.fastq.gz 01_links/
ln -s /groups/as6282_gp/data_bkup/jgg2144/20250608_SHAPE5_Azenta30-1191975845_results/DEFpool_R2_001.fastq.gz 01_links/
```
```bash
ROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/
cd $ROOT
```
# demultiplexing: Cutadapt
`conda --version`
conda 24.9.2
### **create conda env `shape`**<br>
(do once to build conda env)<br>
```bash 
# set channel priority once
conda config --add channels conda-forge
conda config --add channels bioconda
conda config --set channel_priority strict

# create env "shape" with these tools
conda create -n shape -y -c conda-forge -c bioconda \
  python=3.10 cutadapt fastqc multiqc fastp trimmomatic \
  bowtie2 samtools bedtools bbmap deeptools hisat2 pigz seqkit openjdk
```

```bash 
conda activate shape
```

## 02_qc (pre-trim), optional 

examine the reads with `zcat` `head` <br>
peek at the data: <br>
```bash
zcat ABCpool_R2_001.fastq.gz | head -n 10
# shows that there is a GT at the 5' end of each reverse read, just before the 4 nt barcode begins. Update ref. fasta accordingly. 
```
in this case, the reverse primer contains the 4nt barcode sequence, so the 4 nt barcode should appear sense at 5' end of the reverse read R2 <br>

```bash
ANCHOR="$ROOT/data/barcodes/251017_barcode_r2_demux_anchorGT.fasta"
```
Where `$ANCHOR` contains: <br>
`>250608-r0337-1A-00-m`<br>
`^GTATCGGTTGTT` <br>
`>250608-r0337-1B-00-m` <br>
`^GTGCTAGTTGTT` <br>
`>250608-r0337-1C-00-m` <br>
`^GTTACGGTTGTT` <br>
`>250608-r0337-1D-00-m`<br>
`^GTCGATGTTGTT` <br>
`>250608-r0337-1E-00-m`<br>
`^GTAGTCGTTGTT` <br>
`>250608-r0337-1F-00-m` <br>
`^GTTGCAGTTGTT` <br>
`>250608-r0337-1A-00-c` <br>
`^GTCAGTGTTGTT` <br>
`>250608-r0337-1B-00-c` <br>
`^GTGTACGTTGTT` <br>
`>250608-r0337-1C-00-c`<br>
`^GTACTGGTTGTT` <br>
`>250608-r0337-1D-00-c`<br>
`^GTTCGGGTTGTT` <br>
`>250608-r0337-1E-00-c`<br>
`^GTGATCGTTGTT` <br>
`>250608-r0337-1F-00-c` <br>
`^GTCTGAGTTGTT` <br>

## 03_trim

### Notes: 
R1: Barcode 3' end , RC of rev. primer, <br>
R2: Barcode 5' end , sense with rev. primer <br>
`-g` matches 5′ adapters on read1. --> (make cutadapt read `R2` as `R1`) <br>
**--> Inputs are R2 then R1 (on purpose).** <br>
- `-o` = usually, output file for Read 1 (R1), switched here.  
- `-p` = usually output file for Read 2 (R2), switched here.   

Outputs are named `{name}.R2.fastq.gz` and `{name}.R1.fastq.gz` so read numbers still match their content. <br>
**Keep `^` at the start of each adapter sequence in the FASTA to enforce 5′ anchoring.** <br>
Add `--trim-n` if there are leading Ns on R2. <br>

### Cutadapt
```bash
# set once
ROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE
ANCHOR="$ROOT/data/barcodes/251017_barcode_r2_demux_anchorGT.fasta"

# ABC
POOL=ABC
OUTDIR="$ROOT/work/03_trim/cutadapt/$POOL"
mkdir -p "$OUTDIR"
rm -f "$OUTDIR"/trimmed-\{name\}* "$OUTDIR"/{name}.* 2>/dev/null || true

cutadapt \
  -g "file:${ANCHOR}" \
  --no-indels -e 0.0 -O 12 \
  --pair-filter=any \
  --untrimmed-output        "${OUTDIR}/unassigned.R2.fastq.gz" \
  --untrimmed-paired-output "${OUTDIR}/unassigned.R1.fastq.gz" \
  -o "${OUTDIR}/{name}.R2.fastq.gz" \
  -p "${OUTDIR}/{name}.R1.fastq.gz" \
  "$ROOT/work/01_links/${POOL}pool_R2_001.fastq.gz" "$ROOT/work/01_links/${POOL}pool_R1_001.fastq.gz"

# DEF
POOL=DEF
OUTDIR="$ROOT/work/03_trim/cutadapt/$POOL"
mkdir -p "$OUTDIR"
rm -f "$OUTDIR"/trimmed-\{name\}* "$OUTDIR"/{name}.* 2>/dev/null || true

cutadapt \
  -g "file:${ANCHOR}" \
  --no-indels -e 0.0 -O 12 \
  --pair-filter=any \
  --untrimmed-output        "${OUTDIR}/unassigned.R2.fastq.gz" \
  --untrimmed-paired-output "${OUTDIR}/unassigned.R1.fastq.gz" \
  -o "${OUTDIR}/{name}.R2.fastq.gz" \
  -p "${OUTDIR}/{name}.R1.fastq.gz" \
  "$ROOT/work/01_links/${POOL}pool_R2_001.fastq.gz" "$ROOT/work/01_links/${POOL}pool_R1_001.fastq.gz"
```
**Verify read counts:** <br>
```bash 
for f in "$ROOT"/work/03_trim/cutadapt/ABC/*.R1.fastq.gz; do
  printf "%s\t" "$(basename "$f")"
  zcat "$f" | awk 'END{print NR/4}'
done

for f in "$ROOT"/work/03_trim/cutadapt/DEF/*.R1.fastq.gz; do
  printf "%s\t" "$(basename "$f")"
  zcat "$f" | awk 'END{print NR/4}'
done

```
## 04_qc
```bash 
mkdir -p "$ROOT/work/04_qc/ABC" "$ROOT/work/04_qc/DEF"

fastqc -o "$ROOT/work/04_qc/ABC" "$ROOT/work/03_trim/cutadapt/ABC/"*.fastq.gz
fastqc -o "$ROOT/work/04_qc/DEF" "$ROOT/work/03_trim/cutadapt/DEF/"*.fastq.gz

# multiqc PER POOL (no name ambiguity)
multiqc "$ROOT/work/04_qc/ABC" -o "$ROOT/work/04_qc/ABC"
multiqc "$ROOT/work/04_qc/DEF" -o "$ROOT/work/04_qc/DEF"

```
### Remove improperly extracted reads.. 
within `03_trim/cutadapt/ABC`: <br>
```bash 
rm 250608-r0337-1D-*.fastq.gz
rm 250608-r0337-1E-*.fastq.gz
rm 250608-r0337-1F-*.fastq.gz
```
within `03_trim/cutadapt/DEF`: <br>

```bash
rm 250608-r0337-1A-*.fastq.gz
rm 250608-r0337-1B-*.fastq.gz
rm 250608-r0337-1C-*.fastq.gz
```
### as of now, shapemapper2 not present in conda ; install once:

```bash
# choose a tools dir 
ROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE
TOOLS="$ROOT/tools"
mkdir -p "$TOOLS"
cd "$TOOLS"

# download the prebuilt Linux release (not the source zip)
wget https://github.com/Weeks-UNC/shapemapper2/releases/download/v2.3/shapemapper2-2.3.tar.gz
tar -xvf shapemapper2-2.3.tar.gz
ln -s shapemapper2-2.3 shapemapper2

# add to PATH for this shell 
export PATH="$TOOLS/shapemapper2:$PATH"

# and optionally ~/.bashrc
echo 'export PATH="/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/tools/shapemapper2:$PATH"' >> ~/.bashrc

# check
which shapemapper
shapemapper --version

```

```bash 
# if python is also a module, can do:
ls -l /groups/as6282_gp/home_bkup/modules/shapemapper
module use /groups/as6282_gp/home_bkup/modules
module spider shapemapper
module load python3 shapemapper/2.1.3
```
## 05_sm (`shapemapper2`)
```bash
# set paths
ROOT=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE
REF="$ROOT/data/refseq/rJG0337_ST9a_WT_SK.fasta"

POOL=ABC # change for pool 
IN="$ROOT/work/03_trim/cutadapt/$POOL"
OUT="$ROOT/work/05_sm/$POOL"
mkdir -p "$OUT"

SAMP=250608-r0337-1A-00 # change for sample 
shapemapper \
  --target "$REF" \
  --name "${SAMP}" \
  --out  "$OUT/${SAMP}" \
  --modified  --R1 "$IN/${SAMP}-m.R1.fastq.gz" --R2 "$IN/${SAMP}-m.R2.fastq.gz" \
  --untreated --R1 "$IN/${SAMP}-c.R1.fastq.gz" --R2 "$IN/${SAMP}-c.R2.fastq.gz" \
  --min-depth 100 \
  --overwrite
```
```bash
POOL=DEF # change for pool 
IN="$ROOT/work/03_trim/cutadapt/$POOL"
OUT="$ROOT/work/05_sm/$POOL"
mkdir -p "$OUT"

SAMP=250608-r0337-1F-00 # change for sample 
shapemapper \
  --target "$REF" \
  --name "${SAMP}" \
  --out  "$OUT/${SAMP}" \
  --modified  --R1 "$IN/${SAMP}-m.R1.fastq.gz" --R2 "$IN/${SAMP}-m.R2.fastq.gz" \
  --untreated --R1 "$IN/${SAMP}-c.R1.fastq.gz" --R2 "$IN/${SAMP}-c.R2.fastq.gz" \
  --min-depth 100 \
  --overwrite
```
### **workflows:** <br>
scp files to local <br>
use **VARNA** colors text file for loading values in VARNA.  
manipulate the color map (0 = white, 0.5 = yellow, 1 = red).  

depiction: **heatmap** of values per [mg], with the 2D structure along the nt axis. 

### **Notes:**
**sequence of REF:** <br>
5'- `GACACACACACACACACACACACACGATATGGACTCGAGTAGAGTCCAACAACAAGTACCCTCCAAGCCCTACAGGTTGGAAGAGGGGGCTATCAGTCCTGTAGGCAGACGTTGGAGTCGAGTAGACTCCAACAAAGAAACAACAACAACAAC`

**dot-bracket notation (dbn) of REF:** 
`...............................(((((.....)))))........(((..(((((..[.[[[[[[[[......).)))))))......]]]]]]]]]....(((((((((.....)))))))))....................` <br>

**where:** <br>
 `(((..(((((..[.[[[[[[[[......).)))))))......]]]]]]]]]..` is the ST9a pseudoknotted xrRNA sequence (54 nt)

 Rev 4-nt barcodes were introduced by primers, which do not have an indices, but that would be useful in the future. 

 It seems the 3' SL control is not very informative (mostly an unreactive stem with two reactive loop bases).