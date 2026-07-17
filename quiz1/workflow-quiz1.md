# Quiz 1 Hands-on Reproduction Record

## Original question

> **Quiz 1:** Please install HOMER program (http://homer.ucsd.edu/homer/) in your computer and run the `annotatePeaks.pl` function using the bed file, `TEST.hg19.bed` (https://www.dropbox.com/s/xrm5zb5pxkhjy1m/TEST.hg19.bed?dl=0) (genome is hg19) and send me the code and output file.

## 1. Checking Conda version.

```bash
conda --version
conda 26.3.2
```

## 2. Creating the local `quiz1-env` environment and installing HOMER

```bash
# create env & homer installation
conda create --prefix "${PWD}/quiz1-env" --override-channels --channel conda-forge --channel bioconda homer=5.1

# activate
conda activate /Users/pete/Desktop/playground/2026-48hrs-epigenomic-and-genomic-analyses/quiz1/quiz1-env

# checking homer installation
conda list | grep homer
homer                      5.1              pl5321h7a2a629_1  bioconda

# checking annotatePeaks.pl & configureHomer.pl installation
command -v annotatePeaks.pl

/Users/pete/Desktop/playground/2026-48hrs-epigenomic-and-genomic-analyses/quiz1/quiz1-env/bin/annotatePeaks.pl
```

## 3. installing hg19

```bash
perl "${CONDA_PREFIX}/share/homer/configureHomer.pl" -install hg19

# check hg19 installation
test -d "${CONDA_PREFIX}/share/homer/data/genomes/hg19" && echo "hg19 installed"
hg19 installed
```

## 4. downloading input files
```bash
# download
curl -L --fail "https://www.dropbox.com/s/xrm5zb5pxkhjy1m/TEST.hg19.bed?dl=1" -o input/TEST.hg19.bed

# check
test -s input/TEST.hg19.bed && echo "Download complete"
Download complete

# data check
wc -l ./input/TEST.hg19.bed
269 ./input/TEST.hg19.bed

head -3 ./input/TEST.hg19.bed
chr1    5743196 5743196 rs7542260
chr1    10564675        10564675        rs2847344
chr1    16376831        16376831        rs10803412

```

## 5. Analysis
```bash
mkdir -p output logs tmp

nohup annotatePeaks.pl input/TEST.hg19.bed hg19 > output/TEST.hg19.annotated.txt 2> logs/annotatePeaks.hg19.log &
```

## 6. Checking the output

```bash
wc -l input/TEST.hg19.bed output/TEST.hg19.annotated.txt
269 input/TEST.hg19.bed
270 output/TEST.hg19.annotated.txt

# check log file
cat logs/annotatePeaks.hg19.log

# check output file
head -3 output/TEST.hg19.annotated.txt
```

### 7. check variant ID from input file against annotated file
```bash
# variant ID from input
cut -f4 input/TEST.hg19.bed | sort > tmp/input_ids.txt

# variant ID from output
tail -n +2 output/TEST.hg19.annotated.txt | cut -f1 | sort > ./tmp/output_ids.txt

# check
diff ./tmp/input_ids.txt ./tmp/output_ids.txt
```

## 8. Primary files to submit

The following files are included in the `quiz1/submission_output/` folder.

- `workflow-quiz1.md`: installation record and the exact `annotatePeaks.pl` command used for the analysis.
- `input/TEST.hg19.bed`: input BED file supplied for the quiz.
- `output/TEST.hg19.annotated.txt`: HOMER `annotatePeaks.pl` output for hg19.
