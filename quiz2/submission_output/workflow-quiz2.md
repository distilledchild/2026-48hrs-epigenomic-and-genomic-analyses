# Quiz 2 Hands-on Reproduction Record

## Original question

> **Quiz 2:** Please install HiC-Pro program (https://github.com/nservant/HiC-Pro) on your computer and run HiC-Pro with the supplied test dataset and configuration files (https://www.dropbox.com/s/64jgc1x9rfoh7tb/HiCPro_testdata.tar.gz?dl=0) to make a final ICE-normalized matrix. Please provide the code and output files after completing the run.

This quiz is performed on my Ubuntu laptop. The analysis code consists of the HiC-Pro command, the executed configuration, and the shell commands used to prepare and validate the run.

## 1. Connect to the XPS computer and check the environment

```bash

cd ~/Desktop/playground/2026-48hrs-epigenomic-and-genomic-analyses
mkdir -p quiz2/{input,config,reference/hg19/bowtie2_indexes,work/testdata,output,logs}
cd quiz2

hostname
uname -a
nproc
free -h
df -h .

docker --version
sudo systemctl start docker
docker info
```

Verified host environment:

- Ubuntu 24.04 LTS, x86_64
- 12 CPU cores
- 15 GiB RAM
- Docker 27.2.1

## 2. Download and inspect the supplied test data

```bash
curl -L --fail --retry 5 "https://www.dropbox.com/s/64jgc1x9rfoh7tb/HiCPro_testdata.tar.gz?dl=1" -o input/HiCPro_testdata.tar.gz

test -s input/HiCPro_testdata.tar.gz && echo "Download complete"
sha256sum input/HiCPro_testdata.tar.gz

# f9a27bbae348132943292aac2b7afdcfbab013417683aaf8992a1fcc90304aaf  input/HiCPro_testdata.tar.gz

tar -tzf input/HiCPro_testdata.tar.gz | head
tar -xzf input/HiCPro_testdata.tar.gz -C work/testdata

find work/testdata -maxdepth 3 -type f | sort
# work/testdata/config_test_latest.txt
# work/testdata/test_data/dixon_2M_2/SRR400264_01_R1.fastq.gz
# work/testdata/test_data/dixon_2M_2/SRR400264_01_R2.fastq.gz
# work/testdata/test_data/dixon_2M/SRR400264_00_R1.fastq.gz
# work/testdata/test_data/dixon_2M/SRR400264_00_R2.fastq.gz

find work/testdata/test_data -type f -name '*.fastq.gz' -exec gzip -t {} \;

cp work/testdata/config_test_latest.txt config/config_test_supplied.txt
```

The archive contains two samples, `dixon_2M` and `dixon_2M_2`, with paired-end FASTQ files and one supplied HiC-Pro configuration file (config_test_latest.txt).

## 3. Download the hg19 Bowtie2 index

```bash
curl -L --fail --retry 5 "https://genome-idx.s3.amazonaws.com/bt/hg19.zip" -o reference/hg19/hg19.zip

sha256sum reference/hg19/hg19.zip

# Observed SHA-256:
# 0a74149fb439b4ab77920762611a5c21c6dea730b2bdbd852c1575c120e3ae6c  reference/hg19/hg19.zip

unzip -q -o reference/hg19/hg19.zip -d reference/hg19/bowtie2_indexes

ls -lh reference/hg19/bowtie2_indexes/hg19*.bt2

# -rw-r--r-- 1 pete pkim 916M Aug 31  2020 reference/hg19/bowtie2_indexes/hg19.1.bt2
# -rw-r--r-- 1 pete pkim 684M Aug 31  2020 reference/hg19/bowtie2_indexes/hg19.2.bt2
# -rw-r--r-- 1 pete pkim 3.8K Aug 31  2020 reference/hg19/bowtie2_indexes/hg19.3.bt2
# -rw-r--r-- 1 pete pkim 684M Aug 31  2020 reference/hg19/bowtie2_indexes/hg19.4.bt2
# -rw-r--r-- 1 pete pkim 916M Aug 31  2020 reference/hg19/bowtie2_indexes/hg19.rev.1.bt2
# -rw-r--r-- 1 pete pkim 684M Aug 31  2020 reference/hg19/bowtie2_indexes/hg19.rev.2.bt2
```

## 4. Install and verify HiC-Pro

HiC-Pro is run from the fixed `nservant/hicpro:3.0.0` Docker image. 

```bash
docker pull nservant/hicpro:3.0.0

docker image inspect nservant/hicpro:3.0.0 --format 'ID={{.Id}} ARCH={{.Architecture}} OS={{.Os}}'

# ID=sha256:4e34ba862d71e2cba57820bb32c86ece1fb97a142d8e2a316669c34d3943efa0 ARCH=amd64 OS=linux

docker run --rm nservant/hicpro:3.0.0 /HiC-Pro_3.0.0/bin/HiC-Pro -v
# HiC-Pro version 3.0.0

```

## 5. Prepare the configuration used for the run

The supplied configuration points to a site-specific Bowtie2 index directory. Only `BOWTIE2_IDX_PATH` is changed to the path mounted inside the Docker container.

```bash
sed 's#^BOWTIE2_IDX_PATH = .*#BOWTIE2_IDX_PATH =/work/quiz2/reference/hg19/bowtie2_indexes#' config/config_test_supplied.txt > config/config_test_docker.txt

diff -u config/config_test_supplied.txt config/config_test_docker.txt

# --- config/config_test_supplied.txt	2026-07-15 20:24:42.321122777 -0500
# +++ config/config_test_docker.txt	2026-07-15 21:00:28.049295261 -0500
# @@ -36,7 +36,7 @@
#  FORMAT = phred33
#  MIN_MAPQ = 0
#  
# -BOWTIE2_IDX_PATH = /data/annotations/Human/hg19/bowtie2_indexes/base/
# +BOWTIE2_IDX_PATH =/work/quiz2/reference/hg19/bowtie2_indexes
#  BOWTIE2_GLOBAL_OPTIONS = --very-sensitive -L 30 --score-min L,-0.6,-0.2 --end-to-end --reorder
#  BOWTIE2_LOCAL_OPTIONS =  --very-sensitive -L 20 --score-min L,-0.6,-0.2 --end-to-end --reorder

grep -E '^(BOWTIE2_IDX_PATH|REFERENCE_GENOME|GENOME_SIZE|GENOME_FRAGMENT|LIGATION_SITE|BIN_SIZE|MAX_ITER|FILTER_)' \
  config/config_test_docker.txt

# BOWTIE2_IDX_PATH =/work/quiz2/reference/hg19/bowtie2_indexes
# REFERENCE_GENOME = hg19
# GENOME_SIZE = chrom_hg19.sizes
# GENOME_FRAGMENT = HindIII_resfrag_hg19.bed
# LIGATION_SITE = AAGCTAGCTT
# BIN_SIZE = 500000 1000000
# MAX_ITER = 100
# FILTER_LOW_COUNT_PERC = 0.02
# FILTER_HIGH_COUNT_PERC = 0
```

Important settings supplied for this test are:

- genome: hg19
- restriction enzyme annotation: HindIII
- resolutions: 500,000 bp and 1,000,000 bp
- CPU setting: 2
- ICE normalization enabled

## 6. Run HiC-Pro

Run this section from the `quiz2` directory. A new run name is used so an existing result is never overwritten.

```bash
chmod +x code/run_quiz2.sh
nohup code/run_quiz2.sh &
```

HiC-Pro performs read alignment, paired-read processing, valid-pair filtering, duplicate removal, contact-map construction, and ICE normalization.

## 7. Check the completed run

```bash
# setting variables
RUN_NAME="hicpro_test_v3.0.0"
RUN_DIR="work/${RUN_NAME}"
MATRIX_DIR="${RUN_DIR}/hic_results/matrix"

# checking output directory
test -d "${MATRIX_DIR}"

ll ${MATRIX_DIR}/*/*/*

less logs/${RUN_NAME}.log
```

## 8. List the final native HiC-Pro output files for submission

The following files are included in the `quiz2/submission_output/` folder.

### Documentation and code

- `workflow-quiz2.md`: complete hands-on execution record.
- `code/run_quiz2.sh`: executable HiC-Pro analysis script.
- `config/config_test_docker.txt`: configuration file used for the completed Docker run.
- `config/config_test_supplied.txt`: original configuration supplied with the test dataset, retained for provenance.

### Execution records

- `logs/hicpro_test_v3.0.0.log`: main HiC-Pro execution log.
- `logs/hicpro_test_v3.0.0.runtime.txt`: start time, end time, elapsed time, Docker image ID, run name, and exit status.

### Final ICE-normalized matrices and supporting files

For `dixon_2M`:

- `output/final_iced_matrices/dixon_2M/iced/500000/dixon_2M_500000_iced.matrix`
- `output/final_iced_matrices/dixon_2M/iced/500000/dixon_2M_500000_iced.matrix.biases`
- `output/final_iced_matrices/dixon_2M/raw/500000/dixon_2M_500000_abs.bed`
- `output/final_iced_matrices/dixon_2M/iced/1000000/dixon_2M_1000000_iced.matrix`
- `output/final_iced_matrices/dixon_2M/iced/1000000/dixon_2M_1000000_iced.matrix.biases`
- `output/final_iced_matrices/dixon_2M/raw/1000000/dixon_2M_1000000_abs.bed`

For `dixon_2M_2`:

- `output/final_iced_matrices/dixon_2M_2/iced/500000/dixon_2M_2_500000_iced.matrix`
- `output/final_iced_matrices/dixon_2M_2/iced/500000/dixon_2M_2_500000_iced.matrix.biases`
- `output/final_iced_matrices/dixon_2M_2/raw/500000/dixon_2M_2_500000_abs.bed`
- `output/final_iced_matrices/dixon_2M_2/iced/1000000/dixon_2M_2_1000000_iced.matrix`
- `output/final_iced_matrices/dixon_2M_2/iced/1000000/dixon_2M_2_1000000_iced.matrix.biases`
- `output/final_iced_matrices/dixon_2M_2/raw/1000000/dixon_2M_2_1000000_abs.bed`
