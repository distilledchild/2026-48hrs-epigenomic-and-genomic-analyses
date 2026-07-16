#!/usr/bin/env bash
set -euo pipefail

repo_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

mkdir -p "${repo_dir}/quiz6/work" "${repo_dir}/quiz6/logs"

docker run --rm --platform linux/amd64 \
  -v "${repo_dir}:/work" \
  -v /Volumes:/Volumes \
  -w /work \
  quiz6-nanome-extract:0.1 \
  python /work/quiz6/software/nanome/utils/modbam2bed_extract_read_cpg.py \
    --input_file /work/quiz6/output/hg002_all.haplotagged.bam \
    --output_bed_file /work/quiz6/work/nanome_read_cpg.tsv \
    --reference_fasta /work/quiz6/input/hg38_chr1_chr8_chr15.fa \
    --canon_threshold 0.33 \
    --mod_threshold 0.66
