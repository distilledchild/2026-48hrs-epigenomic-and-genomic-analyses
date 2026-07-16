#!/usr/bin/env bash
set -euo pipefail

repo_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
input_bam="${repo_dir}/quiz6/input/hg002_all.bam"
reference="${repo_dir}/quiz6/input/hg38_chr1_chr8_chr15.fa"
regions="${repo_dir}/quiz6/config/variant_calling_windows.bed"
output_dir="${repo_dir}/quiz6/work/clair3_hifi"

mkdir -p "${output_dir}"

docker run --rm --platform linux/amd64 \
  -v "${repo_dir}:/work" \
  -v /Volumes:/Volumes \
  -w /work \
  hkubal/clair3:v2.0.1 \
  /opt/bin/run_clair3.sh \
    --bam_fn=/work/quiz6/input/hg002_all.bam \
    --ref_fn=/work/quiz6/input/hg38_chr1_chr8_chr15.fa \
    --threads=8 \
    --platform=hifi \
    --model_path=/opt/models/hifi_sequel2 \
    --output=/work/quiz6/work/clair3_hifi \
    --bed_fn=/work/quiz6/config/variant_calling_windows.bed \
    --sample_name=HG002 \
    --enable_phasing \
    --var_pct_phasing=0.80
