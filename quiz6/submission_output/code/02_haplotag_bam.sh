#!/usr/bin/env bash
set -euo pipefail

repo_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
image="hkubal/clair3:v2.0.1"

mkdir -p "${repo_dir}/quiz6/output" "${repo_dir}/quiz6/logs"

docker run --rm --platform linux/amd64 \
  -v "${repo_dir}:/work" \
  -v /Volumes:/Volumes \
  -w /work \
  "${image}" \
  whatshap haplotag \
    --ignore-read-groups \
    --sample HG002 \
    --reference /work/quiz6/input/hg38_chr1_chr8_chr15.fa \
    --output /work/quiz6/output/hg002_all.haplotagged.bam \
    --output-haplotag-list /work/quiz6/output/hg002_all.haplotags.tsv.gz \
    /work/quiz6/work/clair3_hifi/phased_merge_output.vcf.gz \
    /work/quiz6/input/hg002_all.bam \
    --regions chr1 \
    --regions chr8 \
    --regions chr15

docker run --rm --platform linux/amd64 \
  -v "${repo_dir}:/work" \
  -w /work \
  quay.io/biocontainers/samtools:1.21--h50ea8bc_0 \
  samtools index -@ 4 /work/quiz6/output/hg002_all.haplotagged.bam
