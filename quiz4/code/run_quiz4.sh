#!/usr/bin/env bash
set -euo pipefail

python3 quiz4/code/align_sequences.py \
  --reference quiz4/input/reference.fasta \
  --test quiz4/input/test.fasta \
  --outdir quiz4/output 2>&1 | tee quiz4/logs/quiz4_alignment.log

python3 quiz4/code/count-genetic.alterations.py \
  --reference quiz4/output/al-reference.fasta \
  --test quiz4/output/al-test.fasta \
  --outdir quiz4/output 2>&1 | tee quiz4/logs/quiz4_count_alterations.log
