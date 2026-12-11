#!/usr/bin/env bash
set -euo pipefail

Rscript quiz3/code/quiz3_parse_gtf.R \
  quiz3/input/test.anno.gtf.gz \
  quiz3/output 2>&1 | tee quiz3/logs/quiz3_run.log
