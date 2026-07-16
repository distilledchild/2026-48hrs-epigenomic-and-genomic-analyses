#!/usr/bin/env bash
set -euo pipefail

repo_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

Rscript "${repo_dir}/quiz6/code/05_calculate_haplotype_methylation.R"
