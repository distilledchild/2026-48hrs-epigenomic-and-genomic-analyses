#!/usr/bin/env bash
set -euo pipefail

repo_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
igv_contents="${repo_dir}/quiz6/software/igv_with_java/IGV_2.19.7.app/Contents"
batch_template="${repo_dir}/quiz6/config/igv_snapshots.batch"
runtime_batch="${repo_dir}/quiz6/work/igv_snapshots.runtime.batch"

mkdir -p "${repo_dir}/quiz6/figures/igv" "${repo_dir}/quiz6/logs" "${repo_dir}/quiz6/work"

sed "s|__REPO_DIR__|${repo_dir}|g" "${batch_template}" > "${runtime_batch}"

cd "${igv_contents}"
"${igv_contents}/jdk-21/bin/java" \
  --module-path=Java/lib \
  -Xmx8g \
  @Java/igv.args \
  -Xdock:name=IGV \
  -Dapple.laf.useScreenMenuBar=true \
  --module=org.igv/org.broad.igv.ui.Main \
  --genome "${repo_dir}/quiz6/input/hg38_chr1_chr8_chr15.fa" \
  --batch "${runtime_batch}"
