#!/usr/bin/env bash

set -euo pipefail

QUIZ_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
HOMER_DIR="${HOMER_DIR:-${QUIZ_DIR}/software}"
INPUT="${QUIZ_DIR}/input/TEST.hg19.bed"
OUTPUT="${QUIZ_DIR}/output/TEST.hg19.annotated.txt"
QC_OUTPUT="${QUIZ_DIR}/output/qc_summary.txt"
LOG="${QUIZ_DIR}/logs/annotatePeaks.hg19.log"

if [[ ! -x "${HOMER_DIR}/bin/annotatePeaks.pl" ]]; then
  echo "ERROR: annotatePeaks.pl was not found under ${HOMER_DIR}/bin" >&2
  exit 1
fi

if [[ ! -s "${INPUT}" ]]; then
  echo "ERROR: input BED file was not found or is empty: ${INPUT}" >&2
  exit 1
fi

if [[ ! -d "${HOMER_DIR}/data/genomes/hg19" ]]; then
  echo "ERROR: the HOMER hg19 package is not installed under ${HOMER_DIR}" >&2
  exit 1
fi

export PATH="${HOMER_DIR}/bin:${PATH}"

# HOMER iterates over Perl hashes when writing annotations. Fixing the hash
# order keeps row order and tied transcript choices reproducible across reruns.
export PERL_HASH_SEED="${PERL_HASH_SEED:-0}"
export PERL_PERTURB_KEYS="${PERL_PERTURB_KEYS:-0}"

mkdir -p "${QUIZ_DIR}/output" "${QUIZ_DIR}/logs"

"${HOMER_DIR}/bin/annotatePeaks.pl" "${INPUT}" hg19 \
  > "${OUTPUT}" 2> "${LOG}"

if [[ ! -s "${OUTPUT}" ]]; then
  echo "ERROR: HOMER created an empty output file" >&2
  exit 1
fi

if ! head -n 1 "${OUTPUT}" | grep -q '^PeakID'; then
  echo "ERROR: the HOMER output header was not recognized" >&2
  exit 1
fi

input_count="$(awk 'NF && $1 !~ /^#/ {n++} END {print n+0}' "${INPUT}")"
output_count="$(awk 'NR > 1 && NF {n++} END {print n+0}' "${OUTPUT}")"
output_columns="$(awk -F '\t' 'NR == 1 {print NF; exit}' "${OUTPUT}")"
input_zero_width="$(awk 'NF && $1 !~ /^#/ && $2 == $3 {n++} END {print n+0}' "${INPUT}")"
output_reversed_coordinates="$(awk -F '\t' 'NR > 1 && NF && $3 > $4 {n++} END {print n+0}' "${OUTPUT}")"
homer_version="$(awk -F '\t' '$1 == "homer" {print $2; exit}' "${HOMER_DIR}/config.txt")"

if [[ -z "${homer_version}" ]]; then
  echo "ERROR: unable to determine the installed HOMER version" >&2
  exit 1
fi

if [[ "${input_count}" -ne "${output_count}" ]]; then
  echo "ERROR: input/output record count mismatch (${input_count} vs ${output_count})" >&2
  exit 1
fi

tmp_dir="$(mktemp -d)"
trap 'rm -rf "${tmp_dir}"' EXIT

cut -f4 "${INPUT}" | sort -u > "${tmp_dir}/input_ids.txt"
tail -n +2 "${OUTPUT}" | cut -f1 | sort -u > "${tmp_dir}/output_ids.txt"

if ! cmp -s "${tmp_dir}/input_ids.txt" "${tmp_dir}/output_ids.txt"; then
  echo "ERROR: input and output variant IDs do not match" >&2
  exit 1
fi

{
  echo -e "check\tvalue"
  echo -e "input_records\t${input_count}"
  echo -e "output_records\t${output_count}"
  echo -e "unique_input_variant_ids\t$(wc -l < "${tmp_dir}/input_ids.txt" | tr -d ' ')"
  echo -e "unique_output_variant_ids\t$(wc -l < "${tmp_dir}/output_ids.txt" | tr -d ' ')"
  echo -e "variant_id_sets_match\tTRUE"
  echo -e "output_columns\t${output_columns}"
  echo -e "input_zero_width_intervals\t${input_zero_width}"
  echo -e "output_start_greater_than_end\t${output_reversed_coordinates}"
  echo -e "genome_build\thg19"
  echo -e "homer_version\t${homer_version}"
  echo -e "perl_hash_seed\t${PERL_HASH_SEED}"
  echo -e "perl_perturb_keys\t${PERL_PERTURB_KEYS}"
} > "${QC_OUTPUT}"

echo "Annotation complete: ${OUTPUT}"
echo "QC complete: ${QC_OUTPUT}"
