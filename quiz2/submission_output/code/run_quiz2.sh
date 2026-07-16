#!/usr/bin/env bash

set -euo pipefail

QUIZ_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)"
REPOSITORY_ROOT="$(cd "${QUIZ_DIR}/.." && pwd -P)"

IMAGE="nservant/hicpro:3.0.0"
RUN_NAME="${HICPRO_RUN_NAME:-hicpro_test_v3.0.0}"

INPUT_HOST="${QUIZ_DIR}/work/testdata/test_data"
CONFIG_HOST="${QUIZ_DIR}/config/config_test_docker.txt"
OUTPUT_HOST="${QUIZ_DIR}/work/${RUN_NAME}"
LOG_FILE="${QUIZ_DIR}/logs/${RUN_NAME}.log"
RUNTIME_FILE="${QUIZ_DIR}/logs/${RUN_NAME}.runtime.txt"

[[ -d "${INPUT_HOST}" ]] || { echo "ERROR: missing input directory: ${INPUT_HOST}" >&2; exit 1; }
[[ -s "${CONFIG_HOST}" ]] || { echo "ERROR: missing configuration: ${CONFIG_HOST}" >&2; exit 1; }
[[ ! -e "${OUTPUT_HOST}" ]] || { echo "ERROR: output already exists: ${OUTPUT_HOST}" >&2; exit 1; }

docker info >/dev/null
IMAGE_ID="$(docker image inspect "${IMAGE}" --format '{{.Id}}')"

mkdir -p "${QUIZ_DIR}/logs"

START_UTC="$(date -u '+%Y-%m-%dT%H:%M:%SZ')"
START_EPOCH="$(date '+%s')"

set +e
docker run --rm \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp \
  -v "${REPOSITORY_ROOT}:/work" \
  -w /work \
  "${IMAGE}" \
  /HiC-Pro_3.0.0/bin/HiC-Pro \
    -i /work/quiz2/work/testdata/test_data \
    -o "/work/quiz2/work/${RUN_NAME}" \
    -c /work/quiz2/config/config_test_docker.txt \
  2>&1 | tee "${LOG_FILE}"
RUN_STATUS="${PIPESTATUS[0]}"
set -e

END_EPOCH="$(date '+%s')"
END_UTC="$(date -u '+%Y-%m-%dT%H:%M:%SZ')"

{
  echo "start_utc=${START_UTC}"
  echo "end_utc=${END_UTC}"
  echo "elapsed_seconds=$((END_EPOCH - START_EPOCH))"
  echo "image=${IMAGE}"
  echo "image_id=${IMAGE_ID}"
  echo "run_name=${RUN_NAME}"
  echo "exit_status=${RUN_STATUS}"
} | tee "${RUNTIME_FILE}"

if [[ "${RUN_STATUS}" -ne 0 ]]; then
  echo "ERROR: HiC-Pro failed. Check ${LOG_FILE}" >&2
  exit "${RUN_STATUS}"
fi

echo "HiC-Pro run completed: ${OUTPUT_HOST}"
