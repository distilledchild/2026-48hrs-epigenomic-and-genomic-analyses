#!/usr/bin/env bash

set -euo pipefail

QUIZ_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
HOMER_DIR="${QUIZ_DIR}/software"

mkdir -p "${HOMER_DIR}" "${QUIZ_DIR}/logs"

curl -L --fail --retry 3 \
  "http://homer.ucsd.edu/homer/configureHomer.pl" \
  -o "${HOMER_DIR}/configureHomer.pl"

(
  cd "${HOMER_DIR}"
  perl configureHomer.pl -install homer 2>&1 \
    | tee "${QUIZ_DIR}/logs/install_homer.log"
  perl configureHomer.pl -install hg19 2>&1 \
    | tee "${QUIZ_DIR}/logs/install_hg19.log"
)

echo "HOMER and the hg19 package were installed in ${HOMER_DIR}"
