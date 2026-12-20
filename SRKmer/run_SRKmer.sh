#!/usr/bin/env bash
set -euo pipefail
P=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
PY=${SRKMER_PYTHON:-${PYTHON:-python}}
if [[ ${1:-} == --* || ${1:-} == -h ]]; then exec "$PY" -u "$P/SRKmer.py" "$@"; fi
INPUT=${1:?Usage: run_SRKmer.sh INPUT OUTPUT_PREFIX [options]}; OUTPUT=${2:?Output prefix required}; shift 2
exec "$PY" -u "$P/SRKmer.py" --input "$INPUT" --out "$OUTPUT" "$@"
