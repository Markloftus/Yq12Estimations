#!/usr/bin/env bash
set -euo pipefail
P=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
if [[ "${1:-}" == --help || "${1:-}" == -h ]]; then exec "${PYTHON:-python}" "$P/LRKmer-v1.0.py" --help; fi
INPUT=${1:?Usage: run_LRKmer.sh input.fastq.gz output.json [options]}; OUTPUT=${2:?output.json required}; shift 2
[[ "$OUTPUT" == *.json ]] || { echo 'Output must end in .json' >&2; exit 1; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
exec "${PYTHON:-python}" -u "$P/LRKmer-v1.0.py" --input "$INPUT" --out "$OUTPUT" --cache-dir "${CACHE_DIR:-$P/cache}" "$@"
