#!/usr/bin/env bash
# Serie temporali per termalizzazione e autocorrelazioni.
set -euo pipefail
cd -- "$(dirname -- "$0")"
exec bash ./run_parallel.sh tau "$@"
