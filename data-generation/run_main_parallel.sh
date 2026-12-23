#!/usr/bin/env bash
# Produzione: termodinamica (default) o spettro.
set -euo pipefail
cd -- "$(dirname -- "$0")"
exec bash ./run_parallel.sh production "$@"
