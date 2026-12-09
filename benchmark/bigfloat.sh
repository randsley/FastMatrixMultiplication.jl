#!/bin/bash
# BigFloat part of the performance study: every configuration in a fresh Julia process (see
# the note in performance.jl). Appends to benchmark/results/performance.csv.
#
#   bash benchmark/bigfloat.sh
set -euo pipefail
cd "$(dirname "$0")/.."
run() { julia --project=benchmark benchmark/performance.jl --types=BigFloat "$@"; }
for N in 64 128 256; do
    run --sizes=$N --methods='mul!'
    for c in 16 32 64; do
        [ $((2 * c)) -le $N ] || continue
        run --sizes=$N --cutoffs=$c --methods='Strassen–Winograd' --cse=true
        run --sizes=$N --cutoffs=$c --methods='Strassen–Winograd' --cse=false
        run --sizes=$N --cutoffs=$c --methods='Strassen' --cse=true
        run --sizes=$N --cutoffs=$c --methods='48 accurate_261' --cse=true
        run --sizes=$N --cutoffs=$c --methods='classical 2x2x2 (control)' --cse=true
    done
done
