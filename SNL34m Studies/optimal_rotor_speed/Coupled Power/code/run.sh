#!/bin/bash
set -eu
cd "$(dirname "$0")/.."
mkdir -p results
run_cases(){
    for rpm; do
        target="results/rpm_$rpm"
        if [ -f "$target/baseline.csv" ] && [ "$(wc -l < "$target/baseline.csv")" -eq 24001 ]; then continue; fi
        mkdir -p "$target"
        julia --startup-file=no code/coupled_sweep.jl "$rpm" > "$target/run.log" 2>&1 || return 1
    done
}
run_cases 37.5 37.0 38.0 36.5 36.75 &
first=$!
run_cases 37.75 37.25 36.25 36.0 &
second=$!
wait "$first"
wait "$second"
