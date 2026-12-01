#!/usr/bin/env bash
# Thread sweep for the OpenMP build on 2.5D_inplane: builds the serial and
# OpenMP binaries, checks that the seismograms match across thread counts,
# and prints the time-loop and compute_Fint times (median of 3 runs).
# Usage: ./bench_omp_threads.sh [threads...]   (default: 1 2 4 8 10)
set -euo pipefail
cd "$(dirname "$0")"
THREADS=${*:-"1 2 4 8 10"}
F90=${F90:-gfortran}
FLAGS="-O3 -march=native -ffp-contract=fast -w"
(cd SRC && make clean >/dev/null && make F90=$F90 OPT="$FLAGS -cpp -DOPT_OMP -DOPT_FINT_PROFILE -fopenmp" EXEC=../bin/sem2dsolve_omp_prof >/dev/null)
work=$(mktemp -d)
cp EXAMPLES/2.5D_inplane/Par.inp "$work/"
cd "$work"
printf "%-8s %-14s %-14s %s\n" threads time_loop_s compute_Fint_s seismograms
for t in $THREADS; do
  loops=(); fints=()
  for r in 1 2 3; do
    OMP_NUM_THREADS=$t "$OLDPWD/bin/sem2dsolve_omp_prof" > log.txt 2>&1
    loops+=("$(awk '/time-loop seconds/{print $NF}' log.txt)")
    fints+=("$(awk '/compute_Fint seconds/{print $NF}' log.txt)")
  done
  if [ "$t" = "$(echo $THREADS | awk '{print $1}')" ]; then cp Ux_sem2d.dat ref_Ux; cp Uz_sem2d.dat ref_Uz; same="reference"
  elif cmp -s Ux_sem2d.dat ref_Ux && cmp -s Uz_sem2d.dat ref_Uz; then same="identical"; else same="DIFFER"; fi
  med() { printf "%s\n" "$@" | awk '{printf "%.4f\n", $1}' | sort -g | sed -n 2p; }
  printf "%-8s %-14s %-14s %s\n" "$t" "$(med "${loops[@]}")" "$(med "${fints[@]}")" "$same"
done
