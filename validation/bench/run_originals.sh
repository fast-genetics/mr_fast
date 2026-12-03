#!/bin/bash
# Phase A: the calls of the originals, PARALLEL at a time (default 3), each one R process
# on one thread. A call that has its result is skipped, so the script can be started again.
#   DATA_DIR=... QTL_DIR=... WORK_DIR=... [PLINK=...] run_originals.sh jobs.txt [PARALLEL]
# Results: WORK_DIR/orig/<kind>__<unit>.tsv (a row per timed call) and WORK_DIR/orig/proc.tsv
# (a row per R process: wall, CPU, peak memory of the process and its children).
# The file WORK_DIR/STOP stops the queue after the calls in flight.
here=$(cd "$(dirname "$0")" && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 HERE=$here
mkdir -p "$WORK_DIR/orig"
one() {
  set -- $1; kind=$1; unit=$2; extra=$3
  out="$WORK_DIR/orig/${kind}__${unit}.tsv"
  [ -e "$out" ] && return 0; [ -e "$WORK_DIR/STOP" ] && return 0
  limit=""; [ "$kind" = presso ] && limit="--timeout 10800"         # three hours for one MR-PRESSO
  [ "$extra" = dump ] && extra="$WORK_DIR/orig/${kind}__${unit}.result.txt"
  date +"%H:%M:%S start $kind $unit" >> "$WORK_DIR/orig/queue.log"
  python3 "$HERE/measure.py" "$WORK_DIR/orig/proc.tsv" "$kind:$unit" $limit -- Rscript "$HERE/time_original.R" "$out" $kind $unit $extra
  date +"%H:%M:%S end $kind $unit" >> "$WORK_DIR/orig/queue.log"
}
export -f one
grep -v '^$' "$1" | xargs -P "${2:-3}" -I{} bash -c 'one "{}"'
