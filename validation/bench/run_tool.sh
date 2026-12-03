#!/bin/bash
# Phase B: everything that is timed with nothing beside it. Start it when run_originals.sh
# has ended. Every part skips what it has already written, so the script can be started again.
#   DATA_DIR=... QTL_DIR=... WORK_DIR=... BIN=path/to/mr_fast [PLINK=...] run_tool.sh
here=$(cd "$(dirname "$0")" && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
log() { date +"%H:%M:%S $*" >> "$WORK_DIR/phaseB.log"; }
# 1. mr_fast: every call of the two campaigns, the hard cases and the scaling tables
for s in sub scale clump trait gene; do
  log "tool $s"; python3 "$here/time_tool.py" "$BIN" "$DATA_DIR" "$QTL_DIR" "$WORK_DIR" "$WORK_DIR/tool_calls.tsv" $s
done
# 2. the originals that are run alone: clumping on the full panel (PLINK holds the panel's
#    variant list in memory), and what an R process costs before it computes anything
log "originals alone"
ls "$DATA_DIR/work/clumped" | sed -n 's/\.in\.tsv$//p' | sed 's/^/clump_trait /' > "$WORK_DIR/jobs_alone.txt"
"$here/run_originals.sh" "$WORK_DIR/jobs_alone.txt" 1
[ -e "$WORK_DIR/startup.tsv" ] || python3 "$here/measure.py" "$WORK_DIR/startup.tsv" R_packages --reps 3 -- \
  Rscript -e 'suppressMessages({library(TwoSampleMR); library(MRPRESSO); library(ieugwasr); library(data.table)})'
grep -q mr_fast "$WORK_DIR/startup.tsv" || python3 "$here/measure.py" "$WORK_DIR/startup.tsv" mr_fast_selftest --reps 3 -- "$BIN" selftest
# 3. Genal on the same tables (one process per set; CPU around the computation)
log "genal"
G="$WORK_DIR/genal_calls.tsv"
if [ ! -e "$G" ]; then
  T=$(ls "$DATA_DIR"/work/pairs/*.tsv | grep -v 'exposure\|outcome')
  for s in mr_all mr_default presso; do
    python3 "$here/other_tools.py" "$WORK_DIR" "$G.part" $s "$WORK_DIR"/sub/n*.tsv 2> /dev/null
  done
  python3 "$here/other_tools.py" "$WORK_DIR" "$G.part" mr_all $T 2> /dev/null
  python3 "$here/other_tools.py" "$WORK_DIR" "$G.part" presso $T 2> /dev/null
  python3 "$here/other_tools.py" "$WORK_DIR" "$G.part" mr_default "$WORK_DIR"/scale/p100.tsv "$WORK_DIR"/scale/p1000.tsv "$WORK_DIR"/scale/p10000.tsv "$WORK_DIR"/scale/pall.tsv 2> /dev/null
  mv "$G.part" "$G"
fi
log "done"
