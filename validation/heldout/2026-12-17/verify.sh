#!/bin/sh
# Run from this directory with an executable and a new output directory.
set -eu
[ "$#" -eq 2 ] || { echo "usage: sh verify.sh /path/to/mr_fast NEW_OUTPUT_DIR" >&2; exit 2; }
export LC_ALL=C TZ=UTC OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
sha256sum -c review.sha256
binary=$(realpath "$1")
mkdir "$2"
out=$(realpath "$2")
here=$(pwd)
tar -xJf reference.tar.xz -C "$out"
cp protocol.md generate.py calls seeds seed.py plink-record original.R replay.py manifest.json compare.py audit.py "$out/"
cd "$out"
python3 replay.py "$binary" run 45ee714e8169a2ce1b21402a706b2888f22ce4fec02625f27725fc079848a20b
python3 compare.py run
python3 audit.py "$binary" run "$here/first"
echo 'Matched the first run in both modes.'
