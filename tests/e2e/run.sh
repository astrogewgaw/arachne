#!/bin/sh
# End-to-end test: arachne-sim writes a TEL ring buffer, arachne injects two bursts into it,
# and check.py looks for them in the FRB ring buffer.
#
# Usage: tests/e2e/run.sh BUILD_DIR PYTHON [SIM_OPTIONS...]
#   BUILD_DIR: arachne's build directory (with arachne and arachne-sim).
#   PYTHON:    a Python with numpy, that can import shazam (set PYTHONPATH if needed).
#   SIM_OPTIONS are passed to arachne-sim (e.g. --flipped).
# Set LAUNCH to run arachne under a launcher, e.g. LAUNCH="mpirun -np 1".
set -eu
build=$(cd "$1" && pwd)
python=$2
shift 2
here=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cp "$here/config.toml" "$here/bursts.toml" "$work/"
cd "$work"

"$build/arachne-sim" --nf 1024 --nbeams 4 --fh 500 --bw 200 --blocks 40 --speed 2 --seed 3 \
  --keep "$@" &
sim=$!
sleep 2
${LAUNCH:-} "$build/arachne" -c config.toml -t 4
wait $sim

status=0
"$python" "$here/check.py" injections.csv 3031 3032 || status=$?
# Clean up the shared memory: TEL (3050/3034) and FRB (3031/3032).
for key in 3050 3034 3031 3032; do ipcrm -M "$key" 2>/dev/null || true; done
exit $status
