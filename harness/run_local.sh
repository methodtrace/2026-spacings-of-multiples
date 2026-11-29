#!/bin/sh
# Harness for one machine. It does not change the
# code, the data or the outputs; it only runs the full suite and keeps a record of the run.
#
# Usage, from anywhere:  sh harness/run_local.sh <label>
# The label is required and is the only name recorded; choose one that is safe to publish
# (for example run1-py313). The machine's host name is never recorded.
# Optional: PYTHON=/path/to/python3 to choose the interpreter.
#
# The record goes to runs/<label>-<UTC timestamp>/ next to this folder's parent:
#   environment.txt  interpreter, OS and CPU
#   run_all.log      the suite's own output
#   MANIFEST.sha256  the manifest of outputs/ from this run
#   result.txt       PASS or FAIL, and whether the manifest equals expected/MANIFEST.sha256
set -u
ROOT=$(cd "$(dirname "$0")/.." && pwd)
if [ $# -lt 1 ] || [ -z "$1" ]; then
  echo "usage: sh harness/run_local.sh <label>   (the label names the run record)" >&2
  exit 2
fi
LABEL=$1
case "$LABEL" in
  *[!A-Za-z0-9._-]*) echo "label may contain only letters, digits, dot, underscore and hyphen" >&2; exit 2 ;;
esac
PY=${PYTHON:-python3}
STAMP=$(date -u +%Y%m%dT%H%M%SZ)
REC="$ROOT/runs/$LABEL-$STAMP"
mkdir -p "$REC"
{
  echo "label: $LABEL"
  echo "utc: $STAMP"
  echo "python: $("$PY" -c 'import sys, platform; print(sys.version.split()[0], platform.python_implementation())')"
  echo "os: $(uname -srm)"
  "$PY" -c 'import platform; print("machine:", platform.machine()); print("processor:", platform.processor() or "n/a")'
} > "$REC/environment.txt"
cd "$ROOT" || exit 2
PYTHON="$PY" sh run_all.sh > "$REC/run_all.log" 2>&1
status=$?
cp outputs/MANIFEST.sha256 "$REC/MANIFEST.sha256"
if cmp -s outputs/MANIFEST.sha256 expected/MANIFEST.sha256; then same=yes; else same=no; fi
if [ "$status" -eq 0 ]; then res=PASS; else res=FAIL; fi
printf 'result: %s\nmanifest identical to expected: %s\n' "$res" "$same" > "$REC/result.txt"
cat "$REC/result.txt"
echo "record: $REC"
exit "$status"
