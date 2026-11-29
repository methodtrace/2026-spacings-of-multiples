#!/bin/sh
# Run every check and certificate verifier, write outputs/MANIFEST.sha256 and compare it with
# the committed expected manifest. Usage: sh run_all.sh [--quick]
set -u
cd "$(dirname "$0")" || exit 2
PY="${PYTHON:-python3}"
PYTHONDONTWRITEBYTECODE=1
export PYTHONDONTWRITEBYTECODE
MODE=""
EXPECTED="expected/MANIFEST.sha256"
if [ "${1:-}" = "--quick" ]; then
    MODE="--quick"
    EXPECTED="expected/MANIFEST-quick.sha256"
fi
rm -rf outputs
mkdir outputs
status=0
start=$(date +%s)
# The checks and the three certificate chains are independent, so they run in parallel, one
# process each; a chain runs its own steps in order.
pids=""
for script in \
    checks/check_mass.py \
    checks/check_two_generators.py \
    checks/check_extremes.py \
    checks/check_golden.py \
    checks/check_sparse.py
do
    "$PY" "$script" $MODE &
    pids="$pids $!"
done
( "$PY" certificates/minimizer_221688/compute.py && "$PY" certificates/minimizer_221688/verify.py ) &
pids="$pids $!"
( "$PY" certificates/mixed_stencil/verify.py && "$PY" certificates/mixed_stencil/verify_independent.py ) &
pids="$pids $!"
( "$PY" certificates/transfer_73_125/verify.py && "$PY" certificates/transfer_73_125/audit.py ) &
pids="$pids $!"
for pid in $pids; do
    wait "$pid" || status=1
done
"$PY" tools/write_manifest.py "$EXPECTED" || status=1
end=$(date +%s)
echo "elapsed: $((end - start)) s"
if [ "$status" -eq 0 ]; then
    echo "ALL CHECKS PASSED"
else
    echo "SOME CHECKS FAILED"
fi
exit "$status"
