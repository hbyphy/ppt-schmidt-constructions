#!/bin/sh
set -eu
cd "$(dirname "$0")"
: "Use PY to override the local research interpreter on other systems."
PYTHON_BIN=$(printenv PY || printf %s python3)
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"$PYTHON_BIN" -c 'import sys
if not __debug__: raise RuntimeError("Assertions must be enabled.")
print(sys.version)'
run_check() {
    printf '\n--- %s ---\n' "$*"
    "$PYTHON_BIN" "$@"
}
case "${1:-}" in ""|--arb|--six) ;; *) echo "Usage: sh check.sh [--arb|--six]" >&2; exit 2 ;; esac
run_check quartic/verify.py
run_check quartic/crosscheck.py
run_check quartic/crops.py
for name in six-rank14 six-rank11 six-dyadic four-six; do
    if test "$name" = four-six && test "$#" -eq 1 && test "$1" = "--six"; then
        run_check length/verify.py --six
        exit 0
    fi
    (cd "$name"
     "$PYTHON_BIN" -c 'import hashlib,pathlib
for line in pathlib.Path("SHA256SUMS").read_text().splitlines():
    digest,path = line.split(None,1)
    assert hashlib.sha256(pathlib.Path(path).read_bytes()).hexdigest() == digest, path
print("Manifest verified.")'
     run_check verify.py
     if test "$name" = four-six; then
        run_check verify.py --real
        run_check rational.py
        run_check five.py
        run_check trace101.py
        if test "$#" -eq 1 && test "$1" = "--arb"; then
            run_check crosscheck.py
            run_check crosscheck.py --real
            run_check trace101_alt.py
        fi
     elif test -f crosscheck.py; then run_check crosscheck.py; fi)
done
run_check length/verify.py
run_check length/paired.py
if test "$#" -eq 1 && test "$1" = "--arb"; then
    run_check length/crosscheck.py
    run_check length/paired_alt.py
fi
run_check wronskian/verify.py --verify
run_check wronskian/crop.py
run_check wronskian/seven.py
run_check exterior/verify.py
run_check exterior/state.py
run_check support-lift/build.py --verify
"$PYTHON_BIN" -c 'import sympy as s; print("SymPy",s.__version__)'
run_check wronskian/corner.py
run_check wronskian/seven_identity.py
run_check exterior/crosscheck.py
run_check support-lift/crosscheck.py
run_check exact6.py
run_check even.py
echo "All checks passed. Read the manuscripts for the analytic universal arguments."
