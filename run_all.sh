#!/bin/sh
# Re-run every experiment and test; outputs are written next to the scripts.
# Requires Singular (tested with 4.3.2) on PATH and Python 3 (standard library only).
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
export SINGULARPATH="$HERE/lib"
VER=$(Singular --version </dev/null 2>&1 | head -1)
for f in "$HERE"/examples/ex*.sing "$HERE"/tests/test_*.sing; do
  out="${f%.sing}.out"
  { echo "// Singular session output, $(date -u +%Y-%m-%dT%H:%MZ), $(basename "$f")"; echo "$VER";
    (cd "$(dirname "$f")" && Singular -q --no-rc "$(basename "$f")" </dev/null 2>&1); } > "$out"
  echo "ran $(basename "$f")"
done
(cd "$HERE/examples/paper_appendix" && Singular -q --no-rc sg_examples.sing </dev/null > sg_examples.rerun.out 2>&1 && echo "ran paper_appendix/sg_examples.sing (log: sg_examples.rerun.out)")
(cd "$HERE/python" && python3 h2test_rev.py > h2test_rev.rerun.out && echo "ran python/h2test_rev.py (log: h2test_rev.rerun.out)")
(cd "$HERE/tests" && { python3 crosscheck_random.py 300 2026; echo; python3 crosscheck_random.py 2000 7; echo; python3 crosscheck_random.py 500 11 --big; } > crosscheck_random.out && echo "ran tests/crosscheck_random.py")
grep -l '^   ? ' "$HERE"/examples/*.out "$HERE"/tests/*.out && echo "ERRORS found in the files above" || echo "no Singular errors"
