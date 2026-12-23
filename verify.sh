#!/bin/bash
# Replay every computer-assisted check behind wright-band.tex.
#   ./verify.sh quick   everything except the frequency-domain test (about 6 min) and the
#                       food-limited membership check (about 9 min); all negative controls run
#   ./verify.sh full    everything, via replay_all.py (input hashes pinned), about 13 minutes
# Exit status is nonzero on any failure. Set PYTHON to override the default interpreter.
set -euo pipefail
mode="${1:-}"
if [ "$mode" != "quick" ] && [ "$mode" != "full" ]; then echo "usage: $0 quick|full" >&2; exit 2; fi
here="$(cd "$(dirname "$0")" && pwd)"
PYTHON="${PYTHON:-python3.13}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
"$PYTHON" -B - "$here/requirements.txt" <<'PY'
import sys
from importlib.metadata import version
if sys.version_info[:3] != (3, 13, 5):
    sys.exit("pinned Python 3.13.5 required, found " + sys.version.split()[0])
bad = [l for l in open(sys.argv[1]).read().split() if version(l.split("==")[0]) != l.split("==")[1]]
if bad:
    sys.exit("version mismatch: " + "; ".join(bad))
print("PASS environment (Python 3.13.5, pinned packages)")
PY
start=$(date +%s)
if [ "$mode" = "full" ]; then
    "$PYTHON" -B -O "$here/replay_all.py"
else
    # run <dir> <expected-marker> <script> [args]   (positive check: exit 0 and marker in stdout)
    run() { local d="$1" m="$2"; shift 2; echo "=== $d $*"
        out=$(cd "$here/$d" && "$PYTHON" -B -O "$@"); echo "$out" | tail -4
        case "$out" in *"$m"*) ;; *) echo "FAIL: marker '$m' missing" >&2; exit 1;; esac; }
    # neg <dir> <expected-diagnostic> <script> args  (negative control: exit 1 with diagnostic)
    neg() { local d="$1" m="$2"; shift 2; echo "=== control $d $*"
        set +e; err=$(cd "$here/$d" && "$PYTHON" -B -O "$@" 2>&1 >/dev/null); rc=$?; set -e
        echo "$err" | tail -1
        if [ $rc -ne 1 ] || [[ "$err" != *"ValueError: $m"* ]]; then echo "FAIL: control not rejected as expected" >&2; exit 1; fi; }
    run step1 "PASS Bellows" corollary.py
    run step2/cert "PASS norms" bounds.py
    run step2/cert "PASS state 17550" state.py
    run step2/cert "PASS interpolation" interp.py
    run step2/cert "PASS class domination radius" classchecks.py
    run step2/cert "PASS local" controls.py
    neg step2/cert "negative quadratic" controls.py above
    neg step2/cert "homological residual" controls.py coefficient
    neg step2/cert "tail" frequency.py sign
    neg step2/cert "('state pivot'," state.py gram
    neg step2/cert "('interpolation error too large'," interp.py fault
    neg step2/cert "('normal form: analytic inequality fails'," classchecks.py fault
    run step2/falsify "PASS sec3 cells" sec3_cells.py
    run step3 "PASS spectrum" spectrum.py
    run step3 "PASS continuous confinement" continuous_checks.py
fi
echo "PASS verify.sh $mode in $(( $(date +%s) - start )) s"
