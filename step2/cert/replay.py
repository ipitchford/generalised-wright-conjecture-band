import os, sys, time, subprocess
from pathlib import Path

os.chdir(Path(__file__).resolve().parent)
for k in ("OPENBLAS", "OMP", "VECLIB", "MKL", "BLIS", "NUMEXPR", "RAYON"):
    os.environ[k + "_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
os.environ["TMPDIR"] = os.getcwd()
from common import need

need(len(sys.argv) == 1, "no arguments expected")
start = time.monotonic()
for name, flag, msg in [
    ("bounds", "", "PASS norms"),
    ("frequency", "", "PASS frequency"),
    ("state", "", "PASS state 17550"),
    ("interp", "", "PASS interpolation"),
    ("classchecks", "", "PASS class domination radius"),
    ("controls", "", "PASS local"),
    ("controls", "above", "negative quadratic"),
    ("controls", "coefficient", "homological residual"),
    ("frequency", "sign", "tail"),
    ("state", "gram", "('state pivot',"),
    ("interp", "fault", "('interpolation error too large',"),
    ("classchecks", "fault", "('normal form: analytic inequality fails',"),
]:
    t = time.monotonic()
    p = subprocess.run(
        [sys.executable, "-B", "-O", name + ".py"] + ([flag] if flag else []),
        text=True,
        capture_output=True,
    )
    print(
        name,
        flag or "positive",
        "exit",
        p.returncode,
        "elapsed %.3f" % (time.monotonic() - t),
    )
    if flag:
        print(p.stderr.splitlines()[-1])
        need(p.returncode == 1 and ("ValueError: " + msg) in p.stderr, p.stderr)
    else:
        print(p.stdout.strip())
        need(p.returncode == 0 and msg in p.stdout, p.stderr)
print("PASS replay elapsed %.3f" % (time.monotonic() - start))
