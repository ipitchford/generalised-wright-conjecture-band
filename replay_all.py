"""Self-contained replay of every certificate of the wright-band campaign (23 Dec 2026).
Run from any location:  python3.13 -B -O replay_all.py   (paths are relative to this file)
(CPython 3.13.5, python-flint 0.9.0 / FLINT 3.6.0, sympy; numpy/cvxpy are NOT needed for replay).
Every step runs in a subprocess under -O; a step passes only if it exits 0 and prints its PASS marker.
Expected wall time about 17 minutes on one core (frequency test ~6 min, food-limited check ~9 min).
Steps:
  1  step1/corollary.py            Corollary 1 identities and constants, 13A/3 threshold, Schwarzian of f_c
  2  step2/cert/replay.py          Theorem 2 certificate: bounds, frequency, state (Gram/Bernstein),
                                   interpolation-error bound, local controls, class-form checks
                                   (normal-form sign, domination radius), and six negative controls
  3  step2/falsify/sec3_cells.py   independent Arb re-implementation of the confinement cell test
  4a step3/spectrum.py            Lemma K input: roots of s+exp(-pi s/2) in Re s >= 0 are exactly +-i, simple
  4  step3/continuous_checks.py    Theorem 3 numerical inputs: |v|, H(0), continuous confinement, residue
  5  step3/foodlim_check.py        Corollary 4: food-limited feedback lies in the Theorem 2/3 class, cα in [0,.1]
"""
import os, sys, time, subprocess, hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parent
for k in ("OPENBLAS", "OMP", "VECLIB", "MKL", "BLIS", "NUMEXPR", "RAYON"):
    os.environ[k + "_NUM_THREADS"] = "1"


def need(ok, why):
    if not ok:
        raise ValueError(why)


need(sys.version_info[:3] == (3, 13, 5), "CPython 3.13.5 expected")
# certificate inputs are pinned by hash
pins = {
    "step2/cert/params.json": "4512687b2cd21d37ce08f04e3c2162028f2a5e7fdc58f3af77ea7f564ff4ee56",
    "step2/cert/supply.json": "17d9e9b4ede99b09735cea64865c4578f5678d3b17b3a04f2dc1371bc92c87e6",
    "step2/cert/gram.json.gz": "44da61e05467894ad4ec3b04fe72ff12a62a4e7b5342c3b87f3ab92addc6cd9f",
}
for rel, h in pins.items():
    need(hashlib.sha256((ROOT / rel).read_bytes()).hexdigest() == h, ("hash", rel))
print("PASS input hashes")
steps = [
    ("step1", ["corollary.py"], "PASS"),
    ("step2/cert", ["replay.py"], "PASS replay"),
    ("step2/falsify", ["sec3_cells.py"], "PASS"),
    ("step3", ["spectrum.py"], "PASS spectrum"),
    ("step3", ["continuous_checks.py"], "PASS continuous confinement"),
    ("step3", ["foodlim_check.py", "0.1", "100"], "PASS food-limited band membership"),
]
start = time.monotonic()
for cwd, args, marker in steps:
    t = time.monotonic()
    p = subprocess.run([sys.executable, "-B", "-O"] + args, cwd=ROOT / cwd, text=True, capture_output=True)
    print("==", cwd, " ".join(args), "exit", p.returncode, "elapsed %.1f s" % (time.monotonic() - t), flush=True)
    print(p.stdout.strip()[-3000:])
    need(p.returncode == 0 and marker in p.stdout, (cwd, args, p.stderr[-2000:]))
print("PASS replay_all elapsed %.1f s" % (time.monotonic() - start))
