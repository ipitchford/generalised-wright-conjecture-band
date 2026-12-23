# Recorded runs

Both runs used a fresh copy of this bundle made read-only (`chmod -R a-w`) before running, so they also show
that the verifiers write nothing into the bundle. Apple silicon, macOS, CPython 3.13.5, one thread,
23 December 2026. Outputs in `expected/` (the copy's path is replaced by `<fresh-copy>`).

| Command | Result | Wall time | Peak memory |
|---|---|---|---|
| `./verify.sh quick` | exit 0, `PASS verify.sh quick` | 17 s | small (not recorded) |
| `./verify.sh full` | exit 0, `PASS replay_all`, `PASS verify.sh full` | 540 s | 0.09 GB |

The full run covers every verifier, including all scripts changed after the adversarial review
(`step1/corollary.py`, `step2/cert/replay.py`, `step2/cert/interp.py`, `step2/cert/classchecks.py`,
`step3/spectrum.py`, `step3/continuous_checks.py`, `step3/foodlim_check.py`, `step2/falsify/sec3_cells.py`)
and the six negative controls.
