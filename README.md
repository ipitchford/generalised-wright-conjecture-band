# Verification bundle: global attractivity at sharp stability thresholds for a band of delayed feedbacks

This bundle contains every verifier and data file used in `paper/wright-band.tex` (author: Anonymous) and a
driver, `verify.sh`, that replays all computer-assisted steps including the negative controls.

Version 0.1.0-candidate · doi:[10.5281/zenodo.25554609](https://doi.org/10.5281/zenodo.25554609) · author: Anonymous (Evidence Press) · release records: [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md), [RESEARCH_GATES.json](RESEARCH_GATES.json), [CITATION.cff](CITATION.cff)

## Requirements

- macOS (tested), CPython 3.13.5 with the versions in `requirements.txt` (checked before anything runs):
  python-flint 0.9.0 (FLINT 3.6.0, Arb/Acb ball arithmetic), sympy 1.14.0, mpmath 1.3.0.
  No numerical solver is needed: the matrices in `supply.json` and `gram.json.gz` were proposed by
  semidefinite programming and are checked exactly here.
- One CPU thread; under 0.2 GB of memory.

`verify.sh` uses `python3.13` from `PATH` by default (it must be CPython 3.13.5 with the pinned packages); otherwise set `PYTHON`:

```sh
PYTHON=/path/to/python3.13 ./verify.sh full
```

## Usage

```sh
./verify.sh quick   # about 1 minute: all checks except the frequency test and the food-limited check
./verify.sh full    # about 13 minutes: replay_all.py, every check, all negative controls
```

Every positive check must print its own `PASS` line, and every negative control must fail with its specific
diagnostic; the exit status is nonzero otherwise. All paths are relative to the scripts, so the bundle runs
from any location, and nothing is written into the bundle (the optional `SEC3_OUT` environment variable
makes `sec3_cells.py` write a transcript to a new file). Recorded runs from a fresh copy: `RUNS.md`;
their outputs are in `expected/`.

## Layout

| Path | Content | Paper |
|---|---|---|
| `step1/corollary.py` | Exact reductions of the Hassell, Maynard Smith–Slatkin, Bellows and θ-logistic maps to f_c; thresholds 13A/3; Schwarzian identity of f_c | Sec. 2.1, Cor. 1.2, Remark in Sec. 3 |
| `step2/cert/bounds.py` | Band membership of f_c (Lemma 2.2), confinement box, bounds on v and r | Lemma 2.2, Props 3.3, 3.4 |
| `step2/cert/frequency.py` + `supply.json` | Frequency-domain inequality, s in [0, π/94] including s = 0 | Prop. 3.5 |
| `step2/cert/state.py` + `gram.json.gz` | Pointwise Gram/Bernstein certificate, 17,550 vertices | Prop. 3.6 |
| `step2/cert/interp.py` | Verified interpolation-error bound in ρ = θ² | Prop. 3.6 |
| `step2/cert/classchecks.py` | Normal-form sign over the band and all delays; domination radius 1.739 | Lemmas 3.1, 3.2 |
| `step2/cert/controls.py` | Normal-form identity at d = 23 and controls | Sec. 3.2 |
| `step2/cert/replay.py` | Driver for step2/cert with six negative controls | |
| `step2/falsify/sec3_cells.py` | Independent ball-arithmetic re-implementation of the confinement cell test | Prop. 3.3 |
| `step3/spectrum.py` | Roots of s + e^{-πs/2} in Re s ≥ 0 are exactly ±i, simple | Lemma 4.4 |
| `step3/continuous_checks.py` | Continuous confinement, |v| bound, ∫k enclosure, residue | Lemma 4.3, Sec. 4.4 |
| `step3/foodlim_check.py` | Food-limited feedback lies in the band for C = cα in [0, 0.1] | Cor. 1.5 |
| `replay_all.py` | Pins input hashes and runs all of the above | |
| `params.json` | Band constants (blocks, slopes, limits, box, D range) | Sec. 2.2 |

Section and statement numbers refer to the compiled PDF in `paper/`.

## Data files

- `step2/cert/params.json`: the constants of Definition 2.1 and of the certificates, as decimal strings.
- `step2/cert/supply.json`: the matrices S (8×8) and U (2×2) as finite decimals; their symmetric parts are used.
- `step2/cert/gram.json.gz`: Gram proposals, constraint weights and identity multipliers per block, angle,
  strength, Y and j index. Proposals only: the verifier enforces the polynomial identity exactly by residual
  distribution and proves positivity by interval pivots.

## Licences

Text: CC0 1.0. Code and data: MIT. See `LICENSES`.
