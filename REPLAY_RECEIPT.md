# Release replay

The frozen candidate package (29 files plus its `SHA256SUMS`) was replayed once, from a fresh extraction of a ZIP of
those files made read-only, before the release was assembled. The released files differ from the replayed bytes only as
follows: the DOI and version were added to the date line of `paper/wright-band.tex`, and `paper/wright-band.pdf` was
rebuilt from that source with `latexmk -norc -pdf -halt-on-error` (13 pages; every label keeps its number and page); the
DOI and links to the release records were added to `README.md` and `AI_INDEX.md`; `SHA256SUMS` was regenerated and now
lists every file except itself. Added: this receipt, `RESEARCH_GATES.json`, `CITATION.cff`, `.zenodo.json` and
`.github/workflows/verify.yml` (licensed as stated in `LICENSES`). No code, data or expected output changed.

- Replayed ZIP: SHA-256 `fb5c79032ab1185d5b3017143e3dd5ea3f39b428143564bd4d7f6d2ad3306e63`.
- Started 2026-12-23T06:16:14Z; ended 2026-12-23T06:24:10Z (UTC).
- Machine: Apple M2 8 cores, 16 GB; one thread (OMP, OpenBLAS, MKL and vecLib thread counts set to 1).
- Interpreter: CPython 3.13.5; python-flint 0.9.0 sympy 1.14.0 mpmath 1.3.0.
- Command: `PYTHON=<that interpreter> ./verify.sh full`.

## Results

1. `SHA256SUMS` matched all 29 listed files before the run.
2. `./verify.sh full` exited 0 after 474 s and ended with `PASS verify.sh full`. It checked the pinned environment,
   then ran `replay_all.py` under `python -O`: the input hashes, `step1/corollary.py`, `step2/cert/replay.py` (bounds,
   frequency-domain test, Gram/Bernstein state certificate, interpolation bound, local controls and class checks, and
   the six negative controls, each rejected with its expected diagnostic), the independent cell test
   `step2/falsify/sec3_cells.py`, `step3/spectrum.py`, `step3/continuous_checks.py` and the food-limited membership
   check `step3/foodlim_check.py 0.1 100`. Every step printed its own `PASS` line. Peak resident memory 84 MB.
3. No Python file contains an `assert` statement, so no check can be disabled by `python -O`.
4. The LaTeX source was rebuilt on a separate extraction (pdfTeX 3.141592653-2.6-1.40.29 (TeX Live 2026)); the rebuilt PDF has 13 pages and its text
   equals the text of the shipped candidate PDF.
5. The run changed no file of the read-only extraction.

## Other runs

- Research CI on GitHub (ubuntu-24.04, CPython 3.13.5, the pinned package versions) checks `SHA256SUMS` and runs
  `./verify.sh quick`, which omits the frequency-domain test and the food-limited check and keeps all six negative
  controls; see the repository's Actions page. Timings are not compared.
- Earlier runs by the producer are recorded in `RUNS.md` and `expected/`.

This is a replay by the producer, not an independent reproduction.
