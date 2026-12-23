# Claim binding

Each statement of `paper/wright-band.tex` and each computer-assisted subclaim it uses, with its proof location,
verifier and command. Commands run from the bundle root with the pinned interpreter (`$PYTHON`) and one thread;
`./verify.sh full` runs every row. "Analytic" means proved in the text with no verifier. [LM] is
DOI 10.5281/zenodo.25544168, whose arguments are reused where stated.

## Theorem 1.1 (discrete band, d ≥ 23): GAS iff 0 < α ≤ A(d), for f in the band class B_d

| Part | Proof | Verifier | Command (expected marker) |
|---|---|---|---|
| f_c ∈ B_d ∩ B_c for c ∈ [-0.3, 0.15]: band and D range at c = -0.3, 0.15; monotonicity in c | Lemma 2.2 | `step2/cert/bounds.py` + analytic | `cd step2/cert && $PYTHON -B -O bounds.py` (`PASS feedback cells 28504`) |
| Limit sets; eventual bound y ≤ (d+1)A·1.0834 ≤ 1.738105 < 1.739 | Lemma 3.1 | analytic; `classchecks.py` | `cd step2/cert && $PYTHON -B -O classchecks.py` (`PASS class domination radius`) |
| Instability α > A, exponential stability α < A | Sec. 3.2, [LM Prop. 3.1] | analytic | none |
| Endpoint α = A: Re γ < 0 for all d ≥ 1 and c_eff < 1 - 1/π | Lemma 3.2, [LM Prop. 3.3] | analytic; `classchecks.py` (Arb check, control d = 23..3000) | same (`PASS class normal form`) |
| Confinement: α ≤ .95A no survivors; α ≤ A box [-.872, .553] | Prop. 3.3 | `bounds.py`; independent `step2/falsify/sec3_cells.py` | `bounds.py` (`PASS excursion`); `cd step2/falsify && $PYTHON -B -O sec3_cells.py` (`PASS sec3 cells`) |
| v² ≤ 1.23, r² + .139r - .0271 ≤ 0 | Prop. 3.4 | `bounds.py` | `bounds.py` (`PASS norms`) |
| Frequency-domain inequality, s ∈ [0, π/94] | Prop. 3.5 | `frequency.py` + `supply.json` | `cd step2/cert && $PYTHON -B -O frequency.py` (`PASS frequency 5107190`) |
| Pointwise inequality, 17,550 vertices | Prop. 3.6 | `state.py` + `gram.json.gz` + `supply.json` | `cd step2/cert && $PYTHON -B -O state.py` (`PASS state 17550`) |
| Interpolation error < 1.005e-15 (allowance 1e-6) | Prop. 3.6 | `interp.py` | `cd step2/cert && $PYTHON -B -O interp.py` (`PASS interpolation`) |
| Exclusion of complete orbits | Sec. 3.6, [LM Prop. 6.4] | analytic | none |

## Corollary 1.2 (Hassell, Maynard Smith–Slatkin, Bellows) and the θ-logistic remark

| Part | Proof | Verifier | Command |
|---|---|---|---|
| Exact reduction to f_c, c = -α/(bγ - α); θ-logistic c = α/(γ + α) | Sec. 3.7 | `step1/corollary.py` (sympy; θ-logistic at rational points as a control, the identity is shown in the text) | `cd step1 && $PYTHON -B -O corollary.py` (`PASS Bellows`) |
| c ≥ -0.3 iff α ≤ 3bγ/13; 13A(23)/3 = 0.28960 | Sec. 3.7 | same | same (`PASS corollary 13/3`) |

## Theorem 1.3 (continuous band: global attractivity for 0 < κ ≤ π/2; GAS for κ < π/2)

| Part | Proof | Verifier | Command |
|---|---|---|---|
| Limit sets, entire solutions (diagonal continuation) | Lemma 4.1 | analytic | none |
| Exponential stability for κ < π/2 | Lemma 4.2 | analytic | none |
| Continuous confinement: κ ≤ .95π/2 no survivors; κ ≤ π/2 box | Lemma 4.3 | `step3/continuous_checks.py` | `cd step3 && $PYTHON -B -O continuous_checks.py` (`PASS continuous confinement`) |
| Spectrum: only ±i in Re s ≥ 0, simple | Lemma 4.4 | `step3/spectrum.py` | `cd step3 && $PYTHON -B -O spectrum.py` (`PASS spectrum`) |
| Kernel decay, transform, ∫k = 1 + Im B* ∈ (.41, .425), ∫|k| ≤ 1.05 (Fatou from the discrete bound) | Lemma 4.4 | analytic; `continuous_checks.py` (∫k) | same (`PASS H_c(0)`) |
| Representation r = k * D | Lemma 4.5 | analytic | none |
| |v| ≤ 1.0834; r interval | Sec. 4.4 | `continuous_checks.py` | same (`PASS continuous v`) |
| Frequency inequality at s = 0; pointwise inequality at ρ = 0 | Sec. 4.4 | `frequency.py`, `state.py` (s = 0 and ρ = 0 lie in the certified ranges) | as above |
| Exclusion of nonzero entire solutions | Prop. 4.6 | analytic | none |

## Corollaries 1.4–1.6

| Part | Proof | Verifier | Command |
|---|---|---|---|
| Schwarzian identity (6) and S f_c < 0 for c < 0; (H) for g = κ f_c(-x) | Sec. 2.1, Sec. 5 | `step1/corollary.py` (exact sympy) + analytic | `cd step1 && $PYTHON -B -O corollary.py` (`PASS Schwarzian`) |
| Food-limited feedback in B_c for C ∈ [0, 0.1] (6,135,200 checks) | Cor. 1.5 | `step3/foodlim_check.py` | `cd step3 && $PYTHON -B -O foodlim_check.py 0.1 100` (`PASS food-limited band membership`) |
| Wright's equation (f_0) | Cor. 1.6 | via Lemma 2.2 | as above |

## Negative controls (run by `step2/cert/replay.py` and `verify.sh quick`)

| Corruption | Expected diagnostic |
|---|---|
| α = (1 + 1e-9)A at d = 23 | `negative quadratic` |
| h20 + .001 | `homological residual` |
| supply sign reversed | `tail` |
| Gram diagonal entry -1 | `('state pivot',` |
| interpolation bound × 1e10 | `('interpolation error too large',` |
| c_eff = 0.69 | `('normal form: analytic inequality fails',` |
