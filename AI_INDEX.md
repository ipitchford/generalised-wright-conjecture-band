# AI index

Compact index for automated readers. Human readers should start with `README.md`.

- **Claim A (discrete).** For every d >= 23 and every feedback f in the certified band B_d (contains f_c,
  -0.3 <= c <= 0.15), the zero solution of Y_{n+1} - Y_n = -alpha f(Y_{n-d}) is GAS iff 0 < alpha <= A(d) = 2 sin(pi/(4d+2)).
- **Corollary.** Delayed Hassell / Maynard Smith–Slatkin / Bellows maps x' = beta x/(1+x_{n-d}^gamma)^b, d >= 23:
  LAS <=> GAS whenever b*gamma >= 13A(d)/3 (0.2896 at d = 23).
- **Claim B (continuous).** For f in B_c and 0 < kappa <= pi/2, every solution of y' = -kappa f(y(t-1)) tends to 0 (attractivity; at kappa = pi/2 Lyapunov stability is not claimed);
  GAS for kappa < pi/2.
- **Corollaries.** Generalised Wright conjecture (DHKT Conj. 1 / LPRTT Conj. 1.2) for g(x) = kappa f_c(-x),
  -0.3 <= c < 0, including 37/24 < -g'(0) <= pi/2; food-limited equation sharp threshold alpha r <= (pi/2)(1 + c alpha)
  for 0 <= c alpha <= 0.1; Wright's equation (c = 0; known, independent proof here).
- **Novelty scope.** Cases not found in a bounded prior-art search (OpenAlex citations, arXiv, Hexagon, Zenodo,
  GitHub, AIM list); no priority claim. C = c alpha = 0 is classical Wright.
- **Method.** Builds on DOI 10.5281/zenodo.25544168 (Levin–May, all delays): IQC + pointwise Gram/Bernstein
  certificate, now over a feedback band; continuous case at theta = 0.
- **Status.** Computer-assisted; Arb ball arithmetic (python-flint 0.9.0); not formally verified; not refereed;
  AI-assisted, with AI-assisted adversarial review and independent numerical falsification.
- **Run.** `./verify.sh quick` or `./verify.sh full`; nonzero exit on failure; recorded runs in `RUNS.md`, outputs in `expected/`.
- **Pinned environment.** CPython 3.13.5; `requirements.txt`; one thread.
- **Statement-to-verifier map.** `CLAIM_BINDING.md`. **Integrity.** `shasum -a 256 -c SHA256SUMS`.
- **Licences.** Text CC0-1.0; code and data MIT (`LICENSES`).
- **Version.** 0.1.0-candidate, doi:[10.5281/zenodo.25554609](https://doi.org/10.5281/zenodo.25554609)
- **Release records.** [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md) (what was replayed), [RESEARCH_GATES.json](RESEARCH_GATES.json) (dated prior-art searches and open limitations), [CITATION.cff](CITATION.cff); [SHA256SUMS](SHA256SUMS) lists every file except itself
- **Not claimed.** Delays d <= 22; feedbacks outside the band; the full conjectures; Lyapunov stability at kappa = pi/2.
