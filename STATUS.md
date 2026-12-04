# STATUS

Written 2026-12-04 by the steward pass (branch `agents/pilot-steward`, base `791f509`).
Nothing in `results.md`, `plan.md`, the scripts or `docs/` was edited; this file only reports.
Numbers below come from `checks/verify_kappa_output.md` and from a full rerun of the scanner.

Labels: **Proved (reference)** = theorem with a reference or a complete proof in `docs/` ·
**Theory (derived, not yet in code)** = derived in `docs/`, no code exercises it ·
**Empirical (script, output)** = produced by a script in this repo, with the output file named ·
**Open** = stated as open, or not settled by any computation here.

## 1. Working and verified

| What | How it was checked | Result |
|---|---|---|
| The scanner runs end to end | `python rboi_kesten_scanner.py` on Python 3.11.18 and 3.13.18 | exit 0 in 21-23 s; 8 cases, dependence test, 12 plots |
| The tracked scan output is reproducible | byte comparison of the rerun with the tracked files | `scan_results.csv` and `scan_results.txt` identical on both Python versions |
| Runs are deterministic | every simulation function defaults to `seed=2026` | same streams on repeat (`tests/test_scanner_smoke.py`) |
| kappa*_theory for all 8 cases | independent series + bisection solver, closed form a^kappa = 2^(kappa+1) - 1 | 4 roots agree with the csv to its 4 decimals (1.0000, 1.0000, 2.7635, 0.3429); 4 cases have no positive root, as stated |
| kappa*_emp for the 4 cases that have one | independent replay of the orbit protocol, seed 2026 | 1.0284, 0.9947, 2.4342, 0.3447: identical to the csv to 4 decimals |
| Hill@0.02 and pareto_alpha | recomputed from the replayed Delta samples | 7 of 7 and 7 of 7 identical to the csv to 4 decimals (5x+1 raw has no finite sample) |
| 7x+1 SSI on the Kesten-Goldie exponent | K-sample root and tail fit vs exact 0.3429 | kappa*_emp +0.50% (other seeds -0.14%, -0.53%, -1.14%); Hill@0.02 -0.49%; pareto_alpha -0.37% |
| Canonical Collatz SSI is pinned, light-tail | exact: M_max = 0.75, no positive root; Hill over 9 thresholds, 3 seeds | Hill moves 9.38 -> 3.29 with threshold; drift 0.550 / 0.558 / 0.619 (criterion > 0.4); Hill / u stays in 0.94-1.13, the signature of an exponential-type tail |
| K-law total-variation gaps in the README | recomputed with the scanner's own functions (120k samples) | 0.0172 for the two canonical cases; 0.0025-0.0031 for the others |
| `representation_screener.py` runs | `pslq --target "pi/4"`, `reparam --predicate repunit --limit 5000` | both return JSON; `pslq` finds 4x - pi = 0 |
| Tests | `python -m pytest -q` | 28 passed in about 15 s |
| Branches | `git ls-remote --heads origin` | `dev`, `qa`, `main` all exist (same commit at the start of this pass) |

## 2. Claims in results.md

| # | Claim (results.md) | Label | Evidence | Note |
|---|---|---|---|---|
| T | Table of 8 cases (theory E[M], emp. E[log M], kappa*_theory, kappa*_emp, regime) | Empirical (`rboi_kesten_scanner.py`, `scan_results.csv`) | every number reproduced; theory columns also recomputed independently | - |
| 1 | The regime picture holds across all 8 cases | Empirical (`rboi_kesten_scanner.py`, `scan_results.csv`, `plots/regime_summary.png`) | signs of theory E[M] - 1 and of E[log M] recomputed for all 8 | The quadrant placement uses theory E[M]; the regime definitions themselves are Proved (reference), see section 4 |
| 2 | Canonical 3x+1 SSI is pinned; Hill drifts 9.4 -> 4.2 | Proved (reference) for "no positive root" (Lemma 4 of `docs/generalized collatz.pdf`); Empirical for the Hill drift (`scan_results.txt`) | 9.3820 at 0.1% and 4.2237 at 10% reproduced; 2 further seeds give 9.02 -> 4.24 and 9.87 -> 4.22 | - |
| 3 | Canonical 3x+1 raw gauge on the critical line: theory 1.00, empirical 1.03, Hill range 0.84-1.39 | Empirical (`scan_results.txt`) | kappa*_emp 1.0284 (+2.84%); Hill 0.8398-1.3904 reproduced; other seeds give kappa*_emp +2.15%, +2.13%, +1.28% | E[M] = 1 exactly for a = 3 under Geom(1/2) is Proved (direct sum) |
| 3b | SSI r=6 synthetic: "Hill plateau flat at 1.00 with only 0.5% error" | Empirical (`scan_results.txt`) | kappa*_emp 0.9947 (-0.53%, n_K = 20000); Hill curve 1.1394 at 0.1% -> 0.9827 at 10%; pareto_alpha 1.0078 (+0.78%) | The 0.5% figure is the kappa*_emp column (K-sample root). See proposal P2 |
| 4 | 7x+1 SSI: 0.343 vs 0.345, 0.5% relative error, Hill stable 2%-10% | Empirical (`scan_results.txt`) | +0.50%; Hill 0.3413 / 0.3417 / 0.3420 at 2% / 5% / 10% | iid control (a = 3.5) gives Hill +1.17% / +2.01% / +1.29% at the same fractions |
| 5 | 5x+1 SSI intermittent; kappa*_emp 12% below theory; Hill 2.46 -> 2.06 | Empirical (`scan_results.txt`) | 2.4342 vs 2.7635 = -11.92% reproduced; Hill 2.4637 -> 2.0614 reproduced | New: section 3 below shows what the gap consists of |
| 6 | Dependence test: shuffled-K median p99 is 89% of true, iid-K 86% | Empirical (`rboi_kesten_scanner.py`, `scan_results.txt`) | 0.8862 and 0.8564 reproduced by the scanner rerun | Not recomputed independently |
| Q1 | Does K_n satisfy exponential phi-mixing? | Open | no code | plan.md step 1 |
| Q2 | Is the 5x+1 SSI gap finite-sample bias or model mismatch? | Open, with new evidence | `checks/verify_kappa_output.md` sections 2b, 3, 4 | section 3 below |
| Q3 | Does the critical regime produce the predicted log-corrections? | Open | no code | see open question O1 in section 6 |
| Q4 | Does block structure in K_n separate from the true path? | Open | no code | plan.md step 2 |
| Q5 | Do the inverse-branch constraints (Lemma 7) hold empirically for 3x+1? | Theory (derived, not yet in code) | Lemma 7 is status T in the doc | plan.md step 4 |

README statements not repeated in results.md: the K-law TV gaps (Empirical, reproduced: 0.0172 and 0.0025-0.0031) and the explosive r=8 survival plot as a caution example (Empirical, `plots/survival_explosive_boundary.png`; E[log M] = 0 exactly for a = 4 is Proved by direct sum).

## 3. What the check adds on 5x+1 SSI

Stated in results.md: kappa*_theory 2.764, kappa*_emp 2.434, 12% below. Recomputed: 2.7635 and 2.4342, -11.92%. Confirmed.

Two different quantities carry a gap, and the computation separates them.

**(a) kappa*_emp, the root of mean(M^kappa) = 1 over the observed K values.**
In the seed-2026 run the orbit enters the 5x+1 cycle {13, 33, 83} at step 308645 of 400000 (13 -> 33 -> 83 -> 13, K = 1, 1, 5). The restart rule of `simulate_rboi` fires on m = 1 or above 400 bits; this cycle meets neither, so all later steps are spent in it: 91355 of the 360000 post-burn steps, 25.38%.

| K sample | n_K | P(K=1) | E[log M] | kappa*_emp | vs 2.7635 |
|---|---|---|---|---|---|
| all post-burn steps (scanner) | 360000 | 0.5428 | -0.5281 | 2.4342 | -11.92% |
| steps before cycle entry | 268645 | 0.5007 | -0.4692 | 2.7564 | -0.26% |
| same seed, restart on cycle entry (variant) | 360000 | 0.5006 | -0.4698 | 2.7583 | -0.19% |
| seed 2027 (inside a cycle for 100.00% of post-burn steps) | 360000 | 0.6667 | -0.7011 | 1.8019 | -34.80% |
| seed 2028 (0.00% in a cycle) | 360000 | 0.5004 | -0.4683 | 2.7587 | -0.17% |
| seed 2029 (11.09% in a cycle) | 360000 | 0.5180 | -0.4968 | 2.6204 | -5.18% |

So for this quantity the gap tracks the share of steps spent in a cycle, and on cycle-free steps the K sample gives the geometric-law exponent to within 0.3%. The same K stream feeds the "5x+1, raw gauge" row (emp. E[log M] +0.1651 vs theory +0.2231; +0.2249 for the cycle-free seed 2028).
The K-law plot (`plots/k_law_crosscheck.png`) uses 120k samples of the same seed, which end before step 308645; that is why it shows TV = 0.0025 for 5x+1 while the 400k-sample run has P(K=1) = 0.5428.

**(b) The Hill tail fit of Delta.**
Hill@0.02 = 2.3727 (-14.14%). Restricting to steps before cycle entry gives 2.4100 (-12.79%), so the cycle accounts for little of this one. An iid control with the exact Geom(1/2) law (a = 2.5, 1,000,000 samples), where kappa* = 2.7635 holds by construction, gives:

| threshold fraction | 0.001 | 0.002 | 0.005 | 0.01 | 0.02 | 0.05 | 0.1 |
|---|---|---|---|---|---|---|---|
| Hill, iid control | 2.7570 | 2.6939 | 2.5950 | 2.5269 | 2.4330 | 2.2680 | 2.0982 |
| vs 2.7635 | -0.24% | -2.52% | -6.10% | -8.56% | -11.96% | -17.93% | -24.08% |
| Hill, 5x+1 SSI scan (csv) | 2.4637 | 2.4695 | 2.5167 | 2.4741 | 2.3727 | 2.2193 | 2.0614 |

The control reproduces the downward profile of the scan at fractions 0.02-0.1 (2.43 / 2.27 / 2.10 vs 2.37 / 2.22 / 2.06) and reaches -0.24% at 0.001. At these sample sizes the Hill estimate for this multiplier law sits below kappa* at the 2%-10% thresholds also when the model holds exactly; a 4,000,000-sample control gives the same profile (-12.36% at 0.02, +0.30% at 0.001). An exact Pareto sample with the same exponent stays within -2% over 0.002-0.2, so the profile belongs to the stationary law of the recursion, not to the estimator code.

What stays open: at fractions 0.001-0.002 the scan gives 2.46-2.47 where the iid control gives 2.69-2.76. Whether that remainder is the cycle segment (its Delta values are bounded and dilute the top order statistics), orbit dependence, or sampling noise at k = 360-720 has not been separated here.

## 4. Claims in docs/

| Doc | Claim | Label | In code? |
|---|---|---|---|
| (background) | Kesten-Goldie: for iid (M, Q) with E[log M] < 0, a root kappa > 0 of E[M^kappa] = 1, E[M^kappa log+ M] < inf, E[Q^kappa] < inf and log M non-arithmetic, P(Delta > x) ~ C x^-kappa | Proved (reference): Kesten, Acta Math. 131 (1973); Goldie, Ann. Appl. Probab. 1 (1991) | used as the prediction; `solve_kesten_kappa_geometric` |
| (background) | Non-arithmetic condition for these laws: log M = log a - K log 2 is non-arithmetic iff log2(a) is irrational; holds for a = 3, 2.5, 3.5 | Proved (elementary); not stated in the docs | no (worth one line in the docs) |
| (background) | The integer-orbit K_n are not iid; applying the theorem to real orbits is a modelling step | Open (README and results.md say so) | dependence test, shuffle and iid controls only |
| `generalized collatz.pdf` | Lemmas 1-2: raw multiplier r / 2^K, contractive (SSI) multiplier (r/2) / 2^K | Theory, in code (`gauge_factor`); doc status T/C and C | yes |
| `generalized collatz.pdf` | Lemmas 3-4: classical SSI has M <= 3/4, hence no positive Kesten exponent | Proved (doc status T; one-line argument) | yes (`solve_kesten_kappa_geometric` returns None; `tests/test_kappa_solver.py`) |
| `generalized collatz.pdf` | Lemma 5: E[M] = a(1-q)/(i-q), critical q* = (a-i)/(a-1) | Theory (derived, not yet in code); doc status T; algebra rechecked by hand for i = 2 (a = 3 -> 1/2, a = 6 -> 4/5) | no: gap G2 |
| `generalized collatz.pdf` | Regime table pinned / intermittent / explosive | Proved (reference) as a classification of the affine recursion; doc status T/C | yes (`classify_regime`) |
| `generalized collatz.pdf` | Lemma 6: admissible inverse branch indices form one residue class mod ord_r(i) | Theory (derived, not yet in code); doc status T | no: gap G3 |
| `generalized collatz.pdf` | Lemma 7: for (3,1,2), m = 0 mod 3 has no odd predecessor; m = 1 -> even k; m = 2 -> odd k | Proved (classical; doc status T), not yet in code | no: gap G3 |
| `generalized collatz.pdf` | Stationary limit under SSI is light-tailed (Gamma-like) | Open as an exact Gamma law (doc: H/C, and on its quarantine list); light tail itself is Empirical (`scan_results.txt`, section 1 above) | Gamma fit in `fit_gamma_pareto` |
| `generalized collatz.pdf` | Bowen exponent for the inverse IFS; cocyclic phase field / Cassini transition | Theory (derived, not yet in code); doc status C/T and H/C | no: gap G7 (`inverse_bowen.py`, `cocyclic_phase_checker.py` are named in the doc and absent from the repo) |
| `lemma_B_bounded.pdf` | Lemma B: under a valuation cap and exponential phi-mixing, S_n is kappa-subgaussian with kappa independent of n | Theory (derived, not yet in code); the doc gives a proof sketch, conditional on the mixing hypothesis | no: gap G1 |
| `lemma_B_bounded.pdf` | Three-Gaussian decomposition (Hua-Song-Tudose) and its corollary | Proved (reference) per the doc; the reference itself was not looked up in this pass | no |
| `modular_pyramid.pdf` | Prop. 3.1: multinomial path multiplicity | Proved (in doc; standard) | no: gap G6 |
| `modular_pyramid.pdf` | Prop. 3.2 and Cor. 3.1: iterated value, prefactor prod (a_r / m^c_r)^k_r, classical 3^k1 / 2^k | Proved (in doc) | no: gap G6 |
| `modular_pyramid.pdf` | Delannoy layer | Open (doc: structural analogy, not a theorem) | no |
| `piecewise_endomorphisms.pdf` | Schema X_{t+1} = Phi(X_t, H_t, lambda) | Notation (doc: "not a deep theorem") | no |
| `piecewise_endomorphisms.pdf` | Mahler representation (Prop. 2.1); logistic lambda = 4 conjugacy | Proved (reference): Mahler 1958; classical | no |
| `piecewise_endomorphisms.pdf` | Collatz-Mandelbrot and Collatz-logistic correspondences | Open (doc: analogies) | no |
| `summary_lagrange_series.pdf` | 3/4 heuristic: geometric mean of 3 / 2^K under P(K=k) = 2^-k | Proved as a computation; heuristic for integer orbits (doc says so). Same number as exp(E[log M]) = 0.75 for raw 3x+1 in the scanner (E[log M] = -0.2877) | yes, implicitly (`m_law_theory_geometric`) |
| `summary_lagrange_series.pdf` | 2-adic extension: shift map measure-preserving and ergodic on Z_2 | Proved (reference): Terras 1976; Lagarias 1985 | no |
| `summary_lagrange_series.pdf` | Motif-registry power series, nested radicals / Lagrange inversion for x - t x^n = 1 | Theory (derived, not yet in code) | no: gap G5 |
| `repunitverse.md` | Tetration slice, circle lift, Goldbach notes, screening ladder | Exploratory (Dictionary.md calls it so); the screening ladder is implemented in `representation_screener.py` | partly |

## 5. Theory in docs/ not yet reflected in code

plan.md lists six steps against the five PDFs. None of the functions named there exists yet (`grep` for `autocorr_K`, `estimate_mixing_rate`, `block_shuffle_K`, `critical_q_star`, `inverse_branches`, `verify_lemma7`, `threshold_stability_scan`, `residue_count_vector`, `newton_prefactor` in `*.py` returns nothing).

| Gap | Doc | Missing code | Concrete next step |
|---|---|---|---|
| G1 | `lemma_B_bounded.pdf` Def. 4, Lemma 1 | `autocorr_K`, `estimate_mixing_rate`; `lambda_est` column | plan.md step 1. Add the two functions and one test on an iid Geom(1/2) stream (autocorrelation within 3/sqrt(n) of 0 at all lags). Note for the design: autocorrelation decay is a necessary sign of phi-mixing, not a measurement of the phi coefficient |
| G2 | `generalized collatz.pdf` Lemma 5 | `critical_q_star(a, i)`, `q_star` field in `MLawTheory` | plan.md step 3. Ten-line function plus tests: (3, 2) -> 0.5, (6, 2) -> 0.8, (1.5, 2) -> None |
| G3 | `generalized collatz.pdf` Lemmas 6-7 | `inverse_branches`, `verify_lemma7` | plan.md step 4. Pure integer code, no simulation; acceptance check is all-pass on the first 10 000 odd integers |
| G4 | README item 3; `generalized collatz.pdf` (intermittency) | `threshold_stability_scan`, `plot_threshold_stability`, 1M samples for 5x+1 | plan.md step 5. The numbers this step asks for now exist in `checks/verify_kappa_output.md` section 4 (9 thresholds, iid control, 4M-sample control). Before raising n_samples to 1M, decide the restart rule (open question O2): with the present rule a longer run spends a larger share inside a cycle once captured |
| G5 | `summary_lagrange_series.pdf` sections 2-3 | nothing in code; no plan.md step refers to this doc | Decide whether it belongs to this repo's scope; if yes, add a plan step (e.g. numerical check of the series solution of x - t x^n = 1 against a root finder) |
| G6 | `modular_pyramid.pdf` Defs 2.1-2.2, Props 3.1-3.2; `piecewise_endomorphisms.pdf` section 3 | `residue_count_vector`, `newton_prefactor`, `plot_simplex_position`, an m = 3 grid case | plan.md step 6. First slice: `newton_prefactor` alone with the Corollary 3.1 test (m = 2 gives 3^k1 / 2^k), in a new `modular_pyramid.py` |
| G7 | `generalized collatz.pdf`, "Implementation" section | `inverse_bowen.py`, `cocyclic_phase_checker.py` | Not in plan.md. Either add a step or note in the doc that these modules are planned |
| G8 | README "Best next step" 2 | `block_shuffle_K` in the dependence test | plan.md step 2. `representation_screener.py` already has `block_shuffle_bits`; the same partition-and-permute logic applies to K |

## 6. Proposals and open questions for the owner (nothing applied)

- **P1 (results.md conclusion 5, open question 2).** The 12% figure is confirmed. Suggested addition: "In the seed-2026 run, 25.38% of the post-burn K samples come from the cycle {13, 33, 83}; on the cycle-free steps kappa*_emp = 2.7564 (-0.26%). The Hill fit is a separate gap that an iid Geom(1/2) control reproduces at the 2%-10% thresholds."
- **P2 (results.md conclusion 3).** "Hill plateau is flat at 1.00 with only 0.5% error" could name the column: kappa*_emp = 0.9947 (-0.53%); the Hill curve of that case runs 1.1394 -> 0.9827 and pareto_alpha is 1.0078.
- **P3 (naming).** `kappa_star_emp` is a root computed from the K sample; `Hill@0.02` and `pareto_alpha` are tail fits of Delta. `plots/kappa_crosscheck.png` compares theory with the former. One sentence in results.md would keep the two apart for a reader.
- **O1 (critical case).** results.md expects log-corrections at E[M] = 1. In Goldie's formulation the tail statement P(Delta > x) ~ C x^-kappa covers kappa = 1 as well, and the iid r=6 control here gives Hill within +0.78% to +3.03% of 1 at 5% and 2%. Which statement do the expected log-corrections refer to (tail, partial sums, or the dependent-K case)? A reference in the docs would settle the label for Q3.
- **O2 (restart rule).** Should `simulate_rboi` restart an orbit that enters a cycle not containing 1? It changes the 5x+1 rows (kappa*_emp 2.4342 -> 2.7583 for seed 2026) and nothing else in the grid (no cycle entries were seen for 3x+1 or 7x+1 in 4 seeds each). This is a behaviour change, so it was not made here; `checks/verify_kappa.py` carries it as a labelled variant only.

## 7. Not verified in this pass

- The PNG plots were regenerated but not compared with the tracked images, and not inspected visually.
- The dependence test was reproduced through the scanner only (same code, same seeds), not through independent code.
- Gamma-fit columns (`gamma_shape`, scale, log-likelihoods) were reproduced by the rerun but not recomputed independently.
- `representation_screener.py`: two subcommands were run (`pslq`, `reparam`); `cobham`, `nulls`, `walnut` were not, and none of its outputs was checked against theory. No file in the repo records its results.
- The proofs in `docs/*.pdf` were read, not re-derived line by line, except Lemma 5 (algebra, i = 2) and Lemmas 3-4. The Hua-Song-Tudose reference in `lemma_B_bounded.pdf` was not looked up.
- No run longer than the scanner's default sample sizes, except the 4M-sample iid control.
- Windows / PowerShell (the README's original rerun command) was not tried; runs were on Linux.
