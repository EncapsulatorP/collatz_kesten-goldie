<div align="center">

[![Regime map of the eight scanned cases: theory E[M] against empirical E[log M], with the lines E[M] = 1 and E[log M] = 0 separating the regimes. Open the results.](plots/regime_summary.png)](results.md)

# collatz_kesten-goldie

**Kesten–Goldie regime scan for Collatz-like maps**

Take a map such as 3x+1, 5x+1 or 7x+1, record how many times each step halves, and feed those counts into a random "multiply, then add" recursion: this repo computes whether the result stays small, grows without bound, or settles into rare large bursts, and how heavy those bursts are.

**[Results](results.md)** · **[Status](STATUS.md)** · **[Quickstart](#quickstart)** · **[Plan](plan.md)** · **[Mirror page](https://encapsulatorp.github.io/repos/collatz_kesten-goldie/)** · **[EncapsulatorP site](https://encapsulatorp.github.io/#home)**

</div>

## What is being scanned

Each case is an (r, b) map on odd integers, m → (r·m + b) / 2^K with K = v₂(r·m + b), read through the affine recursion

$$
\Delta_{n+1} = M_n \Delta_n + Q_n
$$

with multiplier M = a · 2^−K (raw gauge: a = r; SSI gauge: a = r/2) and additive driver Q ~ Exp(1). Kesten–Goldie theory says what the stationary Δ looks like when the multipliers are independent draws: if E[log M] < 0 and M can exceed 1, the tail is a power law x^−κ\*, and κ\* is the positive solution of E[M^κ] = 1. The scan computes κ\* exactly for the iid reference law K ~ Geom(1/2) and uses it as the prediction; it then measures the same quantities on real integer orbits, whose K values are not independent, to test how far the prediction carries, and labels each case with a regime. Carrying the theorem over to integer orbits is an open modelling step ([STATUS.md](STATUS.md)). Internal names are mapped to standard ones in [docs/Dictionary.md](docs/Dictionary.md).

## Best results

| # | Result | In one line | Status | Open it |
| ---: | --- | --- | --- | --- |
| 1 | **Exact tail exponents** | For K ~ Geom(1/2), E[M^κ] = 1 reads a^κ = 2^(κ+1) − 1; the roots are κ\* = 1.0000 (3x+1 raw, r=6 SSI), 2.7635 (5x+1 SSI), 0.3429 (7x+1 SSI), and four cases have no positive root | Exact · 16 of 16 comparisons with the csv and results.md confirmed | [Check output](checks/verify_kappa_output.md) |
| 2 | **Canonical 3x+1 in SSI gauge is pinned** | M ≤ 0.75 at every step, so E[M^κ] < 1 for all κ > 0; the Hill estimate slides from 9.38 to 3.29 as the threshold fraction goes 0.001 → 0.2 while the ratio Hill / threshold stays within 0.94–1.13, the signature of a light, exponential-type tail | Exact (no root) · Empirical (Hill drift 0.550 / 0.558 / 0.619 over 3 seeds) | [Hill curves](plots/hill_curves.png) |
| 3 | **Canonical 3x+1 in raw gauge sits on the critical line** | E[M] = 1.000 and κ\* = 1.000 exactly; the orbit K sample gives 1.028 (+2.84%), Hill range 0.84–1.39 | Exact (E[M] = 1) · Empirical | [Survival plot](plots/survival_canonical_collatz_raw_gauge.png) |
| 4 | **7x+1 in SSI gauge lands on the predicted exponent** | Theory 0.3429, orbit K sample 0.3447 (+0.50%), Hill fit at 2% 0.3413 (−0.49%); three further seeds give −0.14%, −0.53%, −1.14% | Confirmed numerically | [Exponent cross-check](plots/kappa_crosscheck.png) |
| 5 | **The iid control at κ\* = 1 behaves as predicted** | SSI r=6 synthetic: K-sample root 0.9947 (−0.53%), tail fit 1.0078 (+0.78%) | Confirmed numerically | [Survival plot](plots/survival_ssi_r_6_kappa_1_exactly.png) |
| 6 | **All eight cases fall in the expected quadrant** | The lines E[M] = 1 and E[log M] = 0 separate pinned, boundary, critical, intermittent and explosive cases | Empirical | [Regime map](plots/regime_summary.png) |
| 7 | **The observed K law is close to Geom(1/2)** | Total-variation gap 0.0172 for the two canonical 3x+1 cases and 0.0025–0.0031 for the others | Empirical | [K-law plot](plots/k_law_crosscheck.png) |
| 8 | **5x+1 in SSI gauge is intermittent** | Theory κ\* = 2.7635; the orbit K sample gives 2.4342 (−11.92%). Observation: in that run the orbit enters the cycle {13, 33, 83} at step 308645 of 400000 and stays there (25.38% of the post-burn steps); on the steps before entry the K sample gives 2.7564 (−0.26%) | Empirical · observation recorded, restart rule open | [Status §3](STATUS.md#3-what-the-check-adds-on-5x1-ssi) |
| 9 | **Dependence controls for 3x+1 raw** | On a 240k-step path, shuffled-K reaches a median p99 at 89% of the true-order path and iid-K at 86% | Empirical · block structure open | [Dependence plot](plots/dependence_collatz_raw_shuffle.png) |

<sub>The order is editorial: exact statements first, then numerically confirmed ones, then empirical observations. Rows 1, 2, 4, 5 and 8 were recomputed by code that does not import the scanner (`checks/verify_kappa.py`). Every statement concerns the affine recursion and the scanned cases.</sub>

## The four regimes in one picture

[![Exact curves of log E[M^kappa] for five cases: 5x+1 SSI returns to zero at kappa* = 2.7635, 3x+1 raw at 1.0000, 7x+1 SSI at 0.3429; 3x+1 SSI stays below zero and 5x+1 raw stays above. Open the check output.](assets/readme/regime_curves.svg)](checks/verify_kappa_output.md)

| Regime | Condition | What the tail does | Example in this repo |
| --- | --- | --- | --- |
| **Pinned** | M < 1 at every step (M_max < 1) | Light, Gamma-class tail; a Hill estimate keeps sliding with the threshold | 3x+1, SSI gauge: M_max = 0.75, E[M] = 0.500 |
| **Boundary / critical** | Onset near E[M] ≈ 1. Boundary: M_max = 1 exactly. Critical: E[M] = 1 | Boundary: burst onset with a light tail. Critical: κ\* = 1, with log-corrections expected | Boundary: r=4 SSI (E[M] = 0.667). Critical: 3x+1 raw and r=6 SSI (E[M] = 1.000) |
| **Intermittent** | E[log M] < 0 and P(M > 1) > 0 | Genuine heavy tail, P(Δ > x) ~ C · x^−κ\*; long calm stretches with rare large bursts | 5x+1 SSI (κ\* = 2.7635), 7x+1 SSI (κ\* = 0.3429) |
| **Explosive** | E[log M] ≥ 0 | No stationary regime; Δ grows without bound | r=8 SSI (E[log M] = 0.0000), 5x+1 raw (E[log M] = 0.2231) |

The figure is generated from the closed form by [assets/readme/make_regime_curves.py](assets/readme/make_regime_curves.py); its three roots are asserted against `scan_results.csv` before the file is written.

## Try it yourself

<details>
<summary><b>Try 1 · Find κ* by hand</b>: why is the exponent of 3x+1 in raw gauge exactly 1?</summary>

For K ~ Geom(1/2), P(K = k) = 2^−k, so

E[M^κ] = Σ 2^−k · (a · 2^−k)^κ = a^κ / (2^(κ+1) − 1).

Put a = 3 and κ = 1: 3 / (2² − 1) = 3 / 3 = 1. So κ\* = 1, and at the same time E[M] = 1: the critical line.

Put a = 1.5 (3x+1 in SSI gauge) and κ = 1: 1.5 / 3 = 0.5, which is the E[M] = 0.500 of the results table. Since M ≤ 0.75 at every step, the ratio stays below 1 for every κ > 0: pinned.

For a = 2.5 (5x+1 in SSI gauge) the root is not a round number; one line finds it:

```bash
python -c "import sys; sys.path.insert(0, 'checks'); import verify_kappa as v; print(v.kappa_geometric(2.5))"
```

**Result (exact):** 2.7635296203, the value the scanner prints as 2.7635.
</details>

<details>
<summary><b>Try 2 · Follow the 5x+1 cycle</b>: start at 13 and apply m → (5m + 1) / 2^K three times</summary>

- 5 · 13 + 1 = 66 = 2 · 33, so K = 1 and m = 33
- 5 · 33 + 1 = 166 = 2 · 83, so K = 1 and m = 83
- 5 · 83 + 1 = 416 = 32 · 13, so K = 5 and m = 13 again

The K pattern is 1, 1, 5, so P(K = 1) = 2/3 = 0.6667 inside the cycle, against 0.5 for Geom(1/2).

**Observation (empirical):** in the seed-2026 run of the scanner, the orbit reaches this cycle at step 308645 of 400000. The restart rule of `simulate_rboi` acts on m = 1 or on values above 400 bits, so the remaining 91355 steps stay inside the cycle: 25.38% of the 360000 post-burn steps. With those steps the K sample gives κ = 2.4342; on the steps before entry it gives 2.7564, within 0.26% of the exact 2.7635. Whether the scanner should restart on cycle entry is an open question for the owner ([STATUS.md §6](STATUS.md#6-proposals-and-open-questions-for-the-owner-nothing-applied)).
</details>

<details>
<summary><b>Try 3 · Reproduce a row in one command</b>: the 7x+1 SSI line of the results table</summary>

```bash
python -c "import rboi_kesten_scanner as s; print(s.format_result(s.scan_rboi(7, 1, gauge='ssi', mode='rboi', n_samples=400_000)))"
```

The first lines read

```text
  theory:  E[M]=1.1667  E[logM]=-0.1335  M_max=1.7500  P(M>1)=0.5000  kappa*=0.3429
  empir.:  E[M]=1.1661  E[logM]=-0.1341  M_max=1.7500  P(M>1)=0.4994  kappa*=0.3447  (n_K=360000)
```

0.3447 against 0.3429 is +0.50%. To check all eight cases against both `scan_results.csv` and `results.md` at once:

```bash
python checks/verify_kappa.py     # summary line: "Exact kappa*: 16 of 16 comparisons confirmed."
```

The script exits with status 1 and lists the entries when a stated value is not confirmed.
</details>

## Next steps

| Path | Why it matters | Next decisive step | Status |
| --- | --- | --- | --- |
| [Mixing of K_n](plan.md#step-1--autocorrelation-and-φ-mixing-diagnostics-for-k_n) | Lemma B in `docs/lemma_B_bounded.pdf` assumes exponential φ-mixing of the valuation process; the scan has not measured it yet | Add `autocorr_K` and `estimate_mixing_rate`, report λ in `scan_results.csv`; first test on an iid Geom(1/2) stream | Theory, not yet in code |
| [Exact critical q\*](plan.md#step-3--critical-surface-q-per-normalization-gauge) | Lemma 5 gives q\* = (a − i) / (a − 1); it replaces the E[M] ≈ 1 tolerance in the classifier | Add `critical_q_star(a, i)` with tests (3, 2) → 0.5 and (6, 2) → 0.8 | Theory, not yet in code |
| [Inverse branches](plan.md#step-4--inverse-branch-enumeration) | Lemma 7: for 3x+1, multiples of 3 have no odd predecessor; an independent combinatorial check of the map | Add `inverse_branches` and `verify_lemma7`; acceptance on the first 10 000 odd integers | Theory, not yet in code |
| [Block-preserving null](plan.md#step-2--block-preserving-null-model-for-the-dependence-test) | Shuffle and iid controls stay close to the true-order path (89% and 86%); block shuffles keep local run structure | Add `block_shuffle_K` as a third control band and extend the horizon | Open |
| [Threshold stability for 5x+1](plan.md#step-5--threshold-stability-scan-for-5x1-ssi) | Separates threshold choice from sample size in the 5x+1 SSI tail fit | Nine-threshold tables and an iid control now exist in `checks/verify_kappa_output.md` §4; move them into the scanner once the restart rule is decided | Empirical in `checks/` · scanner part open |
| [Restart rule on cycles](STATUS.md#6-proposals-and-open-questions-for-the-owner-nothing-applied) | The 5x+1 K sample contains the cycle {13, 33, 83}; restarting on cycle entry gives 2.7583 in place of 2.4342 | Owner decision, then one change in `simulate_rboi` with a test | Open question for the owner |
| Additive driver Q_n | Shows whether changing Q_n alters pre-asymptotic shape alone or also the inferred tail exponent | Rerun the grid with a second driver law and compare Hill curves | Open |
| [Modular pyramid](plan.md#step-6--residue-count-vector-and-modular-pyramid-diagnostics) | Extends the scan from collapse base 2 to any modulus m ≥ 2 | Start with `newton_prefactor` and the m = 2 check 3^k1 / 2^k in a new `modular_pyramid.py` | Theory, not yet in code |
| [Critical-case reference](STATUS.md#6-proposals-and-open-questions-for-the-owner-nothing-applied) | results.md expects log-corrections at E[M] = 1; a reference would fix the label of that row | Add the reference to the docs | Open |

All gaps between `docs/` and the code, G1 to G8, are listed with their next step in [STATUS.md §5](STATUS.md#5-theory-in-docs-not-yet-reflected-in-code).

## Quickstart

Run on Linux with Python 3.11.18 and the pinned versions in [requirements.txt](requirements.txt); the same numbers come out on Python 3.13.18 with numpy 2.5.3 / scipy 1.18.1. Commands are run from the repository root.

```bash
python -m venv .venv && source .venv/bin/activate      # Windows: .venv\Scripts\activate
python -m pip install -r requirements.txt

python -m pytest -q                    # about 15 s -> "28 passed"
python checks/verify_kappa.py          # about 15 s -> prints the report, rewrites checks/verify_kappa_output.md
python rboi_kesten_scanner.py          # 21-23 s    -> prints the scan, rewrites scan_results.csv, scan_results.txt, plots/*.png
```

On Windows PowerShell the scanner command is `python .\rboi_kesten_scanner.py`. The script refreshes the text/CSV outputs and regenerates the plots.

<details>
<summary><b>Expected output, seeds and reruns</b></summary>

First case of the scanner (the full text is [scan_results.txt](scan_results.txt)):

```text
### canonical Collatz, SSI gauge
RBOI scan: r=3, b=1, gauge=ssi, mode=rboi
-----------------------------------------
  theory:  E[M]=0.5000  E[logM]=-0.9808  M_max=0.7500  P(M>1)=0.0000  kappa*=none
  empir.:  E[M]=0.4975  E[logM]=-0.9785  M_max=0.7500  P(M>1)=0.0000  kappa*=none  (n_K=270000)
  ...
  REGIME: pinned (Hill drift signals fake_pareto)
```

A rerun on 2026-12-04 produced `scan_results.csv` and `scan_results.txt` byte-identical to the tracked copies (`git diff --stat scan_results.csv scan_results.txt` is empty after the run). The PNG files in `plots/` are redrawn and can differ at byte level between matplotlib versions.

**Seeds.** The scanner takes no command-line arguments. Every simulation function has a `seed` keyword that defaults to `2026` (`simulate_rboi`, `simulate_synthetic`, `scan_rboi`, `run_case_simulation`, `run_collatz_dependence_experiment`; the dependence test derives its other seeds as `seed+1`, `seed+100+i`, `seed+500+i`), and `main()` uses the defaults, so a plain run is deterministic. To use another seed, call the functions directly:

```bash
python -c "import rboi_kesten_scanner as s; print(s.format_result(s.scan_rboi(7, 1, gauge='ssi', mode='rboi', n_samples=400_000, seed=7)))"
```

`checks/verify_kappa.py` replays seed 2026 and takes `--extra-seeds` for further runs (default `2027 2028 2029`); `--quick` runs it at one tenth of the sample size without writing the output file. `representation_screener.py` has `--seed` on its `reparam` and `nulls` subcommands (default `20260608`); try `python representation_screener.py pslq --target "pi/4"`.
</details>

## Repo map

| File | What it is for |
| --- | --- |
| [rboi_kesten_scanner.py](rboi_kesten_scanner.py) | Main scanner and plot generator: theory M-law, κ\* solver, orbit and synthetic simulation, Hill and Gamma/Pareto fits, regime label, dependence test |
| [scan_results.csv](scan_results.csv) | Compact table of the current cases |
| [scan_results.txt](scan_results.txt) | Full formatted output of the scan |
| [plots/](plots) | Generated figures (regime map, Hill curves, exponent cross-check, K-law, dependence test, one survival curve per case) |
| [results.md](results.md) | Key conclusions, open questions and next steps drawn from the scan |
| [plan.md](plan.md) | Enhancement plan: six steps that bring the theory in `docs/` into the scanner |
| [STATUS.md](STATUS.md) | Each claim with its status label, the theory-to-code gaps, proposals, and the list of items not yet verified |
| [checks/verify_kappa.py](checks/verify_kappa.py) | Independent recomputation of exponents, K-sample roots and tail fits; output in [checks/verify_kappa_output.md](checks/verify_kappa_output.md) |
| [tests/](tests) | Fast pytest suite: solver against closed-form cases, scanner smoke tests, stated-value checks |
| [representation_screener.py](representation_screener.py) | Screens for representation-defined claims: Cobham-style base change, digit relabeling, shuffle nulls, Walnut handoff, PSLQ with precision budgeting |
| [docs/](docs) | [Dictionary.md](docs/Dictionary.md) (naming), five theory PDFs (generalized Syracuse maps, Lemma B, modular pyramid, piecewise endomorphisms, Lagrange series summary), [repunitverse.md](docs/repunitverse.md) |
| [assets/readme/](assets/readme) | The regime-curve figure of this page and its generator script |
| [requirements.txt](requirements.txt), [.github/workflows/ci.yml](.github/workflows/ci.yml) | Pinned dependencies; CI running the tests on push and pull request to `dev`, `qa`, `main` |

## What the plots show

| Plot | Reading |
| --- | --- |
| [hill_curves.png](plots/hill_curves.png) | Stable Hill plateaus appear for genuine heavy-tail cases; strong drift flags a light tail that a single threshold could read as Pareto |
| [kappa_crosscheck.png](plots/kappa_crosscheck.png) | Theory vs empirical κ\* is very tight for 7x+1 SSI and the synthetic r=6 critical test, looser for 5x+1 SSI |
| [regime_summary.png](plots/regime_summary.png) | A compact phase map using theory E[M] on the x-axis and empirical E[log M] on the y-axis. The vertical line at E[M] = 1 and the horizontal line at E[log M] = 0 separate the cases in the expected way |
| [k_law_crosscheck.png](plots/k_law_crosscheck.png) | The empirical K distributions are all close to the geometric reference law Geom(1/2). The total-variation gaps are small: about 0.017 for the two canonical Collatz cases and about 0.003 for the others |
| [dependence_collatz_raw_shuffle.png](plots/dependence_collatz_raw_shuffle.png) | True-order raw-gauge Collatz compared against two dependence controls that preserve the empirical marginal K law: a permutation of the observed K sequence and i.i.d. resampling from the empirical K multiset. On the current horizon both controls stay on the scale of the true path, with no clean rapid blow-up relative to it |
| [survival_explosive_boundary.png](plots/survival_explosive_boundary.png) | Kept as a caution example: a visually dramatic log-log survival curve by itself is not a certificate of a valid stationary Pareto regime |

<details>
<summary><b>Reading of the evidence</b>: the conclusions and next steps of the 2026-05-02 README, kept in full</summary>

Original title: *RBOI Collatz Generalization Cross-Check*. Status as of 2026-05-02. This repo scans several RBOI/Collatz-type cases through the affine recursions Δ_{n+1} = M_n Δ_n + Q_n and compares the observed behavior against the Kesten-style regime picture:

- pinned: no genuine Pareto mechanism
- boundary/critical: onset behavior near E[M] ≈ 1
- intermittent: genuine heavy-tail mechanism with E[log M] < 0 and P(M > 1) > 0
- explosive: no stationary regime

**Current conclusion.** The current numerical evidence supports the regime split.

- Canonical Collatz in SSI gauge behaves like a pinned/light-tail case rather than a genuine Pareto tail. The Hill curve drifts strongly as the threshold changes.
- Canonical Collatz in raw gauge sits near the critical line with empirical κ\* close to 1, with visible finite-sample instability in the tail fit.
- A direct dependence-control test for canonical Collatz raw gauge shows the shuffled-K replay and the i.i.d. empirical-K replay both remaining on a similar finite-horizon scale as the true-order path; the dramatic separation one would want is a target for the next tests.
- 7x+1 in SSI gauge is the cleanest positive check of the Kesten picture: the empirical tail exponent is almost exactly on top of theory.
- 5x+1 in SSI gauge is intermittent/heavy-tail in the expected direction, and the empirical exponent is still materially below the geometric-law prediction.
- The explosive synthetic boundary remains a useful cautionary note: it produces a dramatic survival plot even though the regime is non-stationary.

**Main read of the evidence.** The direct K-law comparison is important. It suggests that the main qualitative regime picture holds with a K marginal that stays fairly close to the geometric reference, also in the real RBOI cases; a gross departure of the K marginal from the geometric law is not what drives it. That means the remaining mismatch for 5x+1 SSI is more likely due to one of these:

- finite-sample tail estimation error
- slow approach to the asymptotic tail regime
- dependence structure in the K_n sequence, rather than the one-step marginal alone
- sensitivity to the additive driver or burn-in settings

The dependence-control test sharpens one point: preserving the empirical marginal K law is, by itself, not enough to produce an obvious finite-horizon divergence in the canonical raw-gauge 3x+1 experiment. A genuine dependence effect remains possible; the strongest easy version of the claim is ruled out on this setup.

Later observation (2026-12-04, [STATUS.md §3](STATUS.md#3-what-the-check-adds-on-5x1-ssi)): the 5x+1 K sample of the seed-2026 run contains the cycle {13, 33, 83} for 25.38% of its steps, and an iid Geom(1/2) control shows a Hill estimate 11.96% below κ\* at threshold fraction 0.02 and 0.24% below at 0.001.

**Best next step.** If the goal is to test the generalization more sharply, the next step should be to check dependence as well as marginals. Suggested order:

1. Add autocorrelation or transition diagnostics for the observed K_n sequence in the real RBOI cases.
2. Extend the dependence test to longer horizons and block-preserving null models, since simple shuffle and i.i.d. empirical-K controls do not yet separate from the true-order path.
3. Re-estimate tails with larger samples or threshold-stability diagnostics for 5x+1 SSI.
4. Test whether changing the additive driver Q_n changes pre-asymptotic shape alone or also distorts the inferred tail exponent.

The previous README is archived verbatim as [docs/README-before-2026-12-04.md](docs/README-before-2026-12-04.md).
</details>

## How it connects

This repo is the stochastic affine-recursion thread of the EncapsulatorP Collatz work: the [research atlas entry "Kesten regimes"](https://encapsulatorp.github.io/#atlas?entry=kesten-regimes) places it next to the other Collatz and dynamical-systems repositories, and the site has a [mirror page](https://encapsulatorp.github.io/repos/collatz_kesten-goldie/) for this repo. The organisation overview is at [github.com/EncapsulatorP](https://github.com/EncapsulatorP).

## How to read the labels

- **Exact** · follows from a closed form or a one-line argument, recomputed here
- **Confirmed numerically** · an independent computation reproduces the stated number
- **Empirical** · produced by a script in this repo, with the output file named
- **Theory, not yet in code** · derived in `docs/`, waiting for its function and test
- **Open** · stated as open, or waiting for a decision or a computation

---

**Still open:** whether K_n is exponentially φ-mixing; whether block structure in K_n separates from the true-order path; the log-corrections expected in the critical regime; the empirical check of the inverse-branch constraints of Lemma 7; and the restart rule for orbits that enter a cycle. Details in [results.md](results.md#open-questions) and [STATUS.md](STATUS.md).

[Previous README (2026-12-04 archive)](docs/README-before-2026-12-04.md) · [Status](STATUS.md) · [Results](results.md) · [Plan](plan.md)
