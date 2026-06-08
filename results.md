# Scan Results: Key Conclusions and Next Steps

Generated from `scan_results.txt` / `scan_results.csv` — run date 2026-06-08.

---

## Numerical results by case

| Case | Theory E[M] | Emp. E[log M] | kappa*_theory | kappa*_emp | Regime |
|---|---|---|---|---|---|
| Canonical 3x+1, SSI gauge | 0.500 | −0.979 | — | — | pinned (fake Pareto) |
| Canonical 3x+1, raw gauge | 1.000 | −0.285 | 1.000 | 1.028 | critical |
| SSI r=6 synthetic | 1.000 | −0.285 | 1.000 | 0.995 | critical |
| 5x+1, SSI gauge | 0.833 | −0.528 | 2.764 | 2.434 | intermittent |
| 7x+1, SSI gauge | 1.167 | −0.134 | 0.343 | 0.345 | intermittent |
| boundary: M_max=1 (r=4 SSI) | 0.667 | −0.690 | — | — | boundary |
| explosive boundary (r=8 SSI) | 1.333 | +0.003 | — | — | explosive |
| 5x+1, raw gauge | 1.667 | +0.165 | — | — | explosive |

---

## Key conclusions

**1. The regime picture holds across all 8 cases.**
Every case falls in the correct quadrant of the (theory E[M], empirical E[log M]) plane. The vertical line at E[M]=1 and horizontal line at E[log M]=0 separate the regimes cleanly, as predicted by the affine residual theory.

**2. Canonical 3x+1 SSI is firmly pinned — not a Pareto tail.**
E[M]=0.50, E[log M]=−0.98. The Hill curve drifts from kappa≈9.4 at k=0.1% to kappa≈4.2 at k=10%, a strong fake-Pareto signature. There is no Kesten mechanism here.

**3. Canonical 3x+1 raw gauge sits exactly on the critical line.**
Theory kappa*=1.00, empirical 1.03 (3% above). The Hill curve is noisy (range 0.84–1.39), consistent with log-corrections expected at E[M]=1. The SSI r=6 synthetic case at the same coordinates serves as an iid-K control: its Hill plateau is flat at 1.00 with only 0.5% error, confirming the solver is correct and the noise in the real-orbit case is finite-sample and/or dependence-driven.

**4. 7x+1 SSI is the strongest Kesten confirmation.**
kappa*_theory=0.343 vs kappa*_emp=0.345 — 0.5% relative error. The Hill curve is stable from k=2% to k=10%. This is the cleanest empirical validation of the Kesten-Goldie tail exponent in the scanner.

**5. 5x+1 SSI is intermittent but the kappa* estimate is 12% below theory.**
kappa*_theory=2.764, kappa*_emp=2.434. The Hill curve drifts from 2.46 to 2.06 as the threshold rises, suggesting the asymptotic Pareto regime has not been reached. The mismatch is unresolved: it could be finite-sample bias, slow tail convergence, or dependence structure in K_n.

**6. The dependence test is inconclusive at the current horizon.**
On a 240k-step path for 3x+1 raw gauge, shuffling K or resampling iid from the empirical K marginal does not produce dramatically different behavior from the true-order path (shuffled-K median p99 is 89% of true, iid-K is 86%). This rules out the simplest marginal-only claim but leaves dependence via block structure unmeasured.

---

## Open questions

| Question | Evidence state |
|---|---|
| Does K_n satisfy exponential φ-mixing (Lemma B prerequisite)? | Unmeasured |
| Is the 5x+1 SSI kappa* gap finite-sample bias or genuine model mismatch? | Unresolved |
| Does the critical regime produce the predicted log-corrections? | Not tested |
| Does block structure in K_n separate from the true path? | Not tested (only full shuffle tried) |
| Do the inverse-branch constraints (Lemma 7) hold empirically for 3x+1? | Not verified |

---

## Critical next steps

Ordered by priority from [plan.md](plan.md):

### Step 1 — Autocorrelation and φ-mixing diagnostics *(Priority 1, low effort)*

Add `autocorr_K` and `estimate_mixing_rate` to `scan_rboi`. Report the estimated decay rate λ in `scan_results.csv`.

**Connects to:** Lemma B (subgaussian bound) requires exponential φ-mixing with rate λ < 1. Currently this condition is assumed, not verified. For 7x+1 SSI, λ should be well below 1 and stable across seeds. For 3x+1 raw gauge, measuring λ will clarify whether dependence can account for the noisy Hill curve.

### Step 3 — Exact critical q* per gauge *(Priority 2, low effort)*

Implement `critical_q_star(a, i) = (a − i) / (a − 1)` from Lemma 5 and add `q_star` to `MLawTheory`. Update `classify_regime` to use it instead of the heuristic `abs(E[M]−1) < tol`.

**Connects to:** For 3x+1 raw gauge, q*=0.5 exactly matches the geometric default, so the case should self-classify as critical with zero tolerance. For SSI gauges, q* is negative (always pinned), resolving the classifier inconsistency.

### Step 5 — Threshold-stability scan for 5x+1 SSI *(Priority 3, low effort)*

Fit `pareto_alpha` at quantile thresholds 0.90–0.99. A flat curve means the estimate is stable; a drifting curve means the tail regime has not been reached. Increase n_samples for this case from 400k to 1M.

**Connects to:** Directly diagnoses whether the 12% kappa* gap is a threshold-selection artefact or something deeper. This is the fastest way to settle that open question.

### Step 2 — Block-preserving null model *(Priority 4, medium effort)*

Add `block_shuffle_K(K, block_size, rng)` to the dependence experiment. Plot as a third control band alongside full-shuffle and iid-K.

**Connects to:** If block-shuffle separates from the true-order path more cleanly than full-shuffle, it confirms that local run structure (autocorrelation within blocks) carries the dependence signal — addressing the Step 1 mixing question from the empirical side.

### Step 4 — Inverse branch enumeration *(Priority 5, low–medium effort)*

Add `inverse_branches(r, b, i, m)` and `verify_lemma7()`. Run once in `main()` and print pass/fail.

**Connects to:** Verifies the combinatorial structure of the classical 3x+1 map independently of the stochastic model. Multiples of 3 should have empty inverse-branch lists (Lemma 7 claim), checkable on the first 10k odd integers.

### Step 6 — Modular pyramid diagnostics *(Priority 6, high effort)*

Add residue-count vector, Newton prefactor, and simplex scatter plot. Extend `default_grid` with a mod-3 synthetic case.

**Connects to:** Generalizes the entire framework beyond binary collapse. The Newton prefactor for classical m=2 Collatz should reduce to 3^{k_1}/2^k (Corollary 3.1), providing a consistency check before generalizing.

---

## Summary map

| Conclusion | Open question it raises | Closed by |
|---|---|---|
| 3x+1 raw = critical, Hill noisy | K_n φ-mixing not measured | Step 1 |
| Classifier uses heuristic E[M]~1 | Replace with exact q* | Step 3 |
| 5x+1 SSI kappa* 12% below theory | Finite-sample or structure? | Step 5 |
| Dependence test inconclusive | Block structure effect? | Step 2 |
| No inverse-branch verification | Tree structure correct? | Step 4 |
| Scanner hardcoded to binary collapse | Can it generalize? | Step 6 |
