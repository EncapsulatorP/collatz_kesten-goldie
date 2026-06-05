# Enhancement Plan: rboi_kesten_scanner.py

Derived from cross-reading `docs/` against the current scanner (2026-06-05).

---

## Background

The scanner implements the affine residual recursion

```
Delta_{n+1} = M_n * Delta_n + Q_n
```

for RBOI/Collatz-type systems and classifies cases into the Kesten regime picture
(pinned / boundary / critical / intermittent / explosive).

The five docs in `docs/` introduce theory and structures not yet reflected in the code.
Each step below closes one of those gaps.

---

## Step 1 — Autocorrelation and φ-mixing diagnostics for K_n

**Source:** `docs/lemma_B_bounded.pdf` Definition 4, Lemma 1

**Gap:** The subgaussian bound (Lemma B) requires the valuation process `K_n` to be
exponentially φ-mixing with rate λ < 1. The scanner never measures or reports this.

**Changes to `rboi_kesten_scanner.py`:**

- Add `autocorr_K(K: np.ndarray, max_lag: int) -> np.ndarray`
  Returns the lag-k sample autocorrelation of the K sequence for k = 1 … max_lag.

- Add `estimate_mixing_rate(autocorr: np.ndarray) -> float`
  Fits a log-linear decay to the autocorrelation envelope and returns the estimated
  rate λ (slope of log|autocorr| vs lag). A value < 1 supports the exponential mixing
  hypothesis of Definition 4.

- Wire both into `scan_rboi`: call after the simulation, store results in `ScanResult`,
  print in `format_result`, and add a `lambda_est` column to `scan_results.csv`.

**Acceptance check:** For 7x+1 SSI (cleanest Kesten case) the estimated λ should be
noticeably below 1 and stable across seeds.

---

## Step 2 — Block-preserving null model for the dependence test

**Source:** README "Best next step" item 2; `docs/generalized collatz.pdf`

**Gap:** `run_collatz_dependence_experiment` only uses full random shuffle and i.i.d.
resampling. These controls do not preserve local run structure. The README explicitly
asks for block-preserving null models.

**Changes to `rboi_kesten_scanner.py`:**

- Add `block_shuffle_K(K: np.ndarray, block_size: int, rng) -> np.ndarray`
  Partitions K into non-overlapping blocks of length `block_size`, permutes the blocks
  randomly, and concatenates. Preserves within-block autocorrelation while destroying
  long-range order.

- Add `n_block_shuffles: int = 8` and `block_size: int = 500` parameters to
  `run_collatz_dependence_experiment`.

- Compute and store `block_shuffled_tracks` alongside `shuffled_tracks` and
  `iid_tracks` in `DependenceExperiment`.

- Extend `format_dependence_experiment` and `plot_dependence_experiment` to include
  the block-shuffle band as a third control series.

**Acceptance check:** If block-shuffle tracks separate from true-order tracks more
cleanly than random-shuffle tracks do, it confirms that local run structure carries
the dependence signal.

---

## Step 3 — Critical surface q* per normalization gauge

**Source:** `docs/generalized collatz.pdf` Lemma 5

**Gap:** `classify_regime` uses a flat `abs(E[M] - 1) < crit_tol` heuristic. Lemma 5
derives the exact critical value of the geometric parameter q as a function of the
gauge factor `a` and collapse base `i`:

```
q* = (a - i) / (a - 1)
```

Raw classical (a=3, i=2) gives q*=1/2. SSI classical (a=3/2, i=2) gives q*<0,
meaning the SSI gauge is always pinned — consistent with scan results.

**Changes to `rboi_kesten_scanner.py`:**

- Add `critical_q_star(a: float, i: float) -> Optional[float]`
  Returns q* = (a - i) / (a - 1) when a > 1 and 0 < q* < 1, else None.

- Add `q_star` field to `MLawTheory` dataclass.

- Populate it in `m_law_theory_geometric` and print in `format_result`.

- Update `classify_regime`: replace the raw `E[M] ~ 1` check with a comparison of
  the simulation's empirical q against q* when q* is not None.

**Acceptance check:** For raw 3x+1, q* = 0.5 should match the geometric default and
the case should still classify as critical.

---

## Step 4 — Inverse branch enumeration

**Source:** `docs/generalized collatz.pdf` Lemmas 6 and 7

**Gap:** No inverse-branch analysis exists. The docs prove that preimages of
`T_{r,b,o,i}` form an affine IFS with a known arithmetic structure (Lemma 6) and
that for classical parameters multiples of 3 have no odd predecessors (Lemma 7).

**Changes to `rboi_kesten_scanner.py`:**

- Add `inverse_branches(r: int, b: int, i: int, m: int, max_k: int = 20) -> list[int]`
  Enumerates admissible branch indices k >= 1 where i^k * m - b is divisible by r
  and gcd((i^k * m - b) // r, i) == 1. Returns the list of preimage values.

- Add `verify_lemma7() -> dict`
  Checks a sample of odd integers m modulo 3:
  - m ≡ 0 (mod 3): expects empty inverse branch list (leaf).
  - m ≡ 1 (mod 3): expects only even branch indices.
  - m ≡ 2 (mod 3): expects only odd branch indices.
  Returns a pass/fail dict.

- Call `verify_lemma7` once in `main()` and print the result.

**Acceptance check:** `verify_lemma7` should return all-pass for the first 10 000 odd
integers.

---

## Step 5 — Threshold-stability scan for 5x+1 SSI

**Source:** README item 3; `docs/generalized collatz.pdf` (intermittency section)

**Gap:** The 5x+1 SSI empirical kappa* sits materially below theory. It is not yet
clear whether this is finite-sample bias, slow approach to the asymptotic tail, or
genuine model mismatch.

**Changes to `rboi_kesten_scanner.py`:**

- Add `threshold_stability_scan(samples: np.ndarray,
    quantiles: Sequence[float] = (0.90, 0.92, 0.94, 0.96, 0.97, 0.98, 0.99)
  ) -> list[tuple[float, float]]`
  Calls `fit_gamma_pareto` at each tail quantile threshold and returns
  (quantile, pareto_alpha) pairs.

- Add a dedicated plot `plot_threshold_stability` that draws pareto_alpha vs
  tail-quantile for the 5x+1 SSI case. A flat curve means the estimate is stable; a
  drifting curve means the sample is too small or the tail is not yet Pareto.

- Increase the default `n_samples` for the (5, 1, "ssi", "rboi") grid entry from
  400 000 to 1 000 000.

**Acceptance check:** The stability curve should show clearly whether the mismatch
persists as the threshold rises or collapses to the theoretical value.

---

## Step 6 — Residue-count vector and modular pyramid diagnostics

**Source:** `docs/modular_pyramid.pdf` Definitions 2.1–2.2, Propositions 3.1–3.2;
`docs/piecewise_endomorphisms.pdf` §3

**Gap:** The scanner is hardcoded to the binary collapse base i=2. The modular pyramid
framework covers arbitrary modulus m >= 2. The residue-count vector k = (k_0,...,k_{m-1})
is the load-bearing combinatorial invariant (Pascal layer = multinomial coefficients,
Newton layer = value-growth factor).

**Changes to `rboi_kesten_scanner.py`:**

- Add `residue_count_vector(orbit: list[int], m: int) -> np.ndarray`
  Returns the histogram of residues r = x mod m over the orbit.

- Add `newton_prefactor(k: np.ndarray, a_r: np.ndarray,
                         m: int, c_r: np.ndarray) -> float`
  Computes the multiplicative value-growth factor from Proposition 3.2 eq. (6):
  `prod_r (a_r / m^{c_r})^{k_r}`.

- Add `plot_simplex_position(orbits: list, m: int, output_path: Path)`
  For m=3, projects each orbit's residue-count vector onto the 2-simplex and plots
  a scatter of orbit positions. Orbits drifting toward the k_1-dominated face
  correspond to the expansion regime; those near the k_0 vertex are contracting.

- Extend `default_grid` with at least one m=3 synthetic case to exercise the new code.

**Acceptance check:** For classical m=2 Collatz, the Newton prefactor reduces to
3^{k_1} / 2^k (Corollary 3.1 of `modular_pyramid.pdf`), which matches the existing
M_max formula in `m_law_theory_geometric`.

---

## Implementation order

| Priority | Step | Effort | Answers |
|---|---|---|---|
| 1 | Step 1 – autocorrelation / mixing | Low | README item 1; lemma_B_bounded §1 |
| 2 | Step 3 – critical q* per gauge | Low | generalized_collatz Lemma 5 |
| 3 | Step 4 – inverse branches | Low–Medium | generalized_collatz Lemmas 6–7 |
| 4 | Step 2 – block-preserving null | Medium | README item 2 |
| 5 | Step 5 – threshold stability 5x+1 | Low | README item 3 |
| 6 | Step 6 – modular pyramid | High | modular_pyramid + piecewise_endomorphisms |

Steps 1–5 all land inside the existing `rboi_kesten_scanner.py` with no new files.
Step 6 is the largest scope extension and may warrant a separate module
`modular_pyramid.py` once the core scanner enhancements are stable.

---

## Files affected

| File | Change |
|---|---|
| `rboi_kesten_scanner.py` | All steps 1–5; step 6 core functions |
| `modular_pyramid.py` (new, step 6 only) | Residue-count, Newton prefactor, simplex plot |
| `scan_results.csv` | New columns: `lambda_est`, `q_star`, `lemma7_pass` |
| `plots/` | New: `threshold_stability_5x1_ssi.png`, `dependence_block_shuffle.png`, `simplex_m3.png` |
