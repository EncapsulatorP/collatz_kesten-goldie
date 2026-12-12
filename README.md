# RBOI Collatz Generalization Cross-Check

Status as of 2026-05-02.

This repo scans several RBOI/Collatz-type cases through the affine recursions

$$
\Delta_{n+1} = M_n \Delta_n + Q_n
$$

and compares the observed behavior against the Kesten-style regime picture:

- pinned: no genuine Pareto mechanism
- boundary/critical: onset behavior near $E[M] \approx 1$
- intermittent: genuine heavy-tail mechanism with $E[\log M] < 0$ and $P(M > 1) > 0$
- explosive: no stationary regime

## Current conclusion

The current numerical evidence supports the regime split.

- Canonical Collatz in SSI gauge behaves like a pinned/light-tail case, not a genuine Pareto tail. The Hill curve drifts strongly as the threshold changes.
- Canonical Collatz in raw gauge sits near the critical line with empirical $\kappa^*$ close to 1, but with visible finite-sample instability in the tail fit.
- A direct dependence-control test for canonical Collatz raw gauge does not yet show the dramatic separation one would want: both the shuffled-$K$ replay and the i.i.d. empirical-$K$ replay remain on a similar finite-horizon scale as the true-order path.
- 7x+1 in SSI gauge is the cleanest positive check of the Kesten picture: the empirical tail exponent is almost exactly on top of theory.
- 5x+1 in SSI gauge is intermittent/heavy-tail in the expected direction, but the empirical exponent is still materially below the geometric-law prediction.
- The explosive synthetic boundary remains a useful cautionary note: it produces a dramatic survival plot even though the regime is non-stationary.

## What the new plots show

- [plots/hill_curves.png](plots/hill_curves.png)
  Stable Hill plateaus appear for genuine heavy-tail cases; strong drift flags fake Pareto behavior.
- [plots/kappa_crosscheck.png](plots/kappa_crosscheck.png)
  Theory vs empirical $\kappa^*$ is very tight for 7x+1 SSI and the synthetic $r=6$ critical test, looser for 5x+1 SSI.
- [plots/regime_summary.png](plots/regime_summary.png)
  A compact phase map using theory $E[M]$ on the x-axis and empirical $E[\log M]$ on the y-axis. The vertical line at $E[M]=1$ and horizontal line at $E[\log M]=0$ separate the cases in the expected way.
- [plots/k_law_crosscheck.png](plots/k_law_crosscheck.png)
  The empirical $K$ distributions are all close to the geometric reference law $\mathrm{Geom}(1/2)$. The total-variation gaps are small: about 0.017 for the two canonical Collatz cases and about 0.003 for the others.
- [plots/dependence_collatz_raw_shuffle.png](plots/dependence_collatz_raw_shuffle.png)
  True-order raw-gauge Collatz is compared against two dependence controls that preserve the empirical marginal $K$ law: a permutation of the observed $K$ sequence and i.i.d. resampling from the empirical $K$ multiset. On the current horizon, neither control shows a clean rapid blow-up relative to the true path.
- [plots/survival_explosive_boundary.png](plots/survival_explosive_boundary.png)
  Keep this as a warning example. A visually dramatic log-log survival curve does not by itself certify a valid stationary Pareto regime.

## Main read of the evidence

The direct $K$-law comparison is important. Right now it suggests that the main qualitative regime picture is not being driven by a gross failure of the geometric $K$ marginal. Even the real RBOI cases remain fairly close to the geometric reference. That means the remaining mismatch for 5x+1 SSI is more likely due to one of these:

- finite-sample tail estimation error
- slow approach to the asymptotic tail regime
- dependence structure in the $K_n$ sequence, rather than the one-step marginal alone
- sensitivity to the additive driver or burn-in settings

The new dependence-control test sharpens one point: preserving only the empirical marginal $K$ law is not enough, by itself, to produce an obvious finite-horizon divergence in the canonical raw-gauge 3x+1 experiment. That does not rule out a genuine dependence effect, but it does rule out the strongest easy version of the claim on this setup.

## Files

- [rboi_kesten_scanner.py](rboi_kesten_scanner.py): main scanner and plot generator
- [scan_results.csv](scan_results.csv): compact table of current cases
- [scan_results.txt](scan_results.txt): full formatted output
- [plots](plots): generated figures

## How to rerun

From this directory:

```powershell
python .\rboi_kesten_scanner.py
```

The script refreshes the text/CSV outputs and regenerates the plots.

## Best next step tomorrow

If the goal is to test the generalization more sharply, the next step should be to check dependence, not just marginals.

Suggested order:

1. Add autocorrelation or transition diagnostics for the observed $K_n$ sequence in the real RBOI cases.
2. Extend the dependence test to longer horizons and block-preserving null models, since simple shuffle and i.i.d. empirical-$K$ controls do not yet separate from the true-order path.
3. Re-estimate tails with larger samples or threshold-stability diagnostics for 5x+1 SSI.
4. Test whether changing the additive driver $Q_n$ changes only pre-asymptotic shape or also distorts the inferred tail exponent.

## License

Code is released under the [MIT License](LICENSE). Research notes, proofs and
figures are released under [CC BY 4.0](LICENSE-CONTENT.md).

<img src="https://raw.githubusercontent.com/EncapsulatorP/EncapsulatorP.github.io/main/assets/onionline.svg" width="420" alt="Onionline: a wireframe torus turns into an onion and then into a Klein bottle. Free the onions from the torus.">

<sub>The “onionline” mark is decorative project artwork and does not modify or restrict either licence.</sub>
