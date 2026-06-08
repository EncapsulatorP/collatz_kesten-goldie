# Dictionary: internal naming → standard naming

Covers all taxonomy and symbols used across `rboi_kesten_scanner.py`,
`representation_screener.py`, `results.md`, `plan.md`, and `repunitverse.md`.

---

## 1. Core map and parameters

| Internal term | Standard name | Meaning |
|---|---|---|
| **RBOI** | (r,b)-affine Collatz map | 4-tuple (r, b, o, i) parameterizing the map m → (r·m + b) / 2^{K}. r = multiplier, b = addend, o = orbit restriction (odd/even), i = collapse base (always 2 here). |
| **r** | multiplier | The integer coefficient in the affine map. Collatz canonical: r=3. |
| **b** | addend/offset | The constant added before collapsing. Collatz canonical: b=1. |
| **o** | orbit parity constraint | Restricts iteration to odd (or even) integers. Internal shorthand; standard name is "parity condition." |
| **i** | collapse base | The base used for the 2-adic collapse step; always i=2 in current code. Standard name: collapse modulus. |
| **K_n** | 2-adic valuation / syllable length | v_2(r·m_n + b): the largest power of 2 dividing the numerator after one map step. Also called the stopping time or syllable length in the Terras-Lagarias literature. |
| **v_2(n)** | 2-adic valuation | Standard number theory: the exponent of 2 in the prime factorization of n. |
| **orbit** | trajectory / orbit | Sequence of iterates m_0, m_1, m_2, … under the RBOI map. Standard dynamical systems name. |

---

## 2. Affine residual recursion

| Internal term | Standard name | Meaning |
|---|---|---|
| **affine residual recursion** | stochastic recurrence equation (SRE) / random affine equation | Δ_{n+1} = M_n·Δ_n + Q_n. Standard name in probability: Kesten recursion or SRE. Sometimes written X_{n+1} = A_n·X_n + B_n in the literature. |
| **Δ (Delta)** | residual / displacement / solution process | The tracked quantity in the SRE. In the Collatz context it measures deviation from the fixed point; in general it is the stationary solution of the affine recursion. |
| **M_n** | random multiplier / multiplicative coefficient | The random contraction/expansion factor at step n. In this project it is a function of K_n and the gauge. |
| **Q_n** | additive driver / innovation / noise | The i.i.d. additive perturbation at each step. Taken as Exp(1) throughout. Standard names: additive noise, innovation, forcing term. |
| **M-law** | distribution of the multiplier | The probability distribution of M_n (derived from K_n and the gauge factor). Internal shorthand; standard name is "distribution of the random coefficient." |

---

## 3. Gauge conventions

| Internal term | Standard name | Meaning |
|---|---|---|
| **gauge** | normalization / scaling convention | Choice of how to scale M_n. Determines E[M] and hence which Kesten regime the system falls in. Two options: raw and SSI. |
| **raw gauge** | standard normalization | M_n = r · 2^{-K_n}. Uses the multiplier r directly. For r=3 (Collatz), E[M]=1 (critical). |
| **SSI gauge** | half-step normalization | M_n = (r/2) · 2^{-K_n}. Divides the gauge factor by 2 relative to raw. For r=3, gives E[M]=0.5 (pinned). SSI = internal acronym; the extra factor of 1/2 accounts for the "baseline" halving step. |
| **gauge factor a** | scaling constant | a = r (raw) or a = r/2 (SSI). Appears in the formula M = a · 2^{-K}. |

---

## 4. Regime taxonomy

These are the five regimes used to classify the behavior of the affine residual recursion.
The phase map lives in (theory E[M], empirical E[log M]) space — see [plots/regime_summary.png](../plots/regime_summary.png).

| Internal term | Standard name | Condition | Behavior |
|---|---|---|---|
| **pinned** | contractive regime / trivial stationary regime | M < 1 almost surely (M_max ≤ 1) | Δ decays to a light-tailed (Gamma-class) stationary distribution. No Pareto mechanism. |
| **intermittent** | Kesten regime / genuine heavy-tail regime | E[log M] < 0 and P(M > 1) > 0 | Δ has a genuine Pareto stationary tail with exponent κ*. Standard literature name: Kesten-Goldie regime. |
| **critical** | critical Kesten case / E[M]=1 boundary | E[M] ≈ 1 (within tolerance) | On the boundary of the Kesten regime. Tail expected to have log-corrections rather than clean Pareto. |
| **explosive** | unstable / non-stationary regime | E[log M] ≥ 0 | No stationary distribution exists. Δ diverges. |
| **boundary (burst onset)** | degenerate critical / onset regime | M_max = 1 exactly | The Pareto mechanism is absent (M never exceeds 1), but the system is at the edge of contraction. Standard name: onset of intermittency. |
| **fake Pareto** | Hill plot instability / spurious heavy tail | Hill curve drifts strongly with threshold | The empirical tail looks Pareto at one threshold but the estimate is not stable. Standard terminology: Hill horror plot or non-robust Hill estimate. |

---

## 5. Tail diagnostics

| Internal term | Standard name | Meaning |
|---|---|---|
| **kappa* (κ\*)** | Kesten-Goldie exponent / tail index / Pareto exponent | The unique positive root of E[M^κ] = 1. Standard names: Kesten exponent, tail index, power-law exponent, Pareto exponent. In heavy-tail statistics often written α or ξ^{-1}. |
| **Hill curve** | Hill plot / Hill estimator | Estimates κ* as 1/mean(log(top-k sample / k-th order statistic)) across a range of threshold fractions k. Standard tool in extreme value theory (Hill 1975). |
| **Hill@0.02** | Hill estimate at k-fraction 2% | κ* estimated using the top 2% of the sample. |
| **Pareto tail** | regularly varying tail / power-law tail | P(Δ > x) ~ C · x^{-κ*} for large x. Standard statistical name: Pareto tail or regularly varying distribution. |
| **Gamma-class** | exponential-type / light tail / Gamma-distributed stationary distribution | The stationary distribution of Δ in the pinned regime. Tail decays faster than any power law. |
| **pareto_alpha_tail** | POT (peaks-over-threshold) tail index estimate | The Hill/MLE estimate of κ* using observations above a high quantile threshold. Standard name: GPD tail index estimate or POT estimate. |
| **gamma_shape / gamma_scale** | Gamma distribution parameters | Shape k and scale θ from fitting Δ ~ Gamma(k, θ). Standard statistics names. |

---

## 6. Distributional theory and mixing

| Internal term | Standard name | Meaning |
|---|---|---|
| **K-law** | distribution of the valuation process | The probability distribution of K_n = v_2(r·m + b). Theoretical reference: Geom(1/2) (geometric with p=1/2). |
| **syllable law** | Terras-Lagarias K-distribution | The geometric distribution Geom(1/2) on {1, 2, 3, …} describing the empirical K_n distribution for the canonical Collatz map. Named after Terras (1976) and Lagarias (1985). |
| **q (geometric parameter)** | success probability of geometric distribution | P(K=1) = 1−q, so q = probability of at least one more halving step. Default q=0.5 is the canonical Collatz syllable law. |
| **q* (critical q)** | critical geometric parameter | The value of q at which E[M]=1 exactly. From Lemma 5: q* = (a − i)/(a − 1). For raw 3x+1: q*=0.5. For SSI 3x+1: q* < 0 (always pinned). |
| **E[M]** | first moment of the multiplier | Mean of M_n. Determines which side of the phase boundary the system is on. |
| **E[log M]** | log-moment / Lyapunov exponent of multiplier | Mean of log(M_n). Negative ↔ contraction on average; non-negative ↔ explosive. Standard name: (top) Lyapunov exponent of the multiplicative part. |
| **M_max** | maximum multiplier | Maximum possible value of M_n = a · 2^{-1} (at K=1). Determines whether P(M>1) > 0. |
| **P(M>1)** | expansion probability | Probability that one step amplifies Δ. Non-zero is necessary for a genuine Kesten mechanism. |
| **phi-mixing (φ-mixing)** | uniform mixing / φ-mixing | A standard ergodic-theory mixing condition. The process K_n is φ-mixing with rate λ if its dependence decays exponentially in lag. Required by Lemma B (subgaussian bound). Standard notation in probability: φ-mixing or uniform mixing. |
| **mixing rate λ** | exponential mixing rate | Slope of log|autocorr(K_n, lag)| vs lag. λ < 1 supports the φ-mixing hypothesis. |
| **TV (total variation)** | total variation distance | Standard measure of distance between two probability distributions: TV(P,Q) = sup_A |P(A)−Q(A)|. Used to compare empirical K-law to Geom(1/2). |

---

## 7. Modular pyramid framework

(From `docs/modular_pyramid.pdf` and `docs/piecewise_endomorphisms.pdf`.)

| Internal term | Standard name | Meaning |
|---|---|---|
| **modular pyramid** | residue-class stratification / modular tree | A combinatorial framework for RBOI maps with arbitrary collapse base m ≥ 2. Organizes orbits by their residue-count vector. |
| **collapse base m** | modulus / iteration base | The integer base used for the valuation step (currently always m=2 in the scanner). |
| **residue-count vector k = (k_0,…,k_{m-1})** | type vector / residue histogram | Counts how many times each residue class 0,1,…,m−1 appears along an orbit. Plays the role of a combinatorial invariant. Standard name in combinatorics on words: Parikh vector / type. |
| **Pascal layer** | multinomial coefficient layer | The layer in the modular pyramid indexed by multinomial coefficients; counts orbits with a given residue-count vector. Analogous to Pascal's triangle rows. |
| **Newton layer** | value-growth factor layer | The layer encoding the multiplicative value-growth factor for each orbit type. Named for the Newton-style product structure. |
| **Newton prefactor** | multiplicative growth factor | ∏_r (a_r / m^{c_r})^{k_r} — the product over residue classes of per-step growth factors raised to their frequency. From Proposition 3.2. Standard name: orbit expansion factor. |
| **simplex position** | 2-simplex projection | For m=3, the residue-count vector (k_0, k_1, k_2) / N lies on the standard 2-simplex (triangle). Orbits biased toward k_1 (remainder 1) expand; those near the k_0 vertex contract. Standard name: barycentric coordinate projection. |
| **piecewise endomorphism** | piecewise linear map / Gauss-type map | The RBOI map viewed as a piecewise linear self-map on residue classes. See `docs/piecewise_endomorphisms.pdf`. Standard name: piecewise affine map or piecewise expanding map. |

---

## 8. Repunitverse / tetration sidebar

(From `docs/repunitverse.md`. Exploratory framework, partially internal nomenclature.)

| Internal term | Standard name | Meaning |
|---|---|---|
| **repunit / repunitverse** | repunit (standard) / repunit-parameterized fractal (internal) | Repunit: a number consisting entirely of 1s in a given base (e.g., 111, 1111). "Repunitverse" is an internal name for the exploratory space of fractal/dynamical structures seeded by repunit-like constants. |
| **1.11 fractal / residual tetration slice** | power-tower fractal / tetration fractal (standard) | The fractal generated by z_{n+1} = c^{z_n}, z_0 = 1 with c scanned in ℂ. "1.11 fractal" is an informal internal name for the slice at c = 1.11m + r. Standard name: tetration fractal or power-tower fractal. |
| **replica level m / tower stress index** | bifurcation parameter | The index m in c_m(r) = 1.11m + r that moves the base through the real tower convergence interval. Standard dynamical systems name: bifurcation parameter or control parameter. |
| **residual displacement r** | perturbation parameter | The complex perturbation r in c = 1.11m + r. Standard name: perturbation or offset parameter. |
| **B(m,r) break detector** | fixed-point stability criterion / local multiplier | B = log|y · log(c)| where y is the tower fixed point. B < 0 means stable, B = 0 means boundary, B > 0 means unstable. Standard name: log absolute multiplier or fixed-point stability index. |
| **circle lift** | semiconjugacy / conjugate coordinate | The coordinate change x = sin²(πθ) that conjugates the r=4 logistic map to θ ↦ 2θ (mod 1) on the unit circle. Standard name: semiconjugacy to the doubling map, or Chebyshev conjugacy. |
| **projective density space** | measure class / density modulo normalization | A space in which probability densities are identified up to positive scalar multiples. Standard names: projective measure space, Radon-Nikodym class, or conformal measure class. |
| **invariant-weighted residual w(x)** | ergodic-reweighted residual | w(x) = r(x)·ρ(x) where ρ is the invariant density. Standard name: density-weighted residual or ergodic average with weight ρ. |

---

## 9. Representation theory sidebar

(From `representation_screener.py` and `repunitverse.md §Minimal screening ladder`.)

| Internal term | Standard name | Meaning |
|---|---|---|
| **Cobham screen** | Cobham's theorem base-change test | Heuristic check derived from Cobham's theorem (1969): a sequence is automatic in two multiplicatively independent bases only if it is eventually periodic. Tests whether a predicate's indicator sequence has similar structure across bases. Not a theorem prover — a heuristic. |
| **Walnut handoff** | DFAO/automatic sequence decision procedure | Walnut is a tool by Mousavi that decides first-order properties of automatic sequences (sequences computable by a DFAO). "Handoff" means generating a Walnut-formatted query for exact decidability. Standard name: Walnut (the tool name is standard). |
| **reparametrization screen** | digit-relabeling invariance test | Checks whether a predicate's truth values change when the base alphabet is relabeled. If they do, the predicate is representation-defined (depends on the digit encoding, not the number's value). Standard name: relabeling test or digit-permutation invariance test. |
| **surrogate / shuffle nulls** | permutation test / randomization null | Compares the observed score against scores from randomly permuted or block-shuffled versions of the indicator sequence. Standard statistical name: permutation test or Monte Carlo null distribution. |
| **block shuffle** | block permutation / circular block bootstrap | Permutes non-overlapping blocks of the sequence rather than individual elements, preserving within-block structure. Standard name: block permutation or block bootstrap. |
| **PSLQ** | PSLQ algorithm | Integer relation algorithm by Ferguson and Bailey (1992). Finds integer coefficients c_i such that ∑ c_i · x_i ≈ 0 for given constants x_i. Standard name: PSLQ (the algorithm name is standard). Used here for constant recognition only; requires precision budgeting and stability checks across budget levels. |
| **representation-defined predicate** | base-dependent / representation-dependent property | A predicate whose truth value depends on the digit encoding of its argument in a specific base, not on the abstract integer value. Contrasted with number-theoretic predicates (primality, divisibility) which are base-independent. |
| **repunit predicate** | repunit indicator | The indicator of whether n is a repunit in a given base: n = (b^k − 1)/(b − 1) for some k. Standard name: repunit indicator or uniform-digit predicate. |

---

## 10. Document map

| File | Content summary | Standard field |
|---|---|---|
| `docs/lemma_B_bounded.pdf` | Subgaussian concentration bound for φ-mixing K_n | Probability theory / mixing |
| `docs/generalized collatz.pdf` | Generalizes RBOI map; proves critical q* (Lemma 5), inverse branches (Lemmas 6–7) | Number theory / dynamical systems |
| `docs/modular_pyramid.pdf` | Residue-count vector, Pascal/Newton layers, simplex orbit geometry | Combinatorics / algebraic dynamics |
| `docs/piecewise_endomorphisms.pdf` | RBOI map as piecewise linear self-map on residue classes (§3) | Ergodic theory / piecewise dynamics |
| `docs/summary_lagrange_series.pdf` | Lagrange series / inversion formula context (likely Lambert W / generating functions) | Complex analysis / combinatorics |
| `docs/repunitverse.md` | Exploratory: tetration fractal, logistic map circle lift, Goldbach, representation screening | Dynamical systems / number theory (exploratory) |
