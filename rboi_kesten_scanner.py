"""
rboi_kesten_scanner.py
======================

Scanner for the affine residual recursion

    Delta_{n+1} = M_n * Delta_n + Q_n

induced by an RBOI (r, b, o, i) Collatz-type system

    m_{n+1} = (r * m_n + b) / 2^{K_n},    K_n = v_2(r m_n + b)

under a chosen gauge:

    raw gauge: M_n = r   * 2^{-K_n}
    ssi gauge: M_n = r/2 * 2^{-K_n}

Outputs theoretical M-law statistics, Kesten-Goldie tail exponent kappa*,
Monte Carlo stationary samples, Hill curve, Gamma-vs-Pareto fits, and a
regime label.

Two simulation modes:
  - 'synthetic': draw K_n iid from a chosen law (default: canonical Geom(1/2))
  - 'rboi'     : run real integer RBOI orbits and read K_n off them

Phase classification (per the affine residual regime principle):
  pinned         : M < 1 a.s.                              (Gamma-class light tail)
  intermittent   : E[log M] < 0 and P(M > 1) > 0           (genuine Kesten Pareto)
  critical       : E[M] = 1 within tol                     (boundary, log-corrections)
  explosive      : E[log M] >= 0                           (no stationarity)
  fake_pareto    : Hill diverges with rising threshold     (light tail mistaken for Pareto)
"""

from __future__ import annotations
import json
import math
from dataclasses import dataclass, asdict, field
from pathlib import Path
from typing import Optional, Callable, Sequence

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats
from scipy.optimize import brentq

# ----------------------------------------------------------------------------
# Theory: M-law and Kesten exponent
# ----------------------------------------------------------------------------

@dataclass
class MLawTheory:
    r: float
    gauge: str
    E_M: float
    E_logM: float
    M_max: float
    P_M_gt_1: float
    kappa_star: Optional[float]

def gauge_factor(gauge: str, r: float) -> float:
    if gauge == "raw":
        return r
    if gauge == "ssi":
        return r / 2.0
    raise ValueError(f"unknown gauge: {gauge}")

def m_law_theory_geometric(r: float, gauge: str = "ssi", q: float = 0.5) -> MLawTheory:
    """
    M = a * 2^{-K} with K ~ Geom(1-q) on {1, 2, ...} (so P(K=k) = (1-q)*q^{k-1}).
    Default q=0.5 is canonical (Terras-Lagarias) syllable law.
    """
    a = gauge_factor(gauge, r)
    p = 1.0 - q  # P(K=1) = p
    # E[2^{-K}] under K ~ Geom on {1,2,...}: sum_k p q^{k-1} 2^{-k} = p/(2 - q)
    E_2mK = p / (2.0 - q)
    E_M = a * E_2mK
    # E[log 2^{-K}] = -log(2) * E[K]; E[K] = 1/p
    E_logM = math.log(a) - math.log(2) / p
    M_max = a * 0.5  # at K=1
    # P(M > 1): solve a * 2^{-k} > 1 => k < log2(a). Sum over k in {1,...,floor}.
    if a <= 1:
        P_gt = 0.0
    else:
        kmax = int(math.floor(math.log2(a) - 1e-12))
        # P(K <= kmax) = sum_{k=1}^{kmax} p q^{k-1} = 1 - q^{kmax}
        P_gt = 1.0 - q ** kmax if kmax >= 1 else 0.0
    kappa_star = solve_kesten_kappa_geometric(a, q)
    return MLawTheory(r=r, gauge=gauge, E_M=E_M, E_logM=E_logM,
                      M_max=M_max, P_M_gt_1=P_gt, kappa_star=kappa_star)

def solve_kesten_kappa_geometric(a: float, q: float = 0.5) -> Optional[float]:
    """
    Solve E[M^kappa] = a^kappa * (1-q) / (2^kappa - q) = 1 for kappa > 0.
    Returns None if no positive root (pinned or explosive).
    """
    p = 1.0 - q
    M_max = a * 0.5  # M at K=1 under canonical 2^{-K}
    # Pinned: M_max <= 1 means E[M^kappa] strictly decreasing for kappa > 0.
    if M_max <= 1.0 + 1e-12:
        return None
    # Explosive: E[log M] = log(a) - log(2)/p >= 0 -> non-stationary.
    if math.log(a) - math.log(2) / p >= -1e-12:
        return None
    # Now we know a > 2 and log(a) < log(2)/p, so a positive root exists in (0, hi).
    def g(k: float) -> float:
        if k > 1000:
            return float("inf")
        denom = 2.0 ** k - q
        if denom <= 0:
            return float("inf")
        return k * math.log(a) + math.log(p) - math.log(denom)
    hi = 1.0
    while g(hi) < 0 and hi < 1000:
        hi *= 2.0
    if g(hi) < 0:
        return None
    try:
        return brentq(g, 1e-9, hi, xtol=1e-10)
    except ValueError:
        return None

# ----------------------------------------------------------------------------
# Empirical M-law (from real K samples)
# ----------------------------------------------------------------------------

def m_law_empirical(K_samples: np.ndarray, a: float) -> dict:
    M = a * 2.0 ** (-K_samples.astype(float))
    out = {
        "E_M": float(M.mean()),
        "E_logM": float(np.mean(np.log(M))),
        "M_max": float(M.max()),
        "P_M_gt_1": float(np.mean(M > 1.0)),
        "n_K": int(len(K_samples)),
    }
    # Empirical Kesten root: if no M_i > 1, the Laplace transform
    # E[M^k] is monotone decreasing -> no positive root.
    if out["M_max"] <= 1.0 + 1e-9 or out["E_logM"] >= 0.0:
        out["kappa_star_emp"] = None
        return out
    log_M = np.log(M)
    def g(k):
        # numerically stable: log E[M^k] = logsumexp(k*log_M) - log(N)
        max_term = k * log_M.max()
        return np.log(np.mean(np.exp(np.clip(k * log_M - max_term, -700, 700)))) + max_term
    # locate sign change
    if g(1e-6) >= 0:  # never true with E_logM < 0, but defensive
        out["kappa_star_emp"] = None
        return out
    lo, hi = 1e-6, 1.0
    g_hi = g(hi)
    iters = 0
    while g_hi < 0 and hi < 200:
        hi *= 2
        g_hi = g(hi)
        iters += 1
    if g_hi < 0:
        out["kappa_star_emp"] = None
        return out
    try:
        out["kappa_star_emp"] = float(brentq(g, lo, hi, xtol=1e-8, maxiter=200))
    except Exception:
        out["kappa_star_emp"] = None
    return out

# ----------------------------------------------------------------------------
# Simulation
# ----------------------------------------------------------------------------

def _draw_K_geom(rng: np.random.Generator, n: int, q: float = 0.5) -> np.ndarray:
    # Geom(1-q) on {1,2,...}
    p = 1.0 - q
    return rng.geometric(p, size=n)

def simulate_synthetic(
    r: float,
    gauge: str = "ssi",
    *,
    q: float = 0.5,
    driver: Callable[[np.random.Generator, int], np.ndarray] | None = None,
    n_chains: int = 3000,
    n_steps: int = 12000,
    burn: int = 2000,
    seed: int = 2026,
) -> dict:
    """Synthetic chains with K ~ Geom on {1,2,...}, default q=0.5."""
    rng = np.random.default_rng(seed)
    a = gauge_factor(gauge, r)
    if driver is None:
        driver = lambda rng, n: rng.exponential(1.0, n)
    Delta = np.zeros(n_chains)
    samples = []
    K_log = []
    for n in range(n_steps):
        K = _draw_K_geom(rng, n_chains, q=q)
        M = a * 2.0 ** (-K)
        Q = driver(rng, n_chains)
        Delta = M * Delta + Q
        if n >= burn:
            samples.append(Delta.copy())
            if n % 50 == 0:
                K_log.append(K.copy())
    return {
        "Delta": np.concatenate(samples),
        "K": np.concatenate(K_log) if K_log else np.array([], dtype=int),
        "a": a,
    }

def _v2(n: int) -> int:
    if n == 0:
        return 0
    return (n & -n).bit_length() - 1

def simulate_rboi(
    r: int,
    b: int,
    gauge: str = "ssi",
    *,
    n_samples: int = 300_000,
    burn_frac: float = 0.1,
    max_log2_m: int = 400,
    driver: Callable[[np.random.Generator, int], np.ndarray] | None = None,
    o: str = "odd",          # restrict iteration to odd m
    i: str = "v2",           # collapse rule (only v_2 supported here)
    seed: int = 2026,
) -> dict:
    """
    Real integer RBOI orbits. m starts random odd; on hitting m=1 or
    overflowing max_log2_m, restarts (Delta carries over since the
    multiplier just decays it -- stationarity is preserved under restarts).
    """
    if i != "v2":
        raise NotImplementedError("only i='v2' currently")
    rng = np.random.default_rng(seed)
    a = gauge_factor(gauge, r)
    if driver is None:
        driver = lambda rng, n: rng.exponential(1.0, n)
    K_arr = np.empty(n_samples, dtype=np.int32)
    D_arr = np.empty(n_samples, dtype=np.float64)

    def fresh():
        m0 = int(rng.integers(10**6, 10**8)) | 1
        return m0

    m = fresh()
    Delta = float(driver(rng, 1)[0])
    for idx in range(n_samples):
        v = r * m + b
        K = _v2(v)
        m = v >> K
        # gauge-correct multiplier
        M = a * (2.0 ** (-K))
        Q = float(driver(rng, 1)[0])
        Delta = M * Delta + Q
        K_arr[idx] = K
        D_arr[idx] = Delta
        if m == 1 or m.bit_length() > max_log2_m:
            m = fresh()
    burn = int(burn_frac * n_samples)
    return {"Delta": D_arr[burn:], "K": K_arr[burn:], "a": a}

# ----------------------------------------------------------------------------
# Tail diagnostics
# ----------------------------------------------------------------------------

def hill_curve(samples: np.ndarray, k_fracs: Sequence[float] = (0.001, 0.002, 0.005,
                                                                 0.01, 0.02, 0.05, 0.1)) -> list:
    x = np.abs(samples)
    x = x[(x > 0) & np.isfinite(x)]
    x = np.sort(x)[::-1]
    out = []
    n = len(x)
    for kf in k_fracs:
        k = max(int(kf * n), 50)
        if k >= n:
            out.append((float(kf), float("nan")))
            continue
        xi = float(np.mean(np.log(x[:k]) - np.log(x[k])))
        out.append((float(kf), 1.0 / xi if xi > 0 else float("nan")))
    return out

def is_fake_pareto(curve: list, drift_threshold: float = 0.4) -> bool:
    """
    If the Hill estimate drifts strongly with k_frac across the sensible
    mid range, the tail is not actually Pareto. Genuine Pareto produces
    a stable (k_frac-insensitive) Hill estimate.
    Drift > drift_threshold * median => fake.
    """
    mid = [v for kf, v in curve if 0.005 <= kf <= 0.1 and not math.isnan(v)]
    if len(mid) < 3:
        return False
    rng = max(mid) - min(mid)
    med = float(np.median(mid))
    return med > 0 and rng > drift_threshold * med

def _fit_gamma_mom(s: np.ndarray):
    """Method of moments fallback for Gamma when MLE fails or is unreliable."""
    m = float(np.mean(s)); v = float(np.var(s))
    if v <= 0 or m <= 0:
        return float("nan"), float("nan")
    shape = m * m / v
    scale = v / m
    return shape, scale

def fit_gamma_pareto(samples: np.ndarray, tail_quantile: float = 0.95) -> dict:
    s = samples[np.isfinite(samples)]
    s = s[s > 0]
    if len(s) < 200:
        return {"n": int(len(s)), "fit": "insufficient",
                "gamma_shape": float("nan"), "gamma_scale": float("nan"),
                "gamma_loglik": float("nan"), "pareto_alpha_tail": float("nan"),
                "pareto_loglik_tail": float("nan"),
                "tail_threshold_quantile": float(tail_quantile)}
    # Gamma fit: try MLE, fall back to method of moments if it explodes
    try:
        g_shape, _, g_scale = stats.gamma.fit(s, floc=0)
        if not (np.isfinite(g_shape) and np.isfinite(g_scale) and g_shape > 0 and g_scale > 0):
            raise RuntimeError("invalid gamma MLE")
        g_ll = float(np.sum(stats.gamma.logpdf(s, g_shape, loc=0, scale=g_scale)))
    except Exception:
        g_shape, g_scale = _fit_gamma_mom(s)
        if np.isfinite(g_shape) and np.isfinite(g_scale) and g_shape > 0 and g_scale > 0:
            g_ll = float(np.sum(stats.gamma.logpdf(s, g_shape, loc=0, scale=g_scale)))
        else:
            g_ll = float("nan")
    # Pareto excesses (peaks-over-threshold) MLE: alpha = 1 / mean(log(s/thr))
    # for s > thr. This is exactly the Hill estimator at the chosen quantile.
    thr = float(np.quantile(s, tail_quantile))
    tail = s[s > thr]
    if len(tail) < 100 or thr <= 0:
        p_alpha, p_ll = float("nan"), float("nan")
    else:
        log_excess = np.log(tail) - math.log(thr)
        xi = float(np.mean(log_excess))
        p_alpha = 1.0 / xi if xi > 0 else float("nan")
        # log-likelihood under Pareto(alpha, x_min=thr): f(x) = alpha thr^alpha / x^{alpha+1}
        if np.isfinite(p_alpha):
            p_ll = float(len(tail) * (math.log(p_alpha) + p_alpha * math.log(thr))
                         - (p_alpha + 1.0) * float(np.sum(np.log(tail))))
        else:
            p_ll = float("nan")
    return {
        "n": int(len(s)),
        "gamma_shape": float(g_shape) if np.isfinite(g_shape) else float("nan"),
        "gamma_scale": float(g_scale) if np.isfinite(g_scale) else float("nan"),
        "gamma_loglik": float(g_ll) if np.isfinite(g_ll) else float("nan"),
        "pareto_alpha_tail": float(p_alpha) if np.isfinite(p_alpha) else float("nan"),
        "pareto_loglik_tail": float(p_ll) if np.isfinite(p_ll) else float("nan"),
        "tail_threshold_quantile": float(tail_quantile),
        "tail_threshold": thr,
        "n_tail": int(len(tail)),
    }

# ----------------------------------------------------------------------------
# Regime classifier
# ----------------------------------------------------------------------------

def classify_regime(theory: MLawTheory, hill: list,
                    crit_tol: float = 0.03,
                    boundary_tol: float = 1e-4) -> str:
    """
    Order matters: explosive > boundary (M_max ~ 1) > pinned > critical (E[M] ~ 1) > intermittent.
    """
    if theory.E_logM >= -1e-6:
        return "explosive"
    # M_max <= 1 means no Pareto mechanism (single-step contraction always or boundary)
    if theory.M_max < 1.0 - boundary_tol:
        if is_fake_pareto(hill):
            return "pinned (Hill drift signals fake_pareto)"
        return "pinned"
    if abs(theory.M_max - 1.0) <= boundary_tol:
        return "boundary (burst onset, no Pareto tail)"
    # M_max > 1 from here on, so genuine Kesten mechanism
    if abs(theory.E_M - 1.0) < crit_tol:
        return "critical (E[M]~1, log-corrections expected)"
    return "intermittent"

# ----------------------------------------------------------------------------
# Top-level scan
# ----------------------------------------------------------------------------

@dataclass
class ScanResult:
    r: float
    b: int
    gauge: str
    mode: str
    theory: dict
    empirical_K: dict = field(default_factory=dict)
    hill: list = field(default_factory=list)
    gamma_pareto: dict = field(default_factory=dict)
    regime: str = ""
    notes: list = field(default_factory=list)

@dataclass
class DependenceExperiment:
    label: str
    r: int
    b: int
    gauge: str
    n_samples: int
    burn: int
    q_seed: int
    shuffle_seeds: list[int]
    true_metrics: dict
    shuffled_metrics: list[dict]
    iid_metrics: list[dict]
    checkpoints: np.ndarray
    true_track: np.ndarray
    shuffled_tracks: list[np.ndarray]
    iid_tracks: list[np.ndarray]

def scan_rboi(r: float, b: int = 1, gauge: str = "ssi",
              mode: str = "rboi",
              n_samples: int = 200_000,
              q: float = 0.5,
              seed: int = 2026) -> ScanResult:
    th = m_law_theory_geometric(r, gauge=gauge, q=q)
    sim = run_case_simulation(r, b, gauge, mode, n_samples=n_samples, q=q, seed=seed)
    samples = sim["Delta"]
    K = sim["K"]
    emp_K = m_law_empirical(K, sim["a"]) if len(K) > 0 else {}
    hc = hill_curve(samples)
    fits = fit_gamma_pareto(samples)
    reg = classify_regime(th, hc)
    notes = []
    if th.kappa_star is not None and not math.isnan(fits.get("pareto_alpha_tail", float("nan"))):
        delta = abs(fits["pareto_alpha_tail"] - th.kappa_star) / max(th.kappa_star, 1e-3)
        notes.append(f"Pareto tail alpha vs theory kappa*: rel.error = {delta:.3f}")
    return ScanResult(r=r, b=b, gauge=gauge, mode=mode,
                      theory=asdict(th),
                      empirical_K=emp_K,
                      hill=hc,
                      gamma_pareto=fits,
                      regime=reg,
                      notes=notes)

# ----------------------------------------------------------------------------
# Pretty print
# ----------------------------------------------------------------------------

def format_result(res: ScanResult) -> str:
    th = res.theory
    lines = []
    head = f"RBOI scan: r={res.r}, b={res.b}, gauge={res.gauge}, mode={res.mode}"
    lines.append(head)
    lines.append("-" * len(head))
    ks = th['kappa_star']
    ks_s = f"{ks:.4f}" if ks is not None else "none"
    lines.append(f"  theory:  E[M]={th['E_M']:.4f}  E[logM]={th['E_logM']:.4f}  "
                 f"M_max={th['M_max']:.4f}  P(M>1)={th['P_M_gt_1']:.4f}  kappa*={ks_s}")
    if res.empirical_K:
        e = res.empirical_K
        ks_e = e.get('kappa_star_emp')
        ks_e_s = f"{ks_e:.4f}" if ks_e is not None else "none"
        lines.append(f"  empir.:  E[M]={e['E_M']:.4f}  E[logM]={e['E_logM']:.4f}  "
                     f"M_max={e['M_max']:.4f}  P(M>1)={e['P_M_gt_1']:.4f}  kappa*={ks_e_s}  "
                     f"(n_K={e['n_K']})")
    lines.append("  Hill curve (k_frac, kappa):")
    for kf, v in res.hill:
        lines.append(f"     k_frac={kf:.4f}: {v:.4f}" if not math.isnan(v) else
                     f"     k_frac={kf:.4f}: nan")
    fits = res.gamma_pareto
    if fits.get("fit") != "insufficient":
        lines.append(f"  Gamma fit: shape={fits['gamma_shape']:.4f}, "
                     f"scale={fits['gamma_scale']:.4g}, ll={fits['gamma_loglik']:.1f}")
        if not math.isnan(fits.get("pareto_alpha_tail", float("nan"))):
            lines.append(f"  Pareto tail (top {(1-fits['tail_threshold_quantile'])*100:.0f}%): "
                         f"alpha={fits['pareto_alpha_tail']:.4f}, ll={fits['pareto_loglik_tail']:.1f}")
    lines.append(f"  REGIME: {res.regime}")
    for n in res.notes:
        lines.append(f"    note: {n}")
    return "\n".join(lines)

# ----------------------------------------------------------------------------
# CLI / main
# ----------------------------------------------------------------------------

def default_grid():
    return [
        # (r,    b, gauge,  mode,        n_samples, label)
        (3,      1, "ssi",  "rboi",      300_000, "canonical Collatz, SSI gauge"),
        (3,      1, "raw",  "rboi",      300_000, "canonical Collatz, raw gauge"),
        (5,      1, "ssi",  "rboi",      400_000, "5x+1, SSI gauge"),
        (5,      1, "raw",  "rboi",      400_000, "5x+1, raw gauge"),
        (6,      1, "ssi",  "synthetic", 600_000, "SSI r=6 (kappa*=1 exactly)"),
        (7,      1, "ssi",  "rboi",      400_000, "7x+1, SSI gauge"),
        (4,      1, "ssi",  "synthetic", 400_000, "boundary: M_max=1 (no Pareto)"),
        (8,      1, "ssi",  "synthetic", 200_000, "explosive boundary"),
    ]

def simulate_delta_from_k_sequence(K: np.ndarray, a: float, Q: np.ndarray) -> np.ndarray:
    Delta = np.empty(len(K), dtype=np.float64)
    value = 0.0
    for idx, kval in enumerate(K):
        value = a * (2.0 ** (-int(kval))) * value + float(Q[idx])
        Delta[idx] = value
    return Delta

def summarize_delta_path(path: np.ndarray, burn: int, explosive_quantile: float = 0.99) -> dict:
    tail = np.abs(path[burn:]) if burn < len(path) else np.abs(path)
    if len(tail) == 0:
        tail = np.abs(path)
    tail = tail[np.isfinite(tail)]
    if len(tail) == 0:
        return {
            "median": float("nan"),
            "p95": float("nan"),
            "p99": float("nan"),
            "max": float("nan"),
            "mean_log": float("nan"),
            "share_over_1e6": float("nan"),
        }
    safe_tail = np.maximum(tail, 1e-12)
    return {
        "median": float(np.median(tail)),
        "p95": float(np.quantile(tail, 0.95)),
        "p99": float(np.quantile(tail, explosive_quantile)),
        "max": float(np.max(tail)),
        "mean_log": float(np.mean(np.log(safe_tail))),
        "share_over_1e6": float(np.mean(tail > 1e6)),
    }

def run_collatz_dependence_experiment(
    *,
    n_samples: int = 240_000,
    burn_frac: float = 0.1,
    n_shuffles: int = 16,
    seed: int = 2026,
) -> DependenceExperiment:
    base = simulate_rboi(3, 1, gauge="raw", n_samples=n_samples, burn_frac=0.0, seed=seed)
    K = np.asarray(base["K"], dtype=np.int32)
    burn = int(burn_frac * len(K))
    a = gauge_factor("raw", 3)
    rng = np.random.default_rng(seed + 1)
    Q = rng.exponential(1.0, len(K))
    true_path = simulate_delta_from_k_sequence(K, a, Q)
    step = max(len(K) // 1200, 1)
    checkpoints = np.arange(burn, len(K), step, dtype=int)
    true_track = np.abs(true_path[checkpoints])
    shuffled = []
    shuffled_tracks = []
    iid_runs = []
    iid_tracks = []
    for offset in range(n_shuffles):
        shuffle_seed = seed + 100 + offset
        perm_rng = np.random.default_rng(shuffle_seed)
        shuffled_K = perm_rng.permutation(K)
        shuffled_path = simulate_delta_from_k_sequence(shuffled_K, a, Q)
        metrics = summarize_delta_path(shuffled_path, burn)
        metrics["seed"] = shuffle_seed
        shuffled.append(metrics)
        shuffled_tracks.append(np.abs(shuffled_path[checkpoints]))
        iid_seed = seed + 500 + offset
        iid_rng = np.random.default_rng(iid_seed)
        iid_K = iid_rng.choice(K, size=len(K), replace=True)
        iid_path = simulate_delta_from_k_sequence(iid_K, a, Q)
        iid_metric = summarize_delta_path(iid_path, burn)
        iid_metric["seed"] = iid_seed
        iid_runs.append(iid_metric)
        iid_tracks.append(np.abs(iid_path[checkpoints]))
    return DependenceExperiment(
        label="canonical Collatz, raw gauge dependence test",
        r=3,
        b=1,
        gauge="raw",
        n_samples=len(K),
        burn=burn,
        q_seed=seed + 1,
        shuffle_seeds=[item["seed"] for item in shuffled],
        true_metrics=summarize_delta_path(true_path, burn),
        shuffled_metrics=shuffled,
        iid_metrics=iid_runs,
        checkpoints=checkpoints,
        true_track=true_track,
        shuffled_tracks=shuffled_tracks,
        iid_tracks=iid_tracks,
    )

def format_dependence_experiment(exp: DependenceExperiment) -> str:
    true = exp.true_metrics
    shuffled_p99 = np.array([row["p99"] for row in exp.shuffled_metrics], dtype=float)
    shuffled_max = np.array([row["max"] for row in exp.shuffled_metrics], dtype=float)
    shuffled_share = np.array([row["share_over_1e6"] for row in exp.shuffled_metrics], dtype=float)
    iid_p99 = np.array([row["p99"] for row in exp.iid_metrics], dtype=float)
    iid_max = np.array([row["max"] for row in exp.iid_metrics], dtype=float)
    iid_share = np.array([row["share_over_1e6"] for row in exp.iid_metrics], dtype=float)
    lines = [
        f"Dependence test: {exp.label}",
        "-" * (17 + len(exp.label)),
        f"  true order: median={true['median']:.4g}  p99={true['p99']:.4g}  max={true['max']:.4g}  share(|Delta|>1e6)={true['share_over_1e6']:.4f}",
        f"  shuffled K: median p99={np.median(shuffled_p99):.4g}  median max={np.median(shuffled_max):.4g}  median share(|Delta|>1e6)={np.median(shuffled_share):.4f}",
        f"  iid empirical K: median p99={np.median(iid_p99):.4g}  median max={np.median(iid_max):.4g}  median share(|Delta|>1e6)={np.median(iid_share):.4f}",
        f"  shuffled K range: p99 in [{np.min(shuffled_p99):.4g}, {np.max(shuffled_p99):.4g}]  max in [{np.min(shuffled_max):.4g}, {np.max(shuffled_max):.4g}]",
        f"  iid K range: p99 in [{np.min(iid_p99):.4g}, {np.max(iid_p99):.4g}]  max in [{np.min(iid_max):.4g}, {np.max(iid_max):.4g}]",
    ]
    if np.isfinite(true["p99"]) and np.median(shuffled_p99) > 0:
        ratio = np.median(shuffled_p99) / max(true["p99"], 1e-12)
        lines.append(f"  ratio: shuffled median p99 / true p99 = {ratio:.4g}")
    if np.isfinite(true["p99"]) and np.median(iid_p99) > 0:
        ratio = np.median(iid_p99) / max(true["p99"], 1e-12)
        lines.append(f"  ratio: iid median p99 / true p99 = {ratio:.4g}")
    return "\n".join(lines)

def run_case_simulation(r: float, b: int, gauge: str, mode: str,
                        n_samples: int, q: float = 0.5, seed: int = 2026) -> dict:
    if mode == "rboi":
        return simulate_rboi(int(r), b, gauge=gauge, n_samples=n_samples, seed=seed)
    if mode == "synthetic":
        n_chains = 2000
        n_steps = max(2000, n_samples // n_chains + 1500)
        return simulate_synthetic(r, gauge=gauge, q=q,
                                  n_chains=n_chains, n_steps=n_steps,
                                  burn=1500, seed=seed)
    raise ValueError(f"unknown mode: {mode}")

def base_regime_name(regime: str) -> str:
    if regime.startswith("pinned"):
        return "pinned"
    if regime.startswith("critical"):
        return "critical"
    if regime.startswith("boundary"):
        return "boundary"
    if regime.startswith("intermittent"):
        return "intermittent"
    if regime.startswith("explosive"):
        return "explosive"
    return regime

def _sanitize_filename(label: str) -> str:
    cleaned = [ch.lower() if ch.isalnum() else "_" for ch in label]
    slug = "".join(cleaned).strip("_")
    while "__" in slug:
        slug = slug.replace("__", "_")
    return slug or "case"

def plot_hill_curves(results: list[tuple[str, ScanResult]], output_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(9, 5.5))
    for label, res in results:
        k_fracs = [kf for kf, _ in res.hill]
        kappas = [v for _, v in res.hill]
        ax.plot(k_fracs, kappas, marker="o", linewidth=1.8, label=label)
    ax.set_xscale("log")
    ax.set_xlabel("Hill threshold fraction")
    ax.set_ylabel("Estimated tail exponent")
    ax.set_title("Hill curves across RBOI regimes")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, ncols=2)
    fig.tight_layout()
    fig.savefig(output_path, dpi=180)
    plt.close(fig)

def plot_kappa_crosscheck(results: list[tuple[str, ScanResult]], output_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(7, 5.5))
    xs = []
    ys = []
    labels = []
    for label, res in results:
        theory_kappa = res.theory.get("kappa_star")
        empirical_kappa = res.empirical_K.get("kappa_star_emp") if res.empirical_K else None
        if theory_kappa is None or empirical_kappa is None:
            continue
        xs.append(theory_kappa)
        ys.append(empirical_kappa)
        labels.append(label)
    if xs:
        lo = min(xs + ys)
        hi = max(xs + ys)
        ax.scatter(xs, ys, s=55)
        ax.plot([lo, hi], [lo, hi], linestyle="--", color="black", linewidth=1)
        for x, y, label in zip(xs, ys, labels):
            ax.annotate(label, (x, y), xytext=(4, 4), textcoords="offset points", fontsize=8)
    ax.set_xlabel("Theory kappa*")
    ax.set_ylabel("Empirical kappa*")
    ax.set_title("Kesten exponent cross-check")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(output_path, dpi=180)
    plt.close(fig)

def plot_regime_summary(results: list[tuple[str, ScanResult]], output_path: Path) -> None:
    palette = {
        "pinned": "#4c78a8",
        "boundary": "#f58518",
        "critical": "#54a24b",
        "intermittent": "#e45756",
        "explosive": "#79706e",
    }
    fig, ax = plt.subplots(figsize=(10, 6.5))
    seen = set()
    point_data: list[tuple[float, float, str]] = []
    for label, res in results:
        emp_log = res.empirical_K.get("E_logM") if res.empirical_K else float("nan")
        if not np.isfinite(emp_log):
            continue
        regime = base_regime_name(res.regime)
        color = palette.get(regime, "#333333")
        legend_label = regime if regime not in seen else None
        seen.add(regime)
        ax.scatter(res.theory["E_M"], emp_log, s=70, color=color, label=legend_label)
        point_data.append((res.theory["E_M"], emp_log, label))

    ax.axvline(1.0, linestyle="--", color="black", linewidth=1)
    ax.axhline(0.0, linestyle=":", color="black", linewidth=1)
    ax.set_xlabel("Theory E[M]")
    ax.set_ylabel("Empirical E[log M]")
    ax.set_title("Regime map: theory mean vs empirical log drift")
    ax.grid(True, alpha=0.3)
    ax.legend(title="Regime", loc="lower right")

    # Detect nearly-coincident points and spread their labels vertically
    n = len(point_data)
    offsets = [(5, 5)] * n
    use_arrow = [False] * n
    arrow_kw = dict(arrowstyle="->", color="gray", lw=0.7, mutation_scale=8)

    for i in range(n):
        for j in range(i + 1, n):
            xi, yi, _ = point_data[i]
            xj, yj, _ = point_data[j]
            if abs(xi - xj) < 0.02 and abs(yi - yj) < 0.02:
                offsets[i] = (8, 14)
                offsets[j] = (8, -18)
                use_arrow[i] = True
                use_arrow[j] = True

    for idx, (x, y, label) in enumerate(point_data):
        ox, oy = offsets[idx]
        kw: dict = dict(xytext=(ox, oy), textcoords="offset points", fontsize=8)
        if use_arrow[idx]:
            kw["arrowprops"] = arrow_kw
        ax.annotate(label, (x, y), **kw)

    fig.tight_layout()
    fig.savefig(output_path, dpi=180)
    plt.close(fig)

def plot_k_law_comparison(cases: list[tuple[float, int, str, str, int, str]], output_path: Path,
                          q: float = 0.5, seed: int = 2026) -> None:
    n_cases = len(cases)
    ncols = 2
    nrows = int(math.ceil(n_cases / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(10, 3.2 * nrows), sharex=True, sharey=True)
    axes = np.atleast_1d(axes).ravel()
    for ax, (r, b, gauge, mode, _, label) in zip(axes, cases):
        sim = run_case_simulation(r, b, gauge, mode, n_samples=120_000, q=q, seed=seed)
        K = np.asarray(sim["K"], dtype=int)
        K = K[K >= 1]
        if len(K) == 0:
            ax.set_visible(False)
            continue
        k_cap = max(8, min(int(np.quantile(K, 0.995)), 16))
        ks = np.arange(1, k_cap + 1)
        emp = np.array([np.mean(K == kval) for kval in ks])
        geom = (1.0 - q) * (q ** (ks - 1))
        tv = 0.5 * float(np.sum(np.abs(emp - geom)))
        ax.semilogy(ks, emp, marker="o", linewidth=1.6, label="empirical")
        ax.semilogy(ks, geom, linestyle="--", linewidth=1.3, label="Geom(1/2)")
        ax.set_title(f"{label}\nTV={tv:.3f}", fontsize=9)
        ax.grid(True, which="both", alpha=0.25)
    for ax in axes[n_cases:]:
        ax.set_visible(False)
    for ax in axes[-ncols:]:
        if ax.get_visible():
            ax.set_xlabel("K")
    for ax in axes[::ncols]:
        if ax.get_visible():
            ax.set_ylabel("PMF")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncols=2, frameon=False)
    fig.suptitle("Empirical K-law vs geometric reference", y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(output_path, dpi=180)
    plt.close(fig)

def plot_sample_survival_curves(results: list[tuple[str, ScanResult]], output_dir: Path) -> None:
    for label, res in results:
        sim = run_case_simulation(res.r, int(res.b), res.gauge, res.mode,
                                  n_samples=120_000, q=0.5, seed=2026)
        sample = np.sort(np.abs(sim["Delta"]))
        sample = sample[(sample > 0) & np.isfinite(sample)]
        if len(sample) < 200:
            continue
        survival = 1.0 - np.arange(1, len(sample) + 1) / len(sample)
        mask = survival > 0
        fig, ax = plt.subplots(figsize=(7, 5))
        ax.loglog(sample[mask], survival[mask], linewidth=1.5)
        ax.set_xlabel("|Delta|")
        ax.set_ylabel("Empirical survival")
        ax.set_title(label)
        ax.grid(True, which="both", alpha=0.25)
        fig.tight_layout()
        fig.savefig(output_dir / f"survival_{_sanitize_filename(label)}.png", dpi=180)
        plt.close(fig)

def plot_dependence_experiment(exp: DependenceExperiment, output_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(8.5, 5.5))
    x = exp.checkpoints
    for idx, track in enumerate(exp.shuffled_tracks[:8]):
        label = "shuffled K" if idx == 0 else None
        ax.plot(x, np.log10(np.maximum(track, 1e-12)), color="#e45756", alpha=0.25, linewidth=1.0, label=label)
    if exp.shuffled_tracks:
        shuffled_stack = np.vstack(exp.shuffled_tracks)
        median_track = np.median(shuffled_stack, axis=0)
        ax.plot(x, np.log10(np.maximum(median_track, 1e-12)), color="#b23a48", linewidth=2.0,
                label="shuffled median")
    for idx, track in enumerate(exp.iid_tracks[:8]):
        label = "iid empirical K" if idx == 0 else None
        ax.plot(x, np.log10(np.maximum(track, 1e-12)), color="#72b7b2", alpha=0.2, linewidth=1.0, label=label)
    if exp.iid_tracks:
        iid_stack = np.vstack(exp.iid_tracks)
        median_track = np.median(iid_stack, axis=0)
        ax.plot(x, np.log10(np.maximum(median_track, 1e-12)), color="#2a9d8f", linewidth=2.0,
                label="iid median")
    ax.plot(x, np.log10(np.maximum(exp.true_track, 1e-12)), color="#4c78a8", linewidth=2.2,
            label="true order")
    ax.set_xlabel("step")
    ax.set_ylabel("log10 |Delta|")
    ax.set_title("Canonical Collatz raw gauge: true K order vs shuffled K")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(output_path, dpi=180)
    plt.close(fig)

def write_plots(results: list[tuple[str, ScanResult]], output_dir: Path,
                dependence_experiment: DependenceExperiment | None = None) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    plot_hill_curves(results, output_dir / "hill_curves.png")
    plot_kappa_crosscheck(results, output_dir / "kappa_crosscheck.png")
    plot_regime_summary(results, output_dir / "regime_summary.png")
    plot_k_law_comparison(default_grid(), output_dir / "k_law_crosscheck.png")
    plot_sample_survival_curves(results, output_dir)
    if dependence_experiment is not None:
        plot_dependence_experiment(dependence_experiment, output_dir / "dependence_collatz_raw_shuffle.png")

def main():
    base_dir = Path(__file__).resolve().parent
    plots_dir = base_dir / "plots"
    out_lines = []
    csv_rows = ["case,r,b,gauge,mode,E_M_th,E_logM_th,kappa_star_th,"
                "kappa_star_emp,Hill@0.02,gamma_shape,pareto_alpha,regime"]
    all_results: list[tuple[str, ScanResult]] = []
    for r, b, gauge, mode, n_samples, label in default_grid():
        try:
            res = scan_rboi(r, b, gauge=gauge, mode=mode, n_samples=n_samples)
            all_results.append((label, res))
            out_lines.append(f"\n### {label}")
            out_lines.append(format_result(res))
            ks = res.theory['kappa_star']
            ks_s = "" if ks is None else f"{ks:.4f}"
            ks_e = res.empirical_K.get('kappa_star_emp') if res.empirical_K else None
            ks_e_s = "" if ks_e is None else f"{ks_e:.4f}"
            hill_at = next((v for kf, v in res.hill if abs(kf - 0.02) < 1e-6), float("nan"))
            csv_rows.append(",".join([
                label, str(r), str(b), gauge, mode,
                f"{res.theory['E_M']:.4f}", f"{res.theory['E_logM']:.4f}",
                ks_s, ks_e_s,
                f"{hill_at:.4f}" if not math.isnan(hill_at) else "",
                f"{res.gamma_pareto.get('gamma_shape', float('nan')):.4f}",
                f"{res.gamma_pareto.get('pareto_alpha_tail', float('nan')):.4f}",
                res.regime,
            ]))
        except BaseException as e:
            import traceback as _tb
            tb = _tb.format_exc()
            out_lines.append(f"\n### {label} -- FAILED: {type(e).__name__}: {e}\n{tb}")
    try:
        dependence_experiment = run_collatz_dependence_experiment()
        out_lines.append("\n### dependence test")
        out_lines.append(format_dependence_experiment(dependence_experiment))
    except BaseException as e:
        import traceback as _tb
        tb = _tb.format_exc()
        dependence_experiment = None
        out_lines.append(f"\n### dependence test -- FAILED: {type(e).__name__}: {e}\n{tb}")
    print("\n".join(out_lines))
    write_plots(all_results, plots_dir, dependence_experiment)
    with open(base_dir / "scan_results.csv", "w") as f:
        f.write("\n".join(csv_rows) + "\n")
    with open(base_dir / "scan_results.txt", "w") as f:
        f.write("\n".join(out_lines) + "\n")

if __name__ == "__main__":
    main()
