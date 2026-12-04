"""Kesten-Goldie root solver against closed-form cases.

For M = a * 2^-K with K ~ Geom(1/2) on {1,2,...}:
    E[M^kappa] = a^kappa / (2^(kappa+1) - 1),
so kappa* = n exactly when a = (2^(n+1) - 1)^(1/n): a = 3 (n=1), sqrt(7) (n=2),
15^(1/3) (n=3).
"""
import math

import numpy as np
import pytest

import verify_kappa as vk
import rboi_kesten_scanner as scanner


@pytest.mark.parametrize("a, expected", [
    (3.0, 1.0),
    (math.sqrt(7.0), 2.0),
    (15.0 ** (1.0 / 3.0), 3.0),
])
def test_closed_form_roots(a, expected):
    assert vk.kappa_geometric(a) == pytest.approx(expected, abs=1e-9)
    assert scanner.solve_kesten_kappa_geometric(a) == pytest.approx(expected, abs=1e-7)


@pytest.mark.parametrize("a", [1.5, 2.0, 4.0, 5.0])
def test_no_positive_root(a):
    # 1.5: M_max < 1 (canonical Collatz SSI, pinned); 2.0: M_max = 1 (boundary);
    # 4.0: E[log M] = 0; 5.0: E[log M] > 0 (explosive)
    assert vk.kappa_geometric(a) is None
    assert scanner.solve_kesten_kappa_geometric(a) is None


@pytest.mark.parametrize("a", [2.2, 2.5, 3.0, 3.5, 3.9])
def test_independent_solver_matches_scanner(a):
    assert vk.kappa_geometric(a) == pytest.approx(
        scanner.solve_kesten_kappa_geometric(a), abs=1e-7)


def test_exact_moments_closed_form():
    e_m, e_log, m_max = vk.exact_moments(2.5)
    assert e_m == pytest.approx(2.5 / 3.0, abs=1e-12)          # a / 3
    assert e_log == pytest.approx(math.log(2.5) - 2 * math.log(2), abs=1e-12)
    assert m_max == 1.25


def test_sample_root_two_point_law():
    # M in {2, 1/4} with probability 1/2 each: x = 2^kappa solves x + x^-2 = 2,
    # i.e. (x - 1)(x^2 - x - 1) = 0, so kappa = log2(golden ratio).
    log_m = np.log(np.array([2.0, 0.25] * 500))
    golden = (1.0 + math.sqrt(5.0)) / 2.0
    assert vk.kappa_from_samples(log_m) == pytest.approx(math.log2(golden), abs=1e-9)
    assert vk.kappa_from_samples(np.log(np.array([0.5, 0.25]))) is None   # all M < 1


def test_tracked_csv_theory_column_matches_solver():
    rows = vk.load_csv()
    assert len(rows) == 8
    for label, r, gauge, *_ in vk.CASES:
        stated = vk.csv_float(rows[label], "kappa_star_th")
        exact = vk.kappa_geometric(vk.gauge_factor(r, gauge))
        if exact is None:
            assert stated is None
        else:
            assert stated == pytest.approx(exact, abs=5e-5 + 1e-12)


def test_hill_on_exact_pareto_sample():
    rng = np.random.default_rng(123)
    alpha = 2.0
    x = rng.pareto(alpha, 200_000) + 1.0
    est, k, u = vk.hill(x, 0.05)
    assert k == 10_000
    assert est == pytest.approx(alpha, rel=0.05)
    assert vk.pareto_alpha(x) == pytest.approx(alpha, rel=0.05)
