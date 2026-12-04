"""Fast smoke tests of rboi_kesten_scanner.py with reduced sample sizes.

These tests call the scanner's functions directly; they do not call main(),
so the tracked scan_results.* files and plots/ are not rewritten.
"""
import math

import numpy as np
import pytest

import rboi_kesten_scanner as scanner
import verify_kappa as vk


def test_canonical_collatz_ssi_is_pinned():
    res = scanner.scan_rboi(3, 1, gauge="ssi", mode="rboi", n_samples=30_000)
    assert res.theory["kappa_star"] is None
    assert res.theory["M_max"] == 0.75
    assert res.regime.startswith("pinned")
    assert res.empirical_K["kappa_star_emp"] is None
    assert len(res.hill) == 7


def test_seven_x_plus_one_ssi_is_intermittent():
    res = scanner.scan_rboi(7, 1, gauge="ssi", mode="rboi", n_samples=30_000)
    assert res.regime == "intermittent"
    assert res.theory["kappa_star"] == pytest.approx(0.3429, abs=5e-5)
    assert res.empirical_K["kappa_star_emp"] == pytest.approx(0.3429, rel=0.1)


def test_regime_labels_from_theory():
    labels = {}
    for r, gauge in [(3, "raw"), (4, "ssi"), (8, "ssi"), (5, "raw")]:
        th = scanner.m_law_theory_geometric(r, gauge=gauge)
        labels[(r, gauge)] = scanner.classify_regime(th, [])
    assert labels[(3, "raw")].startswith("critical")
    assert labels[(4, "ssi")].startswith("boundary")
    assert labels[(8, "ssi")] == "explosive"
    assert labels[(5, "raw")] == "explosive"


def test_default_seed_is_deterministic():
    a = scanner.simulate_rboi(3, 1, gauge="ssi", n_samples=5_000)
    b = scanner.simulate_rboi(3, 1, gauge="ssi", n_samples=5_000)
    assert np.array_equal(a["K"], b["K"])
    assert np.array_equal(a["Delta"], b["Delta"])


def test_replay_in_checks_matches_scanner_stream():
    # checks/verify_kappa.py re-implements the orbit protocol; with the scanner's
    # default seed both must give the same K and Delta streams.
    n = 5_000
    s = scanner.simulate_rboi(5, 1, gauge="ssi", n_samples=n, seed=2026)
    r = vk.orbit_run(5, 1, 2.5, n, 2026)
    assert np.array_equal(s["K"], r["K"])
    assert np.allclose(s["Delta"], r["Delta"], rtol=0, atol=0)
    s = scanner.simulate_synthetic(6, gauge="ssi", n_chains=2000, n_steps=2000, burn=1500, seed=2026)
    r = vk.synthetic_run(3.0, 600_000, 2026)
    assert np.array_equal(s["K"], r["K"])
    assert np.array_equal(s["Delta"], r["Delta"])


def test_verify_kappa_quick_run(capsys):
    assert vk.main(["--quick", "--extra-seeds"]) == 0
    out = capsys.readouterr().out
    assert "## 1. Exact exponent" in out
    assert "2.7635296203" in out
    assert not math.isnan(vk.kappa_geometric(2.5))
