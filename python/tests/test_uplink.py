import math

import numpy as np
import pytest

import uplink as U
from tests import legacy_reference as L

NS = 1e-9
KM = 1e3


# ----------------------------------------------------------------- geometry
def test_zenith_overhead_is_zero_and_slant_range_equals_altitude():
    assert U.zenith_angle(500 * KM, 0.0) == pytest.approx(0.0, abs=1e-9)
    assert U.slant_range(500 * KM, 0.0) == pytest.approx(500 * KM)


def test_zenith_angle_grows_with_separation():
    angles = [U.zenith_angle(400 * KM, d * KM) for d in (300, 600, 900, 1200, 1500)]
    assert np.all(np.diff(angles) > 0)


# ----------------------------------------------------------------- refactor == original code
@pytest.mark.parametrize("t_min,t_max", [(-17 * NS, 23 * NS), (-5 * NS, 5 * NS),
                                         (-100 * NS, 30 * NS), (10 * NS, 60 * NS)])
def test_closed_form_gate_matches_original_trapezoid(t_min, t_max):
    # The original used a 2000-step trapezoid rule; the closed form is exact, so
    # agreement is limited by that rule's discretisation error (~1e-6).
    p = U.Params()
    x0, s = U.C * p.arrival_offset, U.C * p.sigma_t
    p1, p2, g = U.gate_acceptance(t_min, t_max, p)
    assert p1 == pytest.approx(L.Pgw1(x0, s, t_min, t_max), rel=1e-5)
    assert p2 == pytest.approx(L.Pgw2(x0, s, t_min, t_max), rel=1e-5)
    assert g == pytest.approx(L.GammaVal(x0, s, t_min, t_max), rel=1e-5)


@pytest.mark.parametrize("h_km", [200, 500, 1000])
@pytest.mark.parametrize("dg_km", [300, 900, 1500])
@pytest.mark.parametrize("mode", ["static-night", "static-day", "matched-night"])
def test_evaluate_matches_original_scripts(h_km, dg_km, mode):
    p = U.Params()
    receiver, sky = mode.split("-")
    gate = (p.gate_center - p.gate_width / 2, p.gate_center + p.gate_width / 2)
    new = U.evaluate(h_km * KM, dg_km * KM, p, receiver=receiver, sky=sky)
    eta, F = L.eta_and_F(h_km * KM, dg_km * KM, U.C * p.arrival_offset, U.C * p.sigma_t,
                         *(gate if receiver == "static" else (-math.inf, math.inf)),
                         day=(sky == "day"), matched=(receiver == "matched"))
    # Differences come only from the original's 2000-step trapezoid integration
    # of the atmospheric path (adaptive quadrature is used here).
    assert new.eta == pytest.approx(eta, rel=1e-4)
    assert new.fidelity == pytest.approx(F, rel=1e-5)


# ----------------------------------------------------------------- numbers quoted in the thesis
def test_baseline_operating_point():
    r = U.evaluate(200 * KM, 300 * KM)
    assert r.eta == pytest.approx(1.58e-4, rel=5e-3)
    assert r.fidelity == pytest.approx(0.972, abs=1e-3)


TABLE_4_2 = [  # D_G, eta_base, eta_MF, F_base, F_MF
    (300, 1.582e-4, 1.752e-4, 0.9715, 0.9951),
    (600, 2.459e-5, 2.717e-5, 0.9413, 0.9874),
    (900, 4.367e-6, 4.804e-6, 0.8764, 0.9691),
    (1200, 1.034e-6, 1.129e-6, 0.7700, 0.9334),
    (1500, 3.182e-7, 3.434e-7, 0.6313, 0.8710),
]


@pytest.mark.parametrize("dg,eb,em,fb,fm", TABLE_4_2)
def test_table_4_2_matched_filtering(dg, eb, em, fb, fm):
    base = U.evaluate(200 * KM, dg * KM)
    mf = U.evaluate(200 * KM, dg * KM, receiver="matched")
    assert base.eta == pytest.approx(eb, rel=1e-3)
    assert mf.eta == pytest.approx(em, rel=1e-3)
    assert base.fidelity == pytest.approx(fb, abs=2e-4)
    assert mf.fidelity == pytest.approx(fm, abs=2e-4)


def test_appendix_b_optimised_receiver():
    p = U.Params.optimised()
    night = U.evaluate(200 * KM, 300 * KM, p, receiver="matched")
    day = U.evaluate(200 * KM, 300 * KM, p, receiver="matched", sky="day")
    assert night.eta == pytest.approx(4.02e-5, rel=5e-3)
    assert night.fidelity == pytest.approx(0.999, abs=1e-3)
    assert day.eta == pytest.approx(2.01e-4, rel=5e-3)
    assert day.fidelity == pytest.approx(0.946, abs=1e-3)


def test_daytime_baseline_sits_at_quarter_floor():
    r = U.evaluate(200 * KM, 300 * KM, sky="day")
    assert r.fidelity == pytest.approx(0.250, abs=1e-3)
    assert r.eta == pytest.approx(0.188, abs=1e-3)


# ----------------------------------------------------------------- physical sanity
def test_background_counts_scale_linearly_with_gate():
    p = U.Params()
    th = U.zenith_angle(200 * KM, 300 * KM)
    r = U.background_rate(200 * KM, th, p)
    r2 = U.background_rate(200 * KM, th, p.with_(fov_half_angle=2 * p.fov_half_angle))
    assert r > p.dark_count_rate
    assert (r2 - p.dark_count_rate) == pytest.approx(4 * (r - p.dark_count_rate), rel=1e-9)


def test_wider_gate_trades_fidelity_for_rate():
    res = [U.evaluate(200 * KM, 300 * KM, gate=(3 * NS - w / 2, 3 * NS + w / 2))
           for w in np.array([20, 40, 80, 160]) * NS]
    assert np.all(np.diff([r.eta for r in res]) > 0)
    assert np.all(np.diff([r.fidelity for r in res]) < 0)


def test_metrics_are_bounded():
    for h in (200, 800, 2000):
        for rx in ("static", "matched"):
            r = U.evaluate(h * KM, 900 * KM, receiver=rx)
            assert 0 < r.eta < 1 and 0.25 <= r.fidelity <= 1 and 0 <= r.p_legit <= 1


def test_matched_timing_error_penalty():
    f = [U.evaluate(200 * KM, 300 * KM, receiver="matched", timing_error=dt).fidelity
         for dt in np.array([0, 2, 5, 10]) * NS]
    assert np.all(np.diff(f) < 0)


# ----------------------------------------------------------------- adaptive gating (Table 4.1)
@pytest.mark.parametrize("f_min,width_ns,eta,F", [(0.90, 200, 1.93e-4, 0.902),
                                                  (0.95, 80, 1.80e-4, 0.952),
                                                  (0.98, 24, 1.02e-4, 0.981)])
def test_table_4_1_adaptive_gating(f_min, width_ns, eta, F):
    h = U.run_adaptive_gating(200 * KM, 300 * KM, f_min, n_blocks=120, rng=3)
    ss = h.steady_state()
    assert ss["width"] == pytest.approx(width_ns * NS, rel=0.02)
    assert ss["eta"] == pytest.approx(eta, rel=0.02)
    assert ss["fidelity"] == pytest.approx(F, abs=2e-3)
    assert ss["fidelity"] >= f_min


def test_adaptive_gating_is_reproducible():
    a = U.run_adaptive_gating(200 * KM, 300 * KM, 0.95, n_blocks=15, rng=7)
    b = U.run_adaptive_gating(200 * KM, 300 * KM, 0.95, n_blocks=15, rng=7)
    np.testing.assert_array_equal(a.center, b.center)


# ----------------------------------------------------------------- matched-filter estimator
def test_matched_filter_recovers_arrival_time():
    rng = np.random.default_rng(0)
    errs = []
    for true in np.array([-12.3, 0.0, 7.7, 21.0]) * NS:
        tags = U.simulate_time_tags(rng, true, 10 * NS, n_signal=200, n_background=50)
        errs.append(U.estimate_arrival(tags, 10 * NS) - true)
    assert np.max(np.abs(errs)) < 2 * NS
