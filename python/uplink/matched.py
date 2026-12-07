"""Matched-filter arrival-time estimation on photon time tags (thesis Sec. 3.4).

The fidelity/efficiency effect of the matched filter lives in
``uplink.evaluate(..., receiver="matched")``. This module provides the
estimator that produces the timing error fed into it.
"""
from __future__ import annotations

import numpy as np

NS = 1e-9


def matched_filter_score(tags: np.ndarray, lags: np.ndarray, sigma_t: float) -> np.ndarray:
    """y(tau) = |sum_i psi(t_i - tau)|^2 with a Gaussian template of width sigma_t (Eq. 50)."""
    tags = np.asarray(tags, float)[None, :]
    lags = np.asarray(lags, float)[:, None]
    psi = (2 * np.pi * sigma_t**2) ** -0.25 * np.exp(-0.25 * ((tags - lags) / sigma_t) ** 2)
    return np.abs(psi.sum(axis=1)) ** 2


def estimate_arrival(tags, sigma_t: float, *, search_halfwidth: float = 50 * NS,
                     coarse_step: float = 5 * NS, fine_halfwidth: float = 5 * NS,
                     fine_step: float = 0.5 * NS) -> float:
    """Coarse-then-fine sliding peak search; returns tau_hat = argmax y(tau) (Eq. 51)."""
    coarse = np.arange(-search_halfwidth, search_halfwidth + coarse_step / 2, coarse_step)
    tau0 = coarse[np.argmax(matched_filter_score(tags, coarse, sigma_t))]
    fine = np.arange(tau0 - fine_halfwidth, tau0 + fine_halfwidth + fine_step / 2, fine_step)
    return float(fine[np.argmax(matched_filter_score(tags, fine, sigma_t))])


def simulate_time_tags(rng: np.random.Generator, true_offset: float, sigma_t: float,
                       n_signal: int, n_background: int,
                       window: float = 50 * NS) -> np.ndarray:
    """Signal tags ~ N(true_offset, sigma_t) plus uniform background over +/- window."""
    sig = rng.normal(true_offset, sigma_t, n_signal)
    bg = rng.uniform(-window, window, n_background)
    return np.concatenate([sig, bg])
