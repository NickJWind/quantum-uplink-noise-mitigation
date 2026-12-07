"""Adaptive (temporal) gating controller (thesis Sec. 3.3, Table 3.2).

Each block the controller
  1. probes two mini-gates either side of the current centre and hill-climbs
     towards the larger (Poisson-sampled) count,
  2. runs a "rescue" scan of nearby centres and snaps towards the one with the
     highest success probability that still meets the fidelity floor,
  3. picks the widest candidate gate that keeps F >= F_min (widest => most signal),
  4. smooths and clamps the width, then evaluates eta and F with the baseline model.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from .model import background_rate, evaluate, zenith_angle
from .params import Params

NS = 1e-9


@dataclass(frozen=True)
class ControllerConfig:
    initial_center: float = 3 * NS
    initial_width: float = 100 * NS
    probe_offset: float = 5 * NS          # Delta_probe
    probe_width: float = 12 * NS          # w_probe
    probe_gain: float = 0.5               # step fraction of min(Delta_probe, Delta_max)
    center_smoothing: float = 0.5         # alpha_c
    max_center_step: float = 2 * NS       # Delta_max
    rescue_offsets: tuple = tuple(np.arange(-20, 21, 5) * NS)
    rescue_width: float = 12 * NS
    rescue_snap: float = 0.7
    width_candidates: tuple = tuple(np.r_[np.arange(6, 41, 2), [50, 60, 80, 100, 120, 150, 180, 200]] * NS)
    width_smoothing: float = 0.30         # beta
    max_width: float = 250 * NS           # w_max (w_min = sigma_t)
    drift_std: float = 0.8 * NS           # random-walk step of the true arrival time


@dataclass
class History:
    f_min: float
    center: np.ndarray
    width: np.ndarray
    eta: np.ndarray
    fidelity: np.ndarray
    true_arrival: np.ndarray
    capture_probability: np.ndarray
    expected_background: np.ndarray
    static_eta: float = field(default=0.0)
    static_fidelity: float = field(default=0.0)

    def steady_state(self, fraction: float = 0.5) -> dict:
        """Averages over the terminal ``fraction`` of the run (as in Table 4.1)."""
        k = int(len(self.eta) * (1 - fraction))
        return dict(width=float(self.width[-1]), eta=float(self.eta[k:].mean()),
                    fidelity=float(self.fidelity[k:].mean()))


def _gate(c: float, w: float) -> tuple[float, float]:
    return c - w / 2, c + w / 2


def run_adaptive_gating(h: float, ground_separation: float, f_min: float, *,
                        n_blocks: int = 200, p: Params | None = None,
                        cfg: ControllerConfig | None = None,
                        rng: np.random.Generator | int | None = 0) -> History:
    """Run the block-wise controller for one fidelity floor ``f_min``."""
    p = p or Params()
    cfg = cfg or ControllerConfig()
    rng = np.random.default_rng(rng)

    def ev(c, w):
        return evaluate(h, ground_separation, p, gate=_gate(c, w))

    rate = background_rate(h, zenith_angle(h, ground_separation), p, "night")
    n_trials = max(50, math.ceil(10 / max(rate * cfg.probe_width, np.finfo(float).eps)))

    true_arrival = cfg.initial_center + np.r_[0.0, np.cumsum(rng.normal(0, cfg.drift_std, n_blocks - 1))]
    out = {k: np.zeros(n_blocks) for k in ("center", "width", "eta", "fidelity",
                                            "capture_probability", "expected_background")}
    c, w = cfg.initial_center, cfg.initial_width
    widths = sorted(cfg.width_candidates)

    for k in range(n_blocks):
        # 1) two-probe hill climb on Poisson counts
        counts = [rng.poisson(n_trials * (ev(c + s * cfg.probe_offset, cfg.probe_width).eta
                                          + rate * cfg.probe_width)) for s in (+1, -1)]
        direction = np.sign(counts[0] - counts[1]) or rng.choice([-1, 1])
        step = cfg.probe_gain * direction * min(cfg.probe_offset, cfg.max_center_step)
        c += cfg.center_smoothing * step

        # 2) rescue scan: best feasible nearby centre
        best_eta, best_c = -np.inf, None
        for off in cfg.rescue_offsets:
            r = ev(c + off, cfg.rescue_width)
            if r.fidelity >= f_min and r.eta > best_eta:
                best_eta, best_c = r.eta, c + off
        if best_c is not None:
            c += cfg.rescue_snap * (best_c - c)

        # 3) widest gate meeting the floor (candidates ascending, stop at first failure)
        w_star = widths[0]
        for wt in widths:
            if ev(c, wt).fidelity >= f_min:
                w_star = wt
            else:
                break

        # 4) smooth + clamp, then evaluate
        w = min(max((1 - cfg.width_smoothing) * w + cfg.width_smoothing * w_star, p.sigma_t), cfg.max_width)
        r = ev(c, w)
        mis = c - true_arrival[k]
        out["center"][k], out["width"][k] = c, w
        out["eta"][k], out["fidelity"][k] = r.eta, r.fidelity
        out["capture_probability"][k] = 0.5 * (math.erf((w / 2 - mis) / (math.sqrt(2) * p.sigma_t))
                                               - math.erf((-w / 2 - mis) / (math.sqrt(2) * p.sigma_t)))
        out["expected_background"][k] = rate * w

    static = evaluate(h, ground_separation, p)
    return History(f_min=f_min, true_arrival=true_arrival, static_eta=static.eta,
                   static_fidelity=static.fidelity, **out)
