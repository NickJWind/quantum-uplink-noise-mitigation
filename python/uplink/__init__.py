"""Receiver-side noise mitigation for satellite quantum uplinks.

Python port of the MATLAB code from the UNSW honours thesis
"Noise Mitigation Strategies for Satellite Quantum Uplinks" (N. Wind, 2025).
"""
from .adaptive import ControllerConfig, History, run_adaptive_gating
from .matched import estimate_arrival, matched_filter_score, simulate_time_tags
from .model import (Result, atmospheric_transmission, background_rate, beam_coupling,
                    channel_efficiency, coincidence_statistics, evaluate, gate_acceptance,
                    slant_range, zenith_angle)
from .params import C, EARTH_RADIUS, Params

__all__ = [
    "Params", "Result", "evaluate", "run_adaptive_gating", "ControllerConfig", "History",
    "estimate_arrival", "matched_filter_score", "simulate_time_tags",
    "zenith_angle", "slant_range", "atmospheric_transmission", "beam_coupling",
    "channel_efficiency", "background_rate", "gate_acceptance", "coincidence_statistics",
    "C", "EARTH_RADIUS",
]
__version__ = "1.0.0"
