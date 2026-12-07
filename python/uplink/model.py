"""Baseline dual-uplink model (thesis Sec. 3.2).

Every function maps to one equation block of the thesis. Units are SI
throughout (metres, seconds, radians).

The model is the discrete-variable uplink framework of Srikara et al., in which
two ground stations each send one photon of an entangled pair to a satellite
that performs a Bell-state measurement. It returns the two-channel success
probability ``eta`` and the practical state fidelity ``F``.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from scipy.integrate import quad

from .params import C, EARTH_RADIUS, H_PLANCK, K_BOLTZMANN, Params

_SQRT2 = math.sqrt(2.0)


# Geometry  (Eqs. 20-22)
def slant_range(h: float, theta: float) -> float:
    """Ground-to-satellite slant range z(h, theta) for zenith angle theta (Eq. 20)."""
    ct = math.cos(theta)
    return math.sqrt(h**2 + 2 * h * EARTH_RADIUS + (EARTH_RADIUS * ct) ** 2) - EARTH_RADIUS * ct


def zenith_angle(h: float, ground_separation: float) -> float:
    """Common zenith angle for a satellite equidistant from two stations D_G apart."""
    alpha = ground_separation / (2 * EARTH_RADIUS)          # geocentric half-angle
    r_sat = EARTH_RADIUS + h
    z = math.sqrt(EARTH_RADIUS**2 + r_sat**2 - 2 * EARTH_RADIUS * r_sat * math.cos(alpha))
    ratio = (r_sat * math.cos(alpha) - EARTH_RADIUS) / z
    return math.acos(max(-1.0, min(1.0, ratio)))


def _altitude_along_path(y: float, theta: float) -> float:
    """Local altitude at distance y along a slant path with zenith angle theta."""
    return math.sqrt(EARTH_RADIUS**2 + y**2 + 2 * y * EARTH_RADIUS * math.cos(theta)) - EARTH_RADIUS


# Channel transmissivity  (Eqs. 23-26)
def atmospheric_transmission(h: float, theta: float, p: Params) -> float:
    """eta_a: exponential extinction integrated along the curved slant path (Eq. 25)."""
    z = slant_range(h, theta)
    if z <= 0:
        return 1.0
    integral, _ = quad(lambda y: math.exp(-_altitude_along_path(y, theta) / p.scale_height),
                       0.0, z, limit=200)
    return math.exp(-p.extinction * integral)


def beam_coupling(h: float, theta: float, p: Params) -> float:
    """eta_w: aperture coupling of the diffraction + turbulence broadened beam (Eqs. 23-24)."""
    z = slant_range(h, theta)
    lam = p.wavelength
    kappa0 = (1.46 * (2 * math.pi / lam) ** 2 * p.turbulence_cw / math.cos(theta)) ** (-3 / 5)
    w_sq = (p.beam_waist**2 * (1 + (z * lam / (math.pi * p.beam_waist**2)) ** 2)
            + 2 * (lam * z / (math.pi * kappa0)) ** 2)
    sigma_pt_sq = (p.pointing_error * z) ** 2
    return 1 - math.exp(-2 * p.aperture_radius**2 / (w_sq + sigma_pt_sq + p.tracking_error**2))


def channel_efficiency(h: float, theta: float, p: Params) -> float:
    """Single-photon efficiency before time gating: eta_w * eta_a * eta_m * eta_eng."""
    return (beam_coupling(h, theta, p) * atmospheric_transmission(h, theta, p)
            * p.eta_measurement * p.eta_engineering)


# Background  (Eqs. 29-30, 56-57)
def background_rate(h: float, theta: float, p: Params, sky: str = "night") -> float:
    """Background click rate per detector (Hz): dark counts + filtered sky photons."""
    etendue = (p.aperture_radius * p.fov_half_angle) ** 2
    sunlit_earth = p.earth_albedo * p.solar_irradiance * etendue           # N_D
    if sky == "night":
        lam = p.wavelength
        planck = (2 * C / lam**4) / (math.exp(H_PLANCK * C / (lam * K_BOLTZMANN * p.temperature)) - 1)
        moon = sunlit_earth * p.moon_albedo * (p.moon_radius / p.earth_moon_distance) ** 2
        flux = math.pi * planck * etendue + moon                                 # N_N
    elif sky == "day":
        flux = sunlit_earth
    else:
        raise ValueError("sky must be 'night' or 'day'")
    eta_a = atmospheric_transmission(h, theta, p)
    return p.dark_count_rate + 0.5 * eta_a * p.eta_measurement * flux * p.filter_bandwidth


# Temporal mode / gating  (Eqs. 27, 41)
def _gauss_mass(t_min: float, t_max: float, mu: float, sigma: float) -> float:
    return 0.5 * (math.erf((t_max - mu) / (_SQRT2 * sigma)) - math.erf((t_min - mu) / (_SQRT2 * sigma)))


def gate_acceptance(t_min: float, t_max: float, p: Params) -> tuple[float, float, float]:
    """Closed-form gate acceptance of both photons and their overlap.

    Photon A has |psi_1|^2 centred at 0, photon B is delayed by ``p.arrival_offset``.
    Returns ``(P_gw1, P_gw2, gamma)`` where gamma = |int_gate psi_1 psi_2|^2 (Eq. 41).
    The original scripts evaluated these with a 2000-step trapezoid rule; the
    erf form here is exact and agrees to <1e-6.
    """
    s, d = p.sigma_t, p.arrival_offset
    p1 = _gauss_mass(t_min, t_max, 0.0, s)
    p2 = _gauss_mass(t_min, t_max, d, s)
    overlap = math.exp(-d**2 / (8 * s**2)) * _gauss_mass(t_min, t_max, d / 2, s)
    return p1, p2, overlap**2


# Coincidence statistics  (Eqs. 33-43)
def coincidence_statistics(eta_a: float, eta_b: float, p0: float) -> tuple[float, float]:
    """Success probability and legitimacy fraction from the Hamming-weight construction.

    eta_a, eta_b : single-arm detection efficiencies (Eq. 28)
    p0           : probability of zero stray photons in the integration window
    Returns ``(eta_total, P_S)``.
    """
    pg0 = (1 - eta_a) * (1 - eta_b)
    pg1 = 0.25 * (eta_a * (1 - eta_b) + eta_b * (1 - eta_a)) + eta_a * eta_b / 16
    pg2 = eta_a * eta_b / 8
    pd0, pd1, pd2 = p0**4, p0**3 * (1 - p0), p0**2 * (1 - p0) ** 2
    legit = pg2 * (pd0 + 2 * pd1 + pd2)
    p_m = legit + 2 * pg1 * (pd1 + pd2) + pg0 * pd2
    return 4 * p_m, (legit / p_m if p_m > 0 else 0.0)


@dataclass(frozen=True)
class Result:
    eta: float            # two-channel success probability
    fidelity: float       # practical state fidelity F
    p_legit: float        # P_S, fraction of successes that are legitimate
    f_intrinsic: float    # F_ic, ideal-channel fidelity
    eta_a: float          # single-arm efficiencies after gating
    eta_b: float
    background_rate: float
    theta: float          # zenith angle (rad)


def evaluate(h: float, ground_separation: float, p: Params | None = None, *,
             receiver: str = "static", sky: str = "night",
             gate: tuple[float, float] | None = None, timing_error: float = 0.0) -> Result:
    """Success probability and fidelity of the dual uplink at one operating point.

    receiver = "static"  : rectangular gate ``gate=(t_min, t_max)`` (default: p.gate_center
                           +/- p.gate_width/2). This is the thesis baseline.
    receiver = "matched" : matched-filter receiver (Sec. 3.4). No temporal truncation of
                           the signal; background integrates over the hardware gate for eta
                           and over kappa*sigma_t for the fidelity statistic. ``timing_error``
                           is the residual arrival-time estimation error (seconds).
    """
    p = p or Params()
    theta = zenith_angle(h, ground_separation)
    e_ph = channel_efficiency(h, theta, p)
    rate = background_rate(h, theta, p, sky)

    if receiver == "static":
        if gate is None:
            gate = (p.gate_center - p.gate_width / 2, p.gate_center + p.gate_width / 2)
        t_min, t_max = gate
        p1, p2, gamma = gate_acceptance(t_min, t_max, p)
        e_a, e_b = e_ph * p1, e_ph * p2
        eta, ps = coincidence_statistics(e_a, e_b, math.exp(-rate * (t_max - t_min)))
        f_ic = 0.5 + gamma / (2 * p1 * p2) if p1 > 0 and p2 > 0 else 0.5
    elif receiver == "matched":
        e_a = e_b = e_ph
        eta, _ = coincidence_statistics(e_a, e_b, math.exp(-rate * p.gate_width))
        _, ps = coincidence_statistics(e_a, e_b, math.exp(-rate * p.mf_kappa * p.sigma_t))
        f_ic = 0.5 + 0.5 * math.exp(-timing_error**2 / (4 * p.sigma_t**2))   # Eq. 53
    else:
        raise ValueError("receiver must be 'static' or 'matched'")

    fidelity = ps * f_ic + (1 - ps) * 0.25
    return Result(eta, fidelity, ps, f_ic, e_a, e_b, rate, theta)
