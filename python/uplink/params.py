"""Physical constants and simulation parameters (thesis Table 3.1)."""
from __future__ import annotations

from dataclasses import dataclass, replace

# Constants as used in the thesis simulations (c is rounded to 3e8 to match).
C = 3.0e8                 # speed of light (m/s)
EARTH_RADIUS = 6.371e6    # mean Earth radius (m)
H_PLANCK = 6.626e-34      # Planck constant (J s)
K_BOLTZMANN = 1.381e-23   # Boltzmann constant (J/K)


@dataclass(frozen=True)
class Params:
    """Night-time defaults from Table 3.1. All values SI."""

    # Optics / link
    wavelength: float = 800e-9          # lambda
    beam_waist: float = 0.025           # w0, transmitter 1/e^2 radius
    aperture_radius: float = 0.75       # R_A, receiver telescope
    tracking_error: float = 1.03        # sigma_tr (m)
    pointing_error: float = 1e-6        # sigma_pt = pointing_error * z (rad)
    turbulence_cw: float = 2.2354e-12   # C_w, night turbulence constant (m^1/3)
    extinction: float = 5e-6            # alpha_0 (1/m) at 800 nm
    scale_height: float = 6600.0        # h~ (m)

    # Receiver
    eta_measurement: float = 0.25       # eta_m = eta_PBS^2 eta_wp eta_det
    eta_engineering: float = 1.0        # extra loss factor (Appendix B uses 0.4725)
    dark_count_rate: float = 1500.0     # C_D (Hz)
    fov_half_angle: float = 1e-5        # theta_FOV (rad)
    filter_bandwidth: float = 1e-9      # Delta lambda (m)

    # Background sources
    temperature: float = 300.0          # effective ground temperature (K)
    earth_albedo: float = 0.3
    solar_irradiance: float = 4.61e27   # I_S (Hz m^-3)
    moon_albedo: float = 0.14
    moon_radius: float = 1737.4e3
    earth_moon_distance: float = 3.633e8

    # Timing
    sigma_t: float = 10e-9              # photon temporal width
    arrival_offset: float = 3e-9        # timing mismatch Delta t between the two photons
    gate_center: float = 3e-9           # static gate centre
    gate_width: float = 40e-9           # static / hardware coincidence gate
    mf_kappa: float = 1.0               # matched-filter effective window = kappa * sigma_t

    def with_(self, **changes) -> "Params":
        """Return a copy with some fields changed, e.g. ``p.with_(sigma_t=20e-9)``."""
        return replace(self, **changes)

    @classmethod
    def optimised(cls) -> "Params":
        """Appendix B 'optimised receiver': 1 ns timing, 0.1 nm filter, 3 urad FOV,
        engineering losses eta_time*eta_spec*eta_point = 0.9*0.7*0.75."""
        return cls(sigma_t=1e-9, filter_bandwidth=0.1e-9, fov_half_angle=3e-6,
                   eta_engineering=0.90 * 0.70 * 0.75)
