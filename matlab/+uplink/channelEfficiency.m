function [eta, eta_w, eta_a] = channelEfficiency(h, theta, p)
%UPLINK.CHANNELEFFICIENCY  Single-photon efficiency before time gating.
%
%   [eta, eta_w, eta_a] = uplink.channelEfficiency(h, theta, p)
%
%   eta_w : aperture coupling of the diffraction + turbulence broadened beam,
%           including pointing and tracking error (thesis Eqs. 23-24)
%   eta_a : atmospheric transmission along the curved slant path (Eq. 25)
%   eta   = eta_w * eta_a * eta_m * eta_eng
z   = uplink.slantRange(h, theta, p);
lam = p.wavelength;

% Beam broadening (Eq. 23) and coupling into the receive aperture (Eq. 24)
kappa0  = (1.46 * (2*pi/lam)^2 * p.turbulence_cw / cos(theta))^(-3/5);
wSq     = p.beam_waist^2 * (1 + (z*lam / (pi*p.beam_waist^2))^2) ...
        + 2 * (lam*z / (pi*kappa0))^2;
sigPtSq = (p.pointing_error * z)^2;
eta_w   = 1 - exp(-2 * p.aperture_radius^2 / (wSq + sigPtSq + p.tracking_error^2));

eta_a = uplink.atmosphericTransmission(h, theta, p);
eta   = eta_w * eta_a * p.eta_measurement * p.eta_engineering;
end
