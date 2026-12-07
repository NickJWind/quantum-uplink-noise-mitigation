function r = backgroundRate(h, theta, p, sky)
%UPLINK.BACKGROUNDRATE  Background click rate per detector (Hz).
%
%   r = uplink.backgroundRate(h, theta, p, 'night')   Eqs. 29-30: dark counts +
%       Earth thermal (Planck) emission + moonlight, through filter and optics
%   r = uplink.backgroundRate(h, theta, p, 'day')     Eqs. 56-57: sunlit Earth
if nargin < 4, sky = 'night'; end
etendue     = (p.aperture_radius * p.fov_half_angle)^2;
sunlitEarth = p.earth_albedo * p.solar_irradiance * etendue;               % N_D

switch lower(sky)
    case 'night'
        lam    = p.wavelength;
        planck = (2*p.c / lam^4) / (exp(p.hPlanck*p.c / (lam*p.kB*p.temperature)) - 1);
        moon   = sunlitEarth * p.moon_albedo * (p.moon_radius / p.earth_moon_distance)^2;
        flux   = pi * planck * etendue + moon;                             % N_N
    case 'day'
        flux = sunlitEarth;
    otherwise
        error('uplink:backgroundRate:sky', 'sky must be ''night'' or ''day''.');
end

eta_a = uplink.atmosphericTransmission(h, theta, p);
r = p.dark_count_rate + 0.5 * eta_a * p.eta_measurement * flux * p.filter_bandwidth;
end
