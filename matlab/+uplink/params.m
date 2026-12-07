function p = params(preset, varargin)
%UPLINK.PARAMS  Simulation parameters (thesis Table 3.1). All values SI.
%
%   p = uplink.params()                    night-time defaults (Table 3.1)
%   p = uplink.params('optimised')         Appendix B optimised MF receiver
%   p = uplink.params('night', 'sigma_t', 20e-9)   override any field
%
%   Physical constants used throughout the thesis (c is rounded to 3e8).

if nargin < 1 || isempty(preset), preset = 'night'; end

% Constants
p.c          = 3.0e8;        % speed of light (m/s)
p.ER         = 6.371e6;      % Earth radius (m)
p.hPlanck    = 6.626e-34;    % Planck constant (J s)
p.kB         = 1.381e-23;    % Boltzmann constant (J/K)

% Optics / link
p.wavelength       = 800e-9;      % lambda
p.beam_waist       = 0.025;       % w0, transmitter 1/e^2 radius (m)
p.aperture_radius  = 0.75;        % R_A, receiver telescope (m)
p.tracking_error   = 1.03;        % sigma_tr (m)
p.pointing_error   = 1e-6;        % sigma_pt = pointing_error * z
p.turbulence_cw    = 2.2354e-12;  % C_w, night turbulence constant (m^1/3)
p.extinction       = 5e-6;        % alpha_0 (1/m) at 800 nm
p.scale_height     = 6600;        % h~ (m)

% Receiver
p.eta_measurement  = 0.25;        % eta_m
p.eta_engineering  = 1.0;         % extra loss factor (Appendix B: 0.4725)
p.dark_count_rate  = 1500;        % C_D (Hz)
p.fov_half_angle   = 1e-5;        % theta_FOV (rad)
p.filter_bandwidth = 1e-9;        % Delta lambda (m)

% Background sources
p.temperature         = 300;      % effective ground temperature (K)
p.earth_albedo        = 0.3;
p.solar_irradiance    = 4.61e27;  % I_S (Hz m^-3)
p.moon_albedo         = 0.14;
p.moon_radius         = 1737.4e3;
p.earth_moon_distance = 3.633e8;

% Timing
p.sigma_t        = 10e-9;   % photon temporal width
p.arrival_offset = 3e-9;    % timing mismatch between the two photons
p.gate_center    = 3e-9;    % static gate centre
p.gate_width     = 40e-9;   % static / hardware coincidence gate
p.mf_kappa       = 1.0;     % matched-filter effective window = kappa * sigma_t

switch lower(preset)
    case 'night'
    case 'optimised'
        p.sigma_t          = 1e-9;
        p.filter_bandwidth = 0.1e-9;
        p.fov_half_angle   = 3e-6;
        p.eta_engineering  = 0.90 * 0.70 * 0.75;   % timing * spectral * pointing
    otherwise
        error('uplink:params:preset', 'Unknown preset "%s".', preset);
end

for k = 1:2:numel(varargin)
    if ~isfield(p, varargin{k})
        error('uplink:params:field', 'Unknown parameter "%s".', varargin{k});
    end
    p.(varargin{k}) = varargin{k+1};
end
end
