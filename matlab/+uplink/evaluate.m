function r = evaluate(h, DG, p, varargin)
%UPLINK.EVALUATE  Success probability and fidelity of the dual uplink.
%
%   r = uplink.evaluate(h, DG)               static 40 ns gate, night, Table 3.1
%   r = uplink.evaluate(h, DG, p, Name, Value, ...)
%
%   h  : satellite altitude (m)      DG : ground-station separation (m)
%   p  : parameter struct from uplink.params (default: night-time Table 3.1)
%
%   Name-Value options
%     'Receiver'    'static' (default) rectangular gate, the thesis baseline
%                   'matched'          matched-filter receiver (Sec. 3.4)
%     'Sky'         'night' (default) or 'day'
%     'Gate'        [tmin tmax] in seconds for the static receiver
%                   (default: p.gate_center +/- p.gate_width/2)
%     'TimingError' residual matched-filter arrival-time error (s), default 0
%
%   Returns a struct with fields
%     eta, fidelity, p_legit (P_S), f_intrinsic (F_ic), etaA, etaB,
%     background_rate (Hz), theta (zenith angle, rad)
%
%   Matched receiver: the signal mode is not truncated (P_gw = 1); background
%   integrates over the hardware gate p.gate_width for eta and over
%   p.mf_kappa*p.sigma_t for the fidelity statistic; F_ic is penalised by the
%   timing error, F_ic = 1/2 + 1/2 exp(-dt^2 / (4 sigma_t^2))  (Eq. 53).

if nargin < 3 || isempty(p), p = uplink.params(); end
ip = inputParser;
ip.addParameter('Receiver', 'static', @(s) any(strcmpi(s, {'static', 'matched'})));
ip.addParameter('Sky', 'night', @(s) any(strcmpi(s, {'night', 'day'})));
ip.addParameter('Gate', [], @(g) isempty(g) || numel(g) == 2);
ip.addParameter('TimingError', 0, @isscalar);
ip.parse(varargin{:});
opt = ip.Results;

theta = uplink.zenithAngle(h, DG, p);
ePH   = uplink.channelEfficiency(h, theta, p);
rate  = uplink.backgroundRate(h, theta, p, opt.Sky);

switch lower(opt.Receiver)
    case 'static'
        gate = opt.Gate;
        if isempty(gate)
            gate = p.gate_center + [-1 1] * p.gate_width / 2;
        end
        [P1, P2, gamma] = uplink.gateAcceptance(gate(1), gate(2), p);
        etaA = ePH * P1;
        etaB = ePH * P2;
        [eta, PS] = uplink.coincidenceStatistics(etaA, etaB, exp(-rate * diff(gate)));
        if P1 > 0 && P2 > 0
            Fic = 0.5 + gamma / (2 * P1 * P2);
        else
            Fic = 0.5;
        end

    case 'matched'
        etaA = ePH;
        etaB = ePH;
        eta    = uplink.coincidenceStatistics(etaA, etaB, exp(-rate * p.gate_width));
        [~, PS] = uplink.coincidenceStatistics(etaA, etaB, exp(-rate * p.mf_kappa * p.sigma_t));
        Fic = 0.5 + 0.5 * exp(-opt.TimingError^2 / (4 * p.sigma_t^2));
end

r = struct('eta', eta, ...
           'fidelity', PS * Fic + (1 - PS) * 0.25, ...       % Eq. 43
           'p_legit', PS, 'f_intrinsic', Fic, ...
           'etaA', etaA, 'etaB', etaB, ...
           'background_rate', rate, 'theta', theta);
end
