function [P1, P2, gamma] = gateAcceptance(tmin, tmax, p)
%UPLINK.GATEACCEPTANCE  Closed-form gate acceptance and mode overlap.
%
%   [P1, P2, gamma] = uplink.gateAcceptance(tmin, tmax, p)
%
%   Photon A has a Gaussian temporal density centred at 0, photon B is delayed
%   by p.arrival_offset; both have width p.sigma_t.
%     P1, P2 : fraction of each wavepacket inside [tmin, tmax]     (Eq. 27)
%     gamma  : |int_gate psi_1 psi_2 dt|^2, used in F_ic             (Eq. 41)
%
%   The original scripts evaluated these with a 2000-step trapezoid rule; the
%   erf form is exact (agreement ~1e-6). tmin/tmax may be -Inf/Inf.
s = p.sigma_t;
d = p.arrival_offset;
mass = @(mu) 0.5 * (erf((tmax - mu) / (sqrt(2)*s)) - erf((tmin - mu) / (sqrt(2)*s)));
P1    = mass(0);
P2    = mass(d);
gamma = (exp(-d^2 / (8*s^2)) * mass(d/2))^2;
end
