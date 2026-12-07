function [eta, PS] = coincidenceStatistics(etaA, etaB, p0)
%UPLINK.COINCIDENCESTATISTICS  Dual-uplink success probability and legitimacy.
%
%   [eta, PS] = uplink.coincidenceStatistics(etaA, etaB, p0)
%
%   Success-signature construction with Hamming-weight factorisation
%   (thesis Eqs. 33-42).
%     etaA, etaB : single-arm detection efficiencies (Eq. 28)
%     p0         : probability of zero stray photons in the window, exp(-r*t)
%     eta        : two-channel success probability, 4 * P_M(1,0,1,0)
%     PS         : fraction of recorded successes that are legitimate
PG0 = (1 - etaA) * (1 - etaB);
PG1 = 0.25 * (etaA*(1 - etaB) + etaB*(1 - etaA)) + etaA*etaB/16;
PG2 = etaA * etaB / 8;

PD0 = p0^4;
PD1 = p0^3 * (1 - p0);
PD2 = p0^2 * (1 - p0)^2;

legit = PG2 * (PD0 + 2*PD1 + PD2);
PM    = legit + 2*PG1*(PD1 + PD2) + PG0*PD2;
eta   = 4 * PM;
if PM > 0
    PS = legit / PM;
else
    PS = 0;
end
end
