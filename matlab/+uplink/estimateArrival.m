function [tauHat, score] = estimateArrival(tags, sigma_t, varargin)
%UPLINK.ESTIMATEARRIVAL  Matched-filter arrival-time estimate from time tags.
%
%   tauHat = uplink.estimateArrival(tags, sigma_t)
%
%   Slides a Gaussian template psi(t) of width sigma_t over the detected time
%   tags and maximises  y(tau) = |sum_i psi(t_i - tau)|^2   (thesis Eqs. 50-51),
%   first on a coarse grid, then on a fine grid around the coarse peak.
%
%   Name-Value: 'SearchHalfwidth' (50 ns), 'CoarseStep' (5 ns),
%               'FineHalfwidth' (5 ns), 'FineStep' (0.5 ns)
ns = 1e-9;
ip = inputParser;
ip.addParameter('SearchHalfwidth', 50*ns);
ip.addParameter('CoarseStep', 5*ns);
ip.addParameter('FineHalfwidth', 5*ns);
ip.addParameter('FineStep', 0.5*ns);
ip.parse(varargin{:});
o = ip.Results;

tags = tags(:).';
psi  = @(dt) (2*pi*sigma_t^2)^(-1/4) * exp(-0.25 * (dt / sigma_t).^2);
y    = @(lags) arrayfun(@(tau) abs(sum(psi(tags - tau)))^2, lags);

coarse = -o.SearchHalfwidth : o.CoarseStep : o.SearchHalfwidth;
[~, i] = max(y(coarse));
fine   = coarse(i) - o.FineHalfwidth : o.FineStep : coarse(i) + o.FineHalfwidth;
[score, j] = max(y(fine));
tauHat = fine(j);
end
