function tags = simulateTimeTags(trueOffset, sigma_t, nSignal, nBackground, window, rs)
%UPLINK.SIMULATETIMETAGS  Synthetic detector time tags for matched-filter tests.
%
%   tags = uplink.simulateTimeTags(trueOffset, sigma_t, nSignal, nBackground)
%   tags = uplink.simulateTimeTags(..., window, rs)
%
%   Signal tags ~ N(trueOffset, sigma_t); background tags uniform on
%   [-window, window] (default 50 ns). rs is an optional RandStream.
if nargin < 5 || isempty(window), window = 50e-9; end
if nargin < 6, rs = RandStream.getGlobalStream(); end
tags = [trueOffset + sigma_t * randn(rs, 1, nSignal), ...
        window * (2 * rand(rs, 1, nBackground) - 1)];
end
