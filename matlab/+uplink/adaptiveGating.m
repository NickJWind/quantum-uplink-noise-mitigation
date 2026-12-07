function out = adaptiveGating(h, DG, Fmin, varargin)
%UPLINK.ADAPTIVEGATING  Block-wise adaptive gating controller (thesis Sec. 3.3).
%
%   out = uplink.adaptiveGating(h, DG, Fmin)
%   out = uplink.adaptiveGating(h, DG, Fmin, 'Blocks', 200, 'Seed', 0, 'Params', p)
%
%   Each block the controller
%     1. probes two mini-gates either side of the current centre and
%        hill-climbs towards the larger (Poisson-sampled) count       (Eqs. 44-45)
%     2. rescue-scans nearby centres and snaps towards the one with the
%        highest success probability that still meets Fmin            (Eq. 46)
%     3. picks the widest candidate gate with F >= Fmin                (Eq. 47)
%     4. smooths and clamps the width, then evaluates eta and F        (Eqs. 48-49)
%
%   Any field of the controller config (see defaults below) can be passed as a
%   Name-Value pair, e.g. 'ProbeWidth', 10e-9.
%
%   Output struct fields (one entry per block): center, width, eta, fidelity,
%   true_arrival, capture_probability, expected_background; plus Fmin,
%   static_eta, static_fidelity (fixed, centred 40 ns gate).

ns = 1e-9;
ip = inputParser;
ip.addParameter('Params', uplink.params());
ip.addParameter('Blocks', 200);
ip.addParameter('Seed', 0);
ip.addParameter('InitialCenter', 3*ns);
ip.addParameter('InitialWidth', 100*ns);
ip.addParameter('ProbeOffset', 5*ns);            % Delta_probe
ip.addParameter('ProbeWidth', 12*ns);            % w_probe
ip.addParameter('ProbeGain', 0.5);
ip.addParameter('CenterSmoothing', 0.5);         % alpha_c
ip.addParameter('MaxCenterStep', 2*ns);          % Delta_max
ip.addParameter('RescueOffsets', (-20:5:20)*ns);
ip.addParameter('RescueWidth', 12*ns);
ip.addParameter('RescueSnap', 0.7);
ip.addParameter('WidthCandidates', [6:2:40, 50, 60, 80, 100, 120, 150, 180, 200]*ns);
ip.addParameter('WidthSmoothing', 0.30);         % beta
ip.addParameter('MaxWidth', 250*ns);             % w_max (w_min = sigma_t)
ip.addParameter('DriftStd', 0.8*ns);             % random walk of true arrival
ip.parse(varargin{:});
o = ip.Results;
p = o.Params;
N = o.Blocks;
rs = RandStream('mt19937ar', 'Seed', o.Seed);

ev = @(c, w) uplink.evaluate(h, DG, p, 'Gate', c + [-1 1]*w/2);

rate    = uplink.backgroundRate(h, uplink.zenithAngle(h, DG, p), p, 'night');
nTrials = max(50, ceil(10 / max(rate * o.ProbeWidth, eps)));
widths  = sort(o.WidthCandidates);

out.true_arrival = o.InitialCenter + [0, cumsum(o.DriftStd * randn(rs, 1, N-1))];
[out.center, out.width, out.eta, out.fidelity, ...
 out.capture_probability, out.expected_background] = deal(zeros(1, N));

c = o.InitialCenter;
w = o.InitialWidth;
for k = 1:N
    % 1) two-probe hill climb on Poisson counts
    rPlus  = ev(c + o.ProbeOffset, o.ProbeWidth);
    rMinus = ev(c - o.ProbeOffset, o.ProbeWidth);
    Cplus  = poissonSample(rs, nTrials * (rPlus.eta  + rate*o.ProbeWidth));
    Cminus = poissonSample(rs, nTrials * (rMinus.eta + rate*o.ProbeWidth));
    direction = sign(Cplus - Cminus);
    if direction == 0, direction = 2*(rand(rs) > 0.5) - 1; end
    c = c + o.CenterSmoothing * o.ProbeGain * direction * min(o.ProbeOffset, o.MaxCenterStep);

    % 2) rescue scan: best feasible nearby centre
    bestEta = -Inf;
    bestC = NaN;
    for off = o.RescueOffsets
        r = ev(c + off, o.RescueWidth);
        if r.fidelity >= Fmin && r.eta > bestEta
            bestEta = r.eta;
            bestC = c + off;
        end
    end
    if ~isnan(bestC)
        c = c + o.RescueSnap * (bestC - c);
    end

    % 3) widest gate meeting the floor (ascending, stop at first failure)
    wStar = widths(1);
    for wt = widths
        rTry = ev(c, wt);
        if rTry.fidelity >= Fmin
            wStar = wt;
        else
            break
        end
    end

    % 4) smooth + clamp, then evaluate with the baseline model
    w = (1 - o.WidthSmoothing)*w + o.WidthSmoothing*wStar;
    w = min(max(w, p.sigma_t), o.MaxWidth);
    r = ev(c, w);

    mis = c - out.true_arrival(k);
    out.center(k)   = c;
    out.width(k)    = w;
    out.eta(k)      = r.eta;
    out.fidelity(k) = r.fidelity;
    out.capture_probability(k) = 0.5 * (erf((w/2 - mis) / (sqrt(2)*p.sigma_t)) ...
                                       - erf((-w/2 - mis) / (sqrt(2)*p.sigma_t)));
    out.expected_background(k) = rate * w;
end

static = uplink.evaluate(h, DG, p);
out.Fmin            = Fmin;
out.static_eta      = static.eta;
out.static_fidelity = static.fidelity;
end
