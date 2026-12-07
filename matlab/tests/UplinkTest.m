classdef UplinkTest < matlab.unittest.TestCase
    % Checks the condensed model against the numbers reported in the thesis.
    %   >> runtests('matlab/tests')

    properties (Constant)
        km = 1e3
        ns = 1e-9
    end

    methods (TestClassSetup)
        function addSource(~)
            addpath(fullfile(fileparts(mfilename('fullpath')), '..'));
        end
    end

    methods (Test)
        % ------------------------------------------------------------ geometry
        function overheadGeometry(tc)
            p = uplink.params();
            tc.verifyEqual(uplink.zenithAngle(500*tc.km, 0, p), 0, 'AbsTol', 1e-9);
            tc.verifyEqual(uplink.slantRange(500*tc.km, 0, p), 500*tc.km, 'RelTol', 1e-12);
        end

        function zenithGrowsWithSeparation(tc)
            th = arrayfun(@(d) uplink.zenithAngle(400*tc.km, d*tc.km), [300 600 900 1200 1500]);
            tc.verifyTrue(all(diff(th) > 0));
        end

        % ------------------------------------------------------------ gate maths
        function gateMatchesNumericalIntegration(tc)
            p = uplink.params();
            s = p.sigma_t; d = p.arrival_offset;
            pdf = @(t, mu) exp(-(t - mu).^2 / (2*s^2)) / sqrt(2*pi*s^2);
            amp = @(t, mu) (2*pi*s^2)^(-1/4) * exp(-(t - mu).^2 / (4*s^2));
            for g = [-17 23; -5 5; -100 30; 10 60]' * tc.ns
                [P1, P2, gamma] = uplink.gateAcceptance(g(1), g(2), p);
                tc.verifyEqual(P1, integral(@(t) pdf(t, 0), g(1), g(2)), 'RelTol', 1e-8);
                tc.verifyEqual(P2, integral(@(t) pdf(t, d), g(1), g(2)), 'RelTol', 1e-8);
                tc.verifyEqual(gamma, integral(@(t) amp(t, 0).*amp(t, d), g(1), g(2))^2, 'RelTol', 1e-8);
            end
        end

        % ------------------------------------------------------------ thesis numbers
        function baselineOperatingPoint(tc)
            r = uplink.evaluate(200*tc.km, 300*tc.km);
            tc.verifyEqual(r.eta, 1.582e-4, 'RelTol', 1e-3);
            tc.verifyEqual(r.fidelity, 0.9715, 'AbsTol', 2e-4);
        end

        function table42MatchedFiltering(tc)
            % D_G, eta_base, eta_MF, F_base, F_MF
            T = [ 300 1.582e-4 1.752e-4 0.9715 0.9951
                  600 2.459e-5 2.717e-5 0.9413 0.9874
                  900 4.367e-6 4.804e-6 0.8764 0.9691
                 1200 1.034e-6 1.129e-6 0.7700 0.9334
                 1500 3.182e-7 3.434e-7 0.6313 0.8710];
            for i = 1:size(T, 1)
                b = uplink.evaluate(200*tc.km, T(i,1)*tc.km);
                m = uplink.evaluate(200*tc.km, T(i,1)*tc.km, [], 'Receiver', 'matched');
                tc.verifyEqual(b.eta, T(i,2), 'RelTol', 1e-3);
                tc.verifyEqual(m.eta, T(i,3), 'RelTol', 1e-3);
                tc.verifyEqual(b.fidelity, T(i,4), 'AbsTol', 2e-4);
                tc.verifyEqual(m.fidelity, T(i,5), 'AbsTol', 2e-4);
            end
        end

        function appendixBOptimised(tc)
            p = uplink.params('optimised');
            n = uplink.evaluate(200*tc.km, 300*tc.km, p, 'Receiver', 'matched');
            d = uplink.evaluate(200*tc.km, 300*tc.km, p, 'Receiver', 'matched', 'Sky', 'day');
            tc.verifyEqual(n.eta, 4.02e-5, 'RelTol', 5e-3);
            tc.verifyEqual(n.fidelity, 0.999, 'AbsTol', 1e-3);
            tc.verifyEqual(d.eta, 2.01e-4, 'RelTol', 5e-3);
            tc.verifyEqual(d.fidelity, 0.946, 'AbsTol', 1e-3);
        end

        function daytimeAtQuarterFloor(tc)
            r = uplink.evaluate(200*tc.km, 300*tc.km, [], 'Sky', 'day');
            tc.verifyEqual(r.fidelity, 0.250, 'AbsTol', 1e-3);
            tc.verifyEqual(r.eta, 0.188, 'AbsTol', 1e-3);
        end

        function table41AdaptiveGating(tc)
            % Fmin, final width (ns), eta, F
            T = [0.90 200 1.93e-4 0.902
                 0.95  80 1.80e-4 0.952
                 0.98  24 1.02e-4 0.981];
            for i = 1:size(T, 1)
                h = uplink.adaptiveGating(200*tc.km, 300*tc.km, T(i,1), 'Blocks', 60, 'Seed', 3);
                tail = 31:60;
                tc.verifyEqual(h.width(end), T(i,2)*tc.ns, 'RelTol', 0.02);
                tc.verifyEqual(mean(h.eta(tail)), T(i,3), 'RelTol', 0.02);
                tc.verifyEqual(mean(h.fidelity(tail)), T(i,4), 'AbsTol', 2e-3);
                tc.verifyGreaterThanOrEqual(mean(h.fidelity(tail)), T(i,1));
            end
        end

        % ------------------------------------------------------------ physics sanity
        function widerGateTradesFidelityForRate(tc)
            w = [20 40 80 160] * tc.ns;
            r = arrayfun(@(x) uplink.evaluate(200*tc.km, 300*tc.km, [], 'Gate', 3*tc.ns + [-1 1]*x/2), ...
                w, 'UniformOutput', false);
            r = [r{:}];
            tc.verifyTrue(all(diff([r.eta]) > 0));
            tc.verifyTrue(all(diff([r.fidelity]) < 0));
        end

        function backgroundScalesWithEtendue(tc)
            p  = uplink.params();
            p2 = uplink.params('night', 'fov_half_angle', 2*p.fov_half_angle);
            th = uplink.zenithAngle(200*tc.km, 300*tc.km, p);
            r1 = uplink.backgroundRate(200*tc.km, th, p)  - p.dark_count_rate;
            r2 = uplink.backgroundRate(200*tc.km, th, p2) - p.dark_count_rate;
            tc.verifyEqual(r2, 4*r1, 'RelTol', 1e-9);
        end

        function timingErrorPenalisesMatchedFilter(tc)
            dt = [0 2 5 10] * tc.ns;
            F = zeros(size(dt));
            for i = 1:numel(dt)
                r = uplink.evaluate(200*tc.km, 300*tc.km, [], 'Receiver', 'matched', 'TimingError', dt(i));
                F(i) = r.fidelity;
            end
            tc.verifyTrue(all(diff(F) < 0));
        end

        function matchedFilterRecoversArrival(tc)
            rs = RandStream('mt19937ar', 'Seed', 0);
            for trueOff = [-12.3 0 7.7 21] * tc.ns
                tags = uplink.simulateTimeTags(trueOff, 10*tc.ns, 200, 50, 50*tc.ns, rs);
                tc.verifyEqual(uplink.estimateArrival(tags, 10*tc.ns), trueOff, 'AbsTol', 2*tc.ns);
            end
        end
    end
end
