%% Matched filtering results (thesis Sec. 4.3, Figs. 4.4-4.5, Table 4.2, App. A-B)
addpath(fullfile(fileparts(mfilename('fullpath')), '..'));
km = 1e3; ns = 1e-9;
p  = uplink.params();
DGs = [300 600 900 1200 1500] * km;

%% Table 4.2 - matched filter vs static 40 ns gate at h = 200 km
fprintf('%6s %12s %12s %8s %8s %8s %7s\n', 'D_G', 'eta_base', 'eta_MF', 'ratio', 'F_base', 'F_MF', '%F');
for DG = DGs
    b = uplink.evaluate(200*km, DG, p);
    m = uplink.evaluate(200*km, DG, p, 'Receiver', 'matched');
    fprintf('%6d %12.3e %12.3e %8.3f %8.4f %8.4f %6.1f%%\n', round(DG/km), b.eta, m.eta, ...
        m.eta/b.eta, b.fidelity, m.fidelity, 100*(m.fidelity - b.fidelity)/b.fidelity);
end

%% Figs. 4.4/4.5 - fidelity and success probability over the LEO range
alts = (200:20:2000) * km;
[Fb, Fm, eb, em] = deal(zeros(numel(DGs), numel(alts)));
for i = 1:numel(DGs)
    for j = 1:numel(alts)
        b = uplink.evaluate(alts(j), DGs(i), p);
        m = uplink.evaluate(alts(j), DGs(i), p, 'Receiver', 'matched');
        Fb(i, j) = b.fidelity;  eb(i, j) = b.eta;
        Fm(i, j) = m.fidelity;  em(i, j) = m.eta;
    end
end
labels = arrayfun(@(d) sprintf('D_G = %d km', round(d/km)), DGs, 'UniformOutput', false);
cols = lines(numel(DGs));

figure('Name', 'Figs 4.4-4.5 - matched filter vs baseline');
tiledlayout(2, 1, 'TileSpacing', 'compact');
nexttile; hold on; grid on;
hm = gobjects(1, numel(DGs));
for i = 1:numel(DGs)
    hm(i) = plot(alts/km, Fm(i, :), '-', 'Color', cols(i, :), 'LineWidth', 1.5);
    plot(alts/km, Fb(i, :), '--', 'Color', cols(i, :), 'LineWidth', 1);
end
yline(0.90, ':'); yline(0.95, ':');
ylabel('Fidelity'); legend(hm, labels, 'Location', 'southwest');
title('Matched filter (solid) vs static 40 ns gate (dashed), night');
nexttile; hold on; grid on;
for i = 1:numel(DGs)
    plot(alts/km, em(i, :), '-', 'Color', cols(i, :), 'LineWidth', 1.5);
    plot(alts/km, eb(i, :), '--', 'Color', cols(i, :), 'LineWidth', 1);
end
set(gca, 'YScale', 'log');
xlabel('Satellite altitude (km)'); ylabel('Success probability');

%% Arrival-time estimation on synthetic time tags (Eqs. 50-51)
rs = RandStream('mt19937ar', 'Seed', 0);
trueOffset = 7.3*ns;
tags = uplink.simulateTimeTags(trueOffset, p.sigma_t, 200, 50, 50*ns, rs);
tauHat = uplink.estimateArrival(tags, p.sigma_t);
m = uplink.evaluate(200*km, 300*km, p, 'Receiver', 'matched', 'TimingError', tauHat - trueOffset);
fprintf('\nMF timing estimate: true %.1f ns, estimated %.1f ns -> F = %.4f\n', ...
    trueOffset/ns, tauHat/ns, m.fidelity);

%% Appendix B - optimised receiver (1 ns timing, 0.1 nm filter, 3 urad FOV, losses)
po = uplink.params('optimised');
for sky = {'night', 'day'}
    m = uplink.evaluate(200*km, 300*km, po, 'Receiver', 'matched', 'Sky', sky{1});
    fprintf('Optimised MF (%s): eta = %.3e, F = %.4f\n', sky{1}, m.eta, m.fidelity);
end
