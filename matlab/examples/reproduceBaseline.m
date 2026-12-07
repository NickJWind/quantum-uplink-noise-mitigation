%% Baseline fixed-gate results (thesis Sec. 4.1, Figs. 4.1-4.2)
% Static rectangular gate, night-time, parameters from Table 3.1.
addpath(fullfile(fileparts(mfilename('fullpath')), '..'));
km = 1e3; ns = 1e-9;
p  = uplink.params();

%% Operating point used as the reference throughout the thesis
r = uplink.evaluate(200*km, 300*km, p);
fprintf('Static 40 ns gate, h = 200 km, D_G = 300 km\n');
fprintf('  success probability eta = %.3e\n', r.eta);
fprintf('  fidelity F              = %.4f\n\n', r.fidelity);

r = uplink.evaluate(200*km, 300*km, p, 'Sky', 'day');
fprintf('Same point in daylight: eta = %.3f, F = %.3f (1/4 floor)\n\n', r.eta, r.fidelity);

%% Fig. 4.1 - fidelity / success probability vs gate width (h = 500 km, D_G = 1000 km)
widths = (5:5:250) * ns;
sigmas = [10 20 30 40] * ns;
[F, eta] = deal(zeros(numel(sigmas), numel(widths)));
for i = 1:numel(sigmas)
    pi_ = uplink.params('night', 'sigma_t', sigmas(i));
    for j = 1:numel(widths)
        r = uplink.evaluate(500*km, 1000*km, pi_, 'Gate', [-1 1]*widths(j)/2);
        F(i, j) = r.fidelity;
        eta(i, j) = r.eta;
    end
end
labels = arrayfun(@(s) sprintf('\\sigma_t = %d ns', round(s/ns)), sigmas, 'UniformOutput', false);

figure('Name', 'Fig 4.1 - gate width sweep');
tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile; plot(widths/ns, F, 'LineWidth', 1.5); grid on;
xlabel('Gate width (ns)'); ylabel('Fidelity'); ylim([0.5 1]); legend(labels);
title('Night-time fidelity vs gate width');
nexttile; plot(widths/ns, 1e6*eta, 'LineWidth', 1.5); grid on;
xlabel('Gate width (ns)'); ylabel('Success probability (\times10^{-6})');
title('Night-time success probability vs gate width');

%% Fig. 4.2 - altitude sweep for several ground-station separations
alts = (200:25:1000) * km;
DGs  = [300 600 900 1200 1500] * km;
[F, eta] = deal(zeros(numel(DGs), numel(alts)));
for i = 1:numel(DGs)
    for j = 1:numel(alts)
        r = uplink.evaluate(alts(j), DGs(i), p);
        F(i, j) = r.fidelity;
        eta(i, j) = r.eta;
    end
end
labels = arrayfun(@(d) sprintf('D_G = %d km', round(d/km)), DGs, 'UniformOutput', false);

figure('Name', 'Fig 4.2 - baseline altitude sweep');
tiledlayout(2, 1, 'TileSpacing', 'compact');
nexttile; plot(alts/km, F, 'LineWidth', 1.5); grid on;
ylabel('Fidelity'); legend(labels, 'Location', 'best');
title('Fixed 40 ns gate (night)');
nexttile; semilogy(alts/km, eta, 'LineWidth', 1.5); grid on;
xlabel('Satellite altitude (km)'); ylabel('Success probability');
