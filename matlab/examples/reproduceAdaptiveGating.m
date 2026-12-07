%% Adaptive gating results (thesis Sec. 4.2, Fig. 4.3, Table 4.1)
% Controller run at h = 200 km, D_G = 300 km for three fidelity floors.
addpath(fullfile(fileparts(mfilename('fullpath')), '..'));
km = 1e3; ns = 1e-9;
floors = [0.90 0.95 0.98];
names  = {'A (rate)', 'B (balanced)', 'C (quality)'};

runs = cell(size(floors));
for i = 1:numel(floors)
    runs{i} = uplink.adaptiveGating(200*km, 300*km, floors(i), 'Blocks', 200, 'Seed', 1);
end
etaS = runs{1}.static_eta;
FS   = runs{1}.static_fidelity;

%% Table 4.1 - steady state (mean over the last half of the run)
fprintf('Static 40 ns reference: eta = %.3e, F = %.3f\n\n', etaS, FS);
fprintf('%-13s %5s %9s %11s %8s %8s %8s\n', 'Run', 'Fmin', 'w [ns]', 'eta', 'eta/eS', 'F', 'F/FS');
for i = 1:numel(runs)
    h = runs{i};
    tail = ceil(numel(h.eta)/2):numel(h.eta);
    fprintf('%-13s %5.2f %9.0f %11.3e %8.2f %8.3f %8.2f\n', names{i}, h.Fmin, ...
        h.width(end)/ns, mean(h.eta(tail)), mean(h.eta(tail))/etaS, ...
        mean(h.fidelity(tail)), mean(h.fidelity(tail))/FS);
end

%% Fig. 4.3 - first 20 blocks
n = 20;
labels = [arrayfun(@(f) sprintf('F_{min} = %.2f', f), floors, 'UniformOutput', false), {'Static 40 ns'}];
figure('Name', 'Fig 4.3 - adaptive gating');
tiledlayout(2, 1, 'TileSpacing', 'compact');
nexttile; hold on; grid on;
for i = 1:numel(runs), plot(1:n, runs{i}.fidelity(1:n), '-o', 'LineWidth', 1.5); end
yline(FS, 'k--', 'LineWidth', 1.2);
ylabel('Fidelity'); legend(labels, 'Location', 'best'); title('Fidelity (first 20 blocks)');
nexttile; hold on; grid on;
for i = 1:numel(runs), plot(1:n, runs{i}.eta(1:n), '-o', 'LineWidth', 1.5); end
yline(etaS, 'k--', 'LineWidth', 1.2);
xlabel('Block'); ylabel('\eta'); title('Success probability (first 20 blocks)');
