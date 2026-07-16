% Near-coalescence evidence for the deep-water, unidirectional canonical_t0 gate.
% The phase-locked target coordinate diverges as the two primary modes merge,
% while the regular canonical reconstruction kernels remain finite.

scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
run(fullfile(matlabDir, 'setup_paths.m'));

g = 1;
kPrimary = 1;
epsilon = logspace(-1, -5, 17).';
n = numel(epsilon);
target = zeros(n, 1);
detuning = zeros(n, 1);
tKernel = zeros(n, 1);
b2 = zeros(n, 1);
b3 = zeros(n, 1);
etaRegular = zeros(n, 1);
phiRegular = zeros(n, 1);
stationaryCoordinate = zeros(n, 1);

for q = 1:n
    kSecondary = kPrimary + epsilon(q);
    target(q) = 2 * kPrimary - kSecondary;
    r = janssen_deepwater_repeated_r_1d(kPrimary, kSecondary, g);
    tk = janssen_deepwater_t_1d( ...
        target(q), kSecondary, kPrimary, kPrimary, g);
    detuning(q) = tk.detuning;
    tKernel(q) = tk.value;
    b2(q) = r.b2.value;
    b3(q) = r.b3.value;
    etaRegular(q) = r.eta;
    phiRegular(q) = r.phiS;
    stationaryCoordinate(q) = -tk.value / tk.detuning;
end

results = table(epsilon, target, detuning, tKernel, b2, b3, ...
    etaRegular, phiRegular, stationaryCoordinate);
csvPath = fullfile(scriptDir, ...
    'deepwater_canonical_t0_coalescence_gate.csv');
writetable(results, csvPath);

fig = figure('Color', 'w', 'Position', [80, 80, 1260, 420]);
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
loglog(epsilon, abs(detuning), 'o-', 'LineWidth', 1.2, ...
    'MarkerSize', 4, 'Color', [0.72, 0.18, 0.12]); hold on;
referenceDetuning = abs(detuning(1)) .* (epsilon ./ epsilon(1)).^2;
loglog(epsilon, referenceDetuning, '--', 'LineWidth', 1.0, ...
    'Color', [0.25, 0.25, 0.25]);
grid on;
xlabel('\epsilon=k_2-k_1');
ylabel('|\delta|');
title('Detuning closes as O(\epsilon^2)');
legend({'computed', 'O(\epsilon^2)'}, 'Location', 'northwest');

nexttile;
semilogx(epsilon, etaRegular, 'o-', 'LineWidth', 1.2, ...
    'MarkerSize', 4, 'Color', [0.04, 0.38, 0.56]); hold on;
semilogx(epsilon, phiRegular, 's-', 'LineWidth', 1.2, ...
    'MarkerSize', 4, 'Color', [0.18, 0.55, 0.24]);
grid on;
xlabel('\epsilon=k_2-k_1');
ylabel('regular coefficient');
title('Canonical R remains finite');
legend({'R_\eta', 'R_{\phi_S}'}, 'Location', 'best');

nexttile;
loglog(epsilon, abs(stationaryCoordinate), 'o-', 'LineWidth', 1.2, ...
    'MarkerSize', 4, 'Color', [0.72, 0.18, 0.12]); hold on;
referenceCoordinate = abs(stationaryCoordinate(1)) .* ...
    (epsilon ./ epsilon(1)).^(-2);
loglog(epsilon, referenceCoordinate, '--', 'LineWidth', 1.0, ...
    'Color', [0.25, 0.25, 0.25]);
grid on;
xlabel('\epsilon=k_2-k_1');
ylabel('|-T/\delta|');
title('Phase-locked coordinate diverges');
legend({'computed', 'O(\epsilon^{-2})'}, 'Location', 'northwest');

sgtitle('Deep-water one-direction near-coalescence gate, k_1=g=1');
pngPath = fullfile(scriptDir, ...
    'deepwater_canonical_t0_coalescence_gate.png');
exportgraphics(fig, pngPath, 'Resolution', 180);

fprintf('Deep-water canonical_t0 coalescence gate\n');
fprintf('  epsilon range: %.1e to %.1e\n', epsilon(1), epsilon(end));
fprintf('  terminal {detuning,Reta,Rphi,-T/delta}: {%.10g, %.10g, %.10g, %.10g}\n', ...
    detuning(end), etaRegular(end), phiRegular(end), ...
    stationaryCoordinate(end));
fprintf('  PNG: %s\n', pngPath);
fprintf('  CSV: %s\n', csvPath);
