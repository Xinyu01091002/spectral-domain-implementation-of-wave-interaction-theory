% PLOT_UNIDIRECTIONAL_RETENTION_SENSITIVITY
% Response-only R1-C04 evidence: cumulative-energy cutoff sensitivity for a
% unidirectional MF12 wave group.  The detailed potential figures remain in
% the manuscript; this script produces a centreline-only reviewer attachment.

clc; clear; close all;
scriptDir = fileparts(mfilename('fullpath'));
matlabDir = fileparts(scriptDir);
repoDir = fileparts(matlabDir);
run(fullfile(matlabDir, 'setup_paths.m'));
outDir = fullfile(repoDir, 'outputs');
if ~exist(outDir, 'dir'), mkdir(outDir); end
setenv('MF12_PROGRESS', '0');

% Keep the manuscript physical scale while removing directional spreading.
g = 9.81;
kp = 0.0279;
h = 1 / kp;
Lx = 3000;
Ly = 3000;
Nx = 1024;
Ny = 2;
Ux = 0;
Uy = 0;
t_eval = 24.0;                 % two peak periods after the focus time
lambda_p = 2*pi / kp;
Akp = 0.35;
A_focus_total = Akp / kp;
kw = 0.004606;
energy_keep_pct = [50, 70, 90, 95, 99, 99.9];

% Positive-k unidirectional components on the periodic-grid wavenumbers.
dkx = 2*pi / Lx;
kx_all = ((1:floor(Nx/2)-1) * dkx).';
ky_all = zeros(size(kx_all));
W_all = exp(-((kx_all - kp).^2) ./ (2 * kw^2));
valid = W_all > 1e-12 * max(W_all);
kx_all = kx_all(valid); ky_all = ky_all(valid); W_all = W_all(valid);
[W_sorted, order] = sort(W_all, 'descend');
cum_energy = cumsum(W_sorted.^2);
total_energy = cum_energy(end);

x = (0:Nx-1) * (Lx / Nx);
eta_lines = cell(numel(energy_keep_pct), 1);
n_keep = zeros(numel(energy_keep_pct), 1);

for q = 1:numel(energy_keep_pct)
    n_keep(q) = find(cum_energy >= (energy_keep_pct(q)/100) * total_energy, 1, 'first');
    idx = order(1:n_keep(q));
    kx = kx_all(idx); ky = ky_all(idx); W = W_all(idx);

    % Hold the prescribed focus amplitude fixed across cutoffs.
    amp = W * (A_focus_total / max(sum(W), eps));
    phase = -kx * (Lx/2);
    a = amp .* cos(phase);
    b = amp .* sin(phase);

    coeffs = mf12_spectral_coefficients(3, g, h, a, b, kx, ky, Ux, Uy, ...
        struct('enable_subharmonic', false));
    coeffs.third_order_subharmonic_mode = 'skip';
    eta = mf12_spectral_surface(coeffs, Lx, Ly, Nx, Ny, t_eval);
    eta_lines{q} = eta(1, :);
    fprintf('Energy %.1f%%: N_c=%d\n', energy_keep_pct(q), n_keep(q));
end

ref = eta_lines{end};
rel_l2 = zeros(size(n_keep));
rel_linf = zeros(size(n_keep));
for q = 1:numel(n_keep)
    delta = eta_lines{q} - ref;
    rel_l2(q) = norm(delta) / max(norm(ref), eps);
    rel_linf(q) = max(abs(delta)) / max(max(abs(ref)), eps);
end

% Centre the display at the 99.9% reference envelope peak.
[~, peak_idx] = max(abs(hilbert(ref)));
xn = (x - x(peak_idx)) / lambda_p;
half_window = 4;

fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 24 10]);
tl = tiledlayout(fig, 1, 2, 'Padding', 'compact', 'TileSpacing', 'compact');

ax1 = nexttile(tl);
colors = lines(numel(energy_keep_pct));
hold(ax1, 'on');
for q = 1:numel(energy_keep_pct)
    style = '-';
    width = 1.5;
    if q == numel(energy_keep_pct)
        style = '--';
        width = 2.4;
    end
    plot(ax1, xn, eta_lines{q}, style, 'Color', colors(q,:), 'LineWidth', width, ...
        'DisplayName', sprintf('%.1f%% (N_c=%d)', energy_keep_pct(q), n_keep(q)));
end
hold(ax1, 'off');
xlim(ax1, [-half_window, half_window]); grid(ax1, 'on'); grid(ax1, 'minor');
xlabel(ax1, '(x-x_{peak})/\lambda_p'); ylabel(ax1, '\eta (m)');
title(ax1, 'Unidirectional wave-group centreline');
legend(ax1, 'Location', 'best', 'Box', 'off');
set(ax1, 'FontName', 'Times New Roman', 'FontSize', 10, 'LineWidth', 0.8, 'Box', 'on');

ax2 = nexttile(tl);
yyaxis(ax2, 'left');
semilogy(ax2, energy_keep_pct, rel_l2, '-o', 'LineWidth', 2, 'MarkerFaceColor', colors(1,:));
ylabel(ax2, 'Relative L_2 error');
yyaxis(ax2, 'right');
semilogy(ax2, energy_keep_pct, rel_linf, '-s', 'LineWidth', 2, 'MarkerFaceColor', colors(2,:));
ylabel(ax2, 'Relative maximum error');
grid(ax2, 'on'); grid(ax2, 'minor');
xlabel(ax2, 'Retained cumulative energy (%)');
title(ax2, 'Difference from 99.9% reference');
set(ax2, 'FontName', 'Times New Roman', 'FontSize', 10, 'LineWidth', 0.8, 'Box', 'on');
for q = 1:numel(n_keep)
    text(ax2, energy_keep_pct(q), rel_linf(q), sprintf('  N=%d', n_keep(q)), ...
        'FontSize', 8, 'VerticalAlignment', 'bottom');
end

sgtitle(tl, 'Response-only retained-component sensitivity: unidirectional MF12 wave group', ...
    'FontName', 'Times New Roman', 'FontSize', 11, 'FontWeight', 'normal');
hide_axes_toolbar(fig);
outPng = fullfile(outDir, 'mf12_unidirectional_retention_sensitivity_r1c04.png');
exportgraphics(fig, outPng, 'Resolution', 600);

outCsv = fullfile(outDir, 'mf12_unidirectional_retention_sensitivity_r1c04.csv');
T = table(energy_keep_pct(:), n_keep, rel_l2, rel_linf, ...
    'VariableNames', {'energy_keep_percent', 'N_c', 'relative_L2_error', 'relative_Linf_error'});
writetable(T, outCsv);
fprintf('Saved: %s\nSaved: %s\n', outPng, outCsv);

function hide_axes_toolbar(fig)
    ax_all = findall(fig, 'Type', 'axes');
    for ax = ax_all(:).'
        if isprop(ax, 'Toolbar')
            ax.Toolbar.Visible = 'off';
        end
    end
end
